#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;

using Row = vector<string>;
Row split(const string& line) {
    Row fields;
    size_t start = 0, end;
    while ((end = line.find('\t', start)) != string::npos) {
        fields.push_back(line.substr(start, end-start));
        start = end+1;
    }
    fields.push_back(line.substr(start));
    return fields;
}
struct Table {
    ifstream in;
    map<string,size_t> columns;
    Row row;
    explicit Table(string path):in(path) {
        string line;
        while (getline(in,line) && !line.empty() && line[0]=='#') {}
        auto names=split(line);
        for(size_t i=0;i<names.size();++i) columns[names[i]]=i;
        if(!columns.count("genotype_reason")) throw runtime_error(path);
    }
    bool next() {
        string line;
        if(!getline(in,line)) return false;
        row=split(line);
        if(row.size()!=columns.size()) throw runtime_error("invalid row");
        return true;
    }
    const string& get(const string& key) const {return row.at(columns.at(key));}
    double num(const string& key) const {return stod(get(key));}
};
int main(int argc,char** argv) {
    bool legacy=argc==2;
    if(!legacy && argc!=5 && argc!=8) {
        cerr<<"Usage: recover POLISH_DIR SAMPLE RAW_FASTA MASKED_FASTA [LIB1 LIB2 LIB3]\n";
        return 2;
    }
    string pol=legacy ? string(argv[1])+"/polished/" : string(argv[1])+"/";
    string sample=legacy ? "pool" : argv[2];
    Table pool(pol+"samples/"+sample+"/consensus_table.tsv");
    vector<string> ids;
    if(legacy) ids={"S13","S16","S17"};
    else for(int i=5;i<argc;i++) ids.emplace_back(argv[i]);
    vector<Table> libs;
    for(const auto& lib:ids) libs.emplace_back(pol+"library_genomes/"+lib+"/consensus_table.tsv");
    auto read_fasta=[](const string& path,vector<string>& ids) {
        map<string,string> seq;
        ifstream fa(path);
        string line,id;
        while(getline(fa,line)) {
            if(line.at(0)=='>') {
                id=line.substr(1,line.find_first_of(" \t")-1);
                if(seq.count(id)) throw runtime_error("duplicate contig: "+id);
                seq[id]="";
                ids.push_back(id);
            } else seq.at(id)+=line;
        }
        if(!fa.eof() || seq.empty()) throw runtime_error(path);
        return seq;
    };
    vector<string> order, raw_order;
    auto genome=read_fasta(legacy ? string(argv[1])+"/genomes/polished.fa" : argv[4],order);
    auto raw=read_fasta(legacy ? string(argv[1])+"/genomes/raw.fa" : argv[3],raw_order);
    if(raw.size()!=genome.size()) throw runtime_error("raw contig count mismatch");
    for(auto& k:order) if(raw.at(k).size()!=genome.at(k).size()) throw runtime_error("raw length mismatch");
    // Current AMBER makes the pooled decision once. Do not recover a
    // rejected site again with the legacy three-library rule below.
    const string dir=pol+"samples/"+sample+"/";
    const string strict=dir+sample+"_strict_masked.fa";
    ifstream native_log(dir+"mixed_library_recovery.tsv");
    ifstream strict_file(strict);
    if(bool(native_log)!=bool(strict_file)) throw runtime_error("incomplete native recovery outputs");
    const bool native=bool(native_log);
    map<string,string> strict_seq;
    if(native) {
        vector<string> names;
        strict_seq=read_fasta(strict,names);
        if(names!=order) throw runtime_error("strict sequence dictionary mismatch");
        for(const auto& k:order) if(strict_seq.at(k).size()!=genome.at(k).size())
            throw runtime_error("strict sequence length mismatch");
    }
    map<string,size_t> last;
    string id;
    const string bases="ACGT";
    ofstream edits("recovered.tsv"), audit("validation.tsv");
    edits<<"contig\tpos\tassembly\tcall\treason\n";
    array<int,3> tested{}, agreed{};
    ofstream unresolved("assembly_retained.tsv");
    unresolved<<"contig\tpos\tassembly\treason\n";
    size_t seen=0, masked=0, changes=0, alternate=0;
    while(pool.next()) {
        id=pool.get("contig");
        size_t pos=stoul(pool.get("pos"));
        if(pos!=++last[id]) throw runtime_error("duplicate or skipped coordinate");
        if(pool.get("genotype_reference")!=string(1,raw.at(id).at(pos-1))) throw runtime_error("raw reference mismatch");
        char& orig=genome.at(id).at(pos-1);
        if(pool.get("called_base")!=string(1,orig)) throw runtime_error("consensus mismatch");
        for(auto& lib:libs)
            if(!lib.next() || lib.get("contig")!=id || lib.get("pos")!=pool.get("pos")) throw runtime_error("table alignment");
        ++seen;
        const bool restored=stoul(pool.get("flags")) & 2048U;
        if(restored && !native) throw runtime_error("missing native recovery outputs");
        if(native) {
            const char prior=strict_seq.at(id).at(pos-1);
            if(restored) {
                if(prior!='N' || bases.find(orig)==string::npos || pool.get("genotype_reason")!="PASS")
                    throw runtime_error("invalid native recovery");
                ++masked;
                ++changes;
                alternate+=raw.at(id).at(pos-1)!=orig;
                edits<<id<<'\t'<<pos<<'\t'<<raw.at(id).at(pos-1)<<'\t'<<orig<<"\tlibrary_mixed\n";
            } else if(prior!=orig) throw runtime_error("unreported native recovery");
            if(orig=='N') {
                ++masked;
                unresolved<<id<<'\t'<<pos<<'\t'<<raw.at(id).at(pos-1)<<'\t'<<pool.get("mask_reason")<<'\n';
            }
            continue;
        }
        if(orig!='N') continue;
        ++masked;
        auto retain=[&](){ unresolved<<id<<'\t'<<pos<<'\t'<<raw.at(id).at(pos-1)<<'\t'<<pool.get("mask_reason")<<'\n'; };
        if(libs.empty() || pool.get("mask_reason")!="library_mixed") {retain(); continue;}
        array<string,3> strong{};
        for(int i=0;i<3;i++) {
            auto& lib=libs[i];
            string b=lib.get("called_base");
            if(b.size()==1 && bases.find(b)!=string::npos && lib.get("genotype_reason")=="PASS" &&
               lib.num("depth_molecules")>=5 && lib.num("support_fraction")>=0.9 &&
               lib.num("posterior")>=0.99 && lib.get("interior_call")==b && lib.num("interior_depth")>=2)
                strong[i]=b;
        }
        bool rescue=false;
        for(int h=0;h<3;h++) {
            string b=strong[(h+1)%3];
            if(b.empty() || b!=strong[(h+2)%3]) continue;
            auto& third=libs[h];
            double d=third.num("depth_molecules");
            if(d<3) continue;
            double fraction=third.num("raw_"+b)/d;
            ++tested[h];
            if(fraction>0.5) ++agreed[h];
            if(fraction>=2.0/3 && pool.get("unmasked_base")==b && pool.get("interior_call")==b &&
               pool.get("genotype_reason")=="PASS" && pool.num("support_fraction")>=0.9 && pool.num("posterior")>=0.99)
                rescue=true;
        }
        if(!rescue) {retain(); continue;}
        orig=pool.get("unmasked_base").at(0);
        ++changes;
        if(pool.get("genotype_reference")!=string(1,orig)) ++alternate;
        edits<<id<<'\t'<<pos<<'\t'<<pool.get("genotype_reference")<<'\t'<<orig<<"\tlibrary_mixed\n";
    }
    size_t length=0;
    for(auto& entry:genome) length+=entry.second.size();
    if(seen!=length || (legacy && (masked!=85506 || length!=866507))) throw runtime_error("wrong input");
    for(auto& lib:libs) if(lib.next()) throw runtime_error("trailing rows");
    ofstream out(legacy ? "input/bin93_recovered.fa" : "callable.fa"), annotation("annotation.fa");
    for(auto& key:order) {
        annotation<<'>'<<key<<'\n';
        string sequence=genome.at(key);
        for(size_t j=0;j<sequence.size();++j) if(sequence[j]=='N') sequence[j]=raw.at(key)[j];
        for(size_t j=0;j<sequence.size();j+=80) annotation<<sequence.substr(j,80)<<'\n';
        out<<'>'<<key<<'\n';
        for(size_t j=0;j<genome[key].size();j+=80) out<<genome[key].substr(j,80)<<'\n';
    }
    audit<<"held_library\ttestable\tmajority_agreed\n";
    if(!native) for(size_t h=0;h<ids.size();h++) audit<<ids[h]<<'\t'<<tested[h]<<'\t'<<agreed[h]<<'\n';
    cout<<"original_N\trecovered\tdiffer_from_assembly\tremaining_N\n"<<masked<<'\t'<<changes<<'\t'<<alternate<<'\t'<<masked-changes<<'\n';
}
