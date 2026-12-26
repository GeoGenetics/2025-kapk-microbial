// Read NUCMER delta and report only pooled sequence at missing 119_50 coordinates.
// No reference sequence is emitted. Never change the native partition.
#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>
#include <tuple>
using namespace std;
using Fasta=map<string,string>;
void check(bool valid,const string &what) {
    if(!valid) throw runtime_error(what);
}
Fasta load(string path) {
    ifstream in(path);
    Fasta seq;
    string s,id;
    while(getline(in,s)) {
        if(s.empty()) continue;
        if(s[0]=='>') {
            istringstream h(s.substr(1));
            check(bool(h>>id)&&!seq.count(id),"missing or duplicate record");
            seq[id]="";
        } else {
            check(!id.empty()&&s.find_first_not_of("ACGTN")==string::npos,"bad FASTA");
            seq[id]+=s;
        }
    }
    check(!seq.empty(),"empty "+path);
    return seq;
}
struct Hit {
    string ref,q;
    int a,b,x,y;
    double pid;
    vector<int> pos;
};
vector<Hit> alignments(const Fasta &ref,const Fasta &pool) {
    ifstream in("pooled.delta");
    string s,r,q;
    getline(in,s);
    getline(in,s);
    check(s=="NUCMER","wrong delta type");
    vector<Hit> hits;
    while(getline(in,s)) {
        if(s.empty())continue;
        if(s[0]=='>'){
            istringstream h(s.substr(1));
            size_t n,m;
            check(bool(h>>r>>q>>n>>m)&&ref.at(r).size()==n&&pool.at(q).size()==m,"delta target mismatch");
            continue;
        }
        int a,b,x,y,e,sim,stop;
        istringstream row(s);
        check(bool(row>>a>>b>>x>>y>>e>>sim>>stop)&&a>0&&b>=a&&x>0&&y>0,"alignment");
        Hit hit{r,q,a,b,x,y,0,{}};
        int i=a,j=x,dir=x<=y?1:-1,cols=0;
        auto pairbase=[&](){
            check(i<=b&&dir*(j-y)<=0,"delta runs past endpoint");
            if(ref.at(r).at(i-1)!='N'&&pool.at(q).at(j-1)!='N')hit.pos.push_back(i);
            i++;j+=dir;cols++;
        };
        while(true){
            check(bool(getline(in,s)),"truncated delta");
            int d=stoi(s);
            if(!d)break;
            for(int k=1;k<abs(d);k++)pairbase();
            if(d>0)i++;else j+=dir;
            cols++;
        }
        while(i<=b)pairbase();
        check(j==y+dir&&i==b+1&&cols>0&&e>=0&&e<=cols,"bad delta endpoint");
        hit.pid=100.0*(cols-e)/cols;
        hits.push_back(move(hit));
    }
    check(!hits.empty(),"no alignments");
    // Parallel nucmer can emit query blocks in any order.
    sort(hits.begin(),hits.end(),[](const Hit &a,const Hit &b){
        return tie(a.q,a.ref,a.a,a.b,a.x,a.y,a.pid,a.pos)<tie(b.q,b.ref,b.a,b.b,b.x,b.y,b.pid,b.pos);
    });
    return hits;
}
int main() try {
    auto o=load("O.callable.fa"),u=load("U.assembly.fa"),pool=load("pool.fa");
    map<string,string> bins;
    ifstream in("bin_confidence.tsv");
    string s,id,bin;
    getline(in,s);
    check(s.rfind("contig\tbin\t",0)==0,"bad AMBER table");
    while(getline(in,s)){
        istringstream h(s);
        check(bool(h>>id>>bin)&&pool.count(id)&&pool.at(id).size()>=1001&&
              bins.emplace(id,bin).second,"invalid candidate membership");
    }
    const string target=bins.at(u.begin()->first);
    check(target!="unbinned","target unassigned");
    for(auto &[q,seq]:u)
        check(pool.at(q)==seq&&bins.at(q)==target,"native sequence or membership mismatch");
    for(auto &[q,seq]:pool){
        check(bool(bins.count(q))==(seq.size()>=1001),"incomplete AMBER table");
        if(bins.count(q))check((bins[q]==target)==bool(u.count(q)),"target partition differs");
    }
    auto hits=alignments(o,pool);
    ofstream stats("summary.tsv"),out("candidates.tsv"),fasta("candidates.fa"),gaps("regions.tsv");
    for(auto *f:{&stats,&out,&fasta,&gaps})f->exceptions(ios::badbit|ios::failbit);
    stats<<"min_identity\tmin_called_pairs\tcallable_reference\tnative_union\tmissing\toutside_union\teligible_union\treview_union\treview_contigs\treview_bp\tother_bin_hits_contigs\n";
    out<<"contig\tbp\tassignment\treference\tstart\tend\tquery_start\tquery_end\tidentity_pct\tcalled_pairs\tnew_pairs\tunique_new\tstatus\n";
    gaps<<"reference\tcallable\tnative_union\toutside_union\teligible_union\treview_union\n";
    for(int cutoff:{90,92,95}){
        map<string,vector<int>> cov;
        constexpr int eligibleFlag=1<<28, reviewFlag=1<<29;
        long called=0;
        for(auto &[r,seq]:o){
            cov[r].resize(seq.size()+1);
            called+=count_if(seq.begin(),seq.end(),[](char c){return c!='N';});
        }
        auto pass=[&](const Hit &h){return h.pid>=cutoff&&h.pos.size()>=200;};
        // Count competing placements too. The screen does not resolve repeats by best hit.
        map<string,int> nhit;
        for(auto &h:hits)if(pass(h)){
            nhit[h.q]++;
            for(int i:h.pos){
                auto &n=cov.at(h.ref)[i];
                if(u.count(h.q))n=-1;
                else if(n>=0)n++;
            }
        }
        set<string> review,conflict;
        long bp=0;
        for(auto &h:hits)if(pass(h)&&!u.count(h.q)){
            const string &q=h.q;
            const auto &seq=pool.at(q);
            const string label=bins.count(q)?bins[q]:"below_cutoff";
            bool free=label=="below_cutoff"||label=="unbinned";
            auto &cv=cov.at(h.ref);
            int novel=0,unique=0;
            for(int i:h.pos)if(cv[i]>0){novel++;unique+=cv[i]==1;}
            if(!novel)continue;
            string state;
            if(!free){state="other_bin";conflict.insert(q);}
            else if(nhit[q]!=1)state="multiple_hits";
            else if(h.pos.size()*5<seq.size()*4)state="partial";
            else if(unique<200)state="low_unique_gain";
            else {
                state="review";
                check(review.insert(q).second,"repeated candidate");
                bp+=seq.size();
                if(cutoff==90)fasta<<">"<<q<<"\n"<<seq<<"\n";
            }
            if(cutoff==90)out<<q<<'\t'<<seq.size()<<'\t'<<label<<'\t'<<h.ref<<'\t'<<h.a<<'\t'<<h.b
                <<'\t'<<h.x<<'\t'<<h.y<<'\t'<<h.pid<<'\t'<<h.pos.size()<<'\t'<<novel<<'\t'<<unique<<'\t'<<state<<'\n';
        }
        // Flags for overlapping evidence. Union lengths count coordinates once.
        for(auto &h:hits)if(pass(h)&&!u.count(h.q)){
            bool free=!bins.count(h.q)||bins.at(h.q)=="unbinned";
            for(int i:h.pos){
                int &flag=cov.at(h.ref)[i];
                if(flag>0)flag|=(free?eligibleFlag:0)|(review.count(h.q)?reviewFlag:0);
            }
        }
        long native=0,extra=0,eligible=0,gain=0;
        for(auto &[r,v]:cov){
            int a=count(v.begin(),v.end(),-1);
            int b=count_if(v.begin(),v.end(),[](int n){return n>0;});
            int c=count_if(v.begin(),v.end(),[&](int n){return n>0&&(n&eligibleFlag);});
            int d=count_if(v.begin(),v.end(),[&](int n){return n>0&&(n&reviewFlag);});
            native+=a;extra+=b;eligible+=c;gain+=d;
            if(cutoff==90)gaps<<r<<'\t'<<o[r].size()-count(o[r].begin(),o[r].end(),'N')<<'\t'<<a<<'\t'<<b<<'\t'<<c<<'\t'<<d<<'\n';
        }
        check(gain<=eligible&&eligible<=extra&&native+extra<=called,"coverage invariant");
        stats<<cutoff<<"\t200\t"<<called<<'\t'<<native<<'\t'<<called-native<<'\t'<<extra<<'\t'<<eligible<<'\t'<<gain<<'\t'<<review.size()<<'\t'<<bp<<'\t'<<conflict.size()<<'\n';
    }
    for(auto *f:{&stats,&out,&fasta,&gaps})f->close();
    return 0;
} catch(const exception &e){cerr<<e.what()<<'\n';return 1;}
