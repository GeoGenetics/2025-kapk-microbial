// Compare the native and recruited Long pool against bin_32 on reciprocal coordinates.
// Run from the section 5 private figure directory. Inputs contain no reference substitutions.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using Genome=map<string,string>;
const string dataDir="extension/data/",tableDir="extension/tables/";
const string bases="ACGT",orig="original",lng="long_unmerged",outgroup="outgroup_GCA963719035";
void require(bool ok,const string& msg){if(!ok)throw runtime_error(msg);}
Genome fasta(const string& path){
 ifstream f(path);string k,line;Genome g;
 while(getline(f,line)){
  if(line.at(0)=='>'){k=line.substr(1,line.find_first_of(" \t")-1);require(!g.count(k),k);g[k]="";}
  else g.at(k)+=line;
 }
 require(f.eof()&&!g.empty(),path);return g;
}
char complement(char b){return string("TGCA").at(bases.find(b));}
bool tv(char a,char b){return (a=='A'||a=='G')!=(b=='A'||b=='G');}
struct Assembly{
 vector<int> idx;
 vector<string> names;
 map<string,int> offset;
 string seq;
 Assembly(const string& file){
  for(const auto &[id,s]:fasta(file)){
   offset[id]=seq.size();seq+=s;idx.insert(idx.end(),s.size(),names.size());
   names.push_back(id);
  }
 }
 string id(int j)const{return names.at(idx.at(j));}
};
struct Link{int o=-1,rev=0;char a='N',b='N';};
struct Panel{
 string originalCalls;
 vector<Link> link;vector<string> calls;
 Panel(const string& key,const Assembly& u,const Assembly& o,const vector<string>& tips){
  ifstream f(dataDir+key+".links");int j,prev=-1,n=0;Link l;vector<bool> used(o.seq.size());
  link.resize(u.seq.size());
  while(f>>j>>l.o>>l.rev>>l.a>>l.b){
   require(j>prev&&!used.at(l.o)&&u.seq.at(j)==l.b&&bases.find(l.b)!=string::npos,"U link");
   require((l.rev?complement(o.seq.at(l.o)):o.seq.at(l.o))==l.a,"O link");
   prev=j;used[l.o]=true;link[j]=l;n++;
  }
  require(f.eof()&&n==(key=="native"?718565:1038970),"link count");
  ifstream source(dataDir+key+"/original.seq");
  source>>originalCalls;require(originalCalls.size()==u.seq.size(),"original projection");
  int masked=0;
  for(int p=0;p<int(link.size());p++)if(link[p].o>=0){
    if(originalCalls[p]=='N')masked++;
    else require(originalCalls[p]==link[p].a,"original projection conflict");
  }
  require(masked==(key=="native"?51:52),"ambiguous projection count");
  for(auto& tip:tips){
   string s;ifstream input(dataDir+key+"/"+tip+".seq");input>>s;
   require(s.size()==u.seq.size(),"projection "+tip);calls.push_back(move(s));
  }
 }
};
struct Distance {int n=0,o=0,u=0,ot=0,ut=0;};
struct Summary{
 int n=0,d=0,t=0,ct=0,tc=0;map<string,int> diff;array<Distance,17> modern{};
 map<string,array<Distance,17>> bycontig;
 void add(const string& id, const Link& l,const Panel& p,int j){
  ct+=(l.a=='C'&&l.b=='T')||(l.a=='G'&&l.b=='A');
  tc+=(l.a=='T'&&l.b=='C')||(l.a=='A'&&l.b=='G');
  n++;d+=l.a!=l.b;t+=tv(l.a,l.b);diff[id]+=l.a!=l.b;
  auto &per=bycontig[id];
  for(int m=0;m<17;m++){
   char b=p.calls[m][j];if(b=='N')continue;
   for(auto v:{&modern[m], &per[m]}){v->n++;v->o+=b!=l.a;v->u+=b!=l.b;v->ot+=tv(b,l.a);v->ut+=tv(b,l.b);}
  }
 }
};
int main(){
 Assembly o("genomes/original.fa"),n("genomes/long_unmerged.fa"),e(dataDir+"expanded.fa");
 const Genome clock=fasta("inputs/Uboth.fa");
 vector<string> tips;for(const auto &[k,v]:clock)if(k!=orig&&k!=lng&&k!=outgroup)tips.push_back(k);
 require(tips.size()==17&&clock.size()==20,"panel");tips.push_back(outgroup);
 Panel a("native",n,o,tips),b("expanded",e,o,tips);
 vector<bool> ok(o.seq.size());ifstream good(dataDir+"O.valid");int i,k=0;
 while(good>>i){require(!ok.at(i-1),"duplicate original");ok[i-1]=true;k++;}
 require(k==1770514,"O depth");
 using Counts=array<int32_t,4>;
 vector<vector<Counts>> libs;
 for(string id:{"S13","S16","S17"}){
  vector<Counts> z(e.seq.size());ifstream f(dataDir+id+".counts",ios::binary);
  f.read((char*)z.data(),z.size()*sizeof(Counts));require(f.good()&&f.peek()==EOF,"counts");
  libs.push_back(move(z));
 }
 map<string,double> pid;
 ifstream rec("recruitment/candidates.tsv");string line;getline(rec,line);
 while(getline(rec,line)){
  stringstream ss(line);vector<string> row;string v;while(getline(ss,v,'\t'))row.push_back(v);
  if(row.at(12)=="review")require(pid.emplace(row[0],stod(row[8])).second,"candidate");
 }
 require(pid.size()==574 && n.names.size()==489 && e.names.size()==1063,"target size");
 map<string,Summary> cases;
 ifstream cross(dataDir+"crosswalk.tsv"),sel(dataDir+"columns.txt");getline(cross,line);
 ofstream lost(tableDir+"column-changes.tsv");lost<<"column\tcontig\tposition\tbin32\tlong\treason\n";
 vector<bool> preliminary(n.seq.size()),recorded(n.seq.size()),reciprocal(n.seq.size());
 ifstream before(dataDir+"selection.tsv"),coord(dataDir+"crosswalk.tsv");
 string ss0;getline(before,ss0);int num0=0;
 while(getline(before,ss0)){
  istringstream row(ss0);string id;int p,pass;char x,y;
  row>>id>>p>>x>>y>>pass;require(bool(row),"selection");
  int t=n.offset.at(id)+p-1;recorded.at(t)=true;preliminary.at(t)=pass;
  require(e.seq.at(e.offset.at(id)+p-1)==n.seq.at(t)||e.seq.at(e.offset.at(id)+p-1)=='N',"orientation");
  if(pass)num0++;
 }
 require(num0==298512,"prior assignment count");
 getline(coord,ss0);int nt=0;
 while(getline(coord,ss0)){istringstream row(ss0);string id;int cl,p;row>>cl>>id>>p;int t=n.offset.at(id)+p-1;
  require(preliminary.at(t),"original reciprocal projection");reciprocal.at(t)=true;nt++;}
 require(nt==295342,"reciprocal total");
 map<int,pair<int,string>> changed;
 vector<bool> original_set(n.seq.size()),stable_set(e.seq.size());
 int col,current=0,q=0;
 while(sel>>col){
  while(current<col){require(bool(getline(cross,line)),"coordinate missing");current++;}
  istringstream row(line);string cu,co;char sign,x,y;int z,w,c;
  row>>c>>cu>>z>>co>>w>>sign>>x>>y;
  int p=n.offset.at(cu)+z-1,u=e.offset.at(cu)+z-1;
  auto l=a.link.at(p),m=b.link.at(u);
  require(c==col&&l.a==x&&l.b==y&&l.rev==(sign=='-')&&l.o==o.offset.at(co)+w-1,"coordinate");
  require(x==clock.at(orig).at(q)&&y==clock.at(lng).at(q),"clock bases");
  bool same=true;
  for(int r=0;r<18;r++){
   require(clock.at(tips[r]).at(q)==a.calls[r].at(p),"native projection");
   if(a.calls[r][p]!=b.calls[r][u])same=false;
  }
  original_set[p]=true;cases["clock"].add(cu,l,a,p);q++;
  string why;
  if(e.seq[u]!=y){require(e.seq[u]=='N' && x==y,"unexpected call loss");why="call";}
  else if(b.originalCalls[u]!=x||l.o!=m.o||l.rev!=m.rev||x!=m.a)why="reciprocity";
  else if(!same)why="panel";
  if(why.empty()){stable_set[u]=true;cases["stable"].add(cu,m,b,u);}
  else {changed[p]={q,why};cases["lost_"+why].add(cu,l,a,p);lost<<q<<'\t'<<cu<<'\t'<<z<<'\t'<<x<<'\t'<<y<<'\t'<<why<<'\n';}
 }
 require(q==293676&&cases["clock"].d==318&&cases["stable"].n==291457&&cases["stable"].d==268,"clock control");
 ofstream missing(tableDir+"lost-with-read-support.tsv");
 missing<<"clock_column\tcontig\tposition\tbin32\tlong\tchange\n";
 ofstream candidates(tableDir+"added-contigs.tsv");
 candidates<<"contig\tguide_identity\tlength\tcallable\tpaired\tsupported\tdifferences\ttransversions\n";
 for(int stage=0;stage<2;stage++){
  const auto& g=stage?e:n;const auto& m=stage?b:a;
  string name=stage?"expanded":"native";
  for(const auto& id:g.names){
   int start=g.offset.at(id),ext=e.offset.at(id),len=0,called=0,pairs=0,supp=0,dif=0,trans=0;
   bool extra=!n.offset.count(id);require(extra==bool(pid.count(id)),"origin");
   for(int j=start;j<int(g.seq.size())&&g.id(j)==id;j++){
    len++;called+=g.seq[j]!='N';auto l=m.link[j];if(l.o<0)continue;
    cases[name+"_links"].add(id,l,m,j);
    if(m.originalCalls[j]!=l.a)continue;
    pairs++;
    cases[name+"_pair"].add(id,l,m,j);
    int modern=0;for(auto& t:m.calls)modern+=t[j]!='N';
    if(modern<15)continue;
    cases[name+"_panel"].add(id,l,m,j);
    int p=ext+j-start,total=0,agree=0,count=0,strong=0;
    for(const auto& s:libs){
     const auto& obs=s.at(p);int depth=obs[0]+obs[1]+obs[2]+obs[3],support=obs.at(bases.find(l.b));
     total+=depth;agree+=support;count+=support*2>depth;strong+=(support>=2 && support*2>depth);
    }
    if(!ok[l.o]||agree<3||agree*2<=total)continue;
    cases[name+"_support"].add(id,l,m,j);supp++;dif+=l.a!=l.b;trans+=tv(l.a,l.b);
    if(!stage){
     if(changed.count(j)){
      const auto& loss=changed.at(j);
      missing<<loss.first<<'\t'<<id<<'\t'<<j-start+1<<'\t'<<l.a<<'\t'<<l.b<<'\t'<<loss.second<<'\n';
     }
     require(recorded.at(j),"missing from prior native panel "+id+" "+to_string(j));
     require(!preliminary[j]||reciprocal[j],"missing prior reciprocal");
     if(!original_set[j])cases[preliminary[j]?"native_failed_marked":"native_failed_initial"].add(id,l,m,j);
    }
    if(stage&&!stable_set[j]){
     string outside;
     if(extra)outside="new_contig";
     else{
      int old=n.offset.at(id)+j-start;
      if(original_set[old])outside="reprojected";
      else if(reciprocal[old])outside="failed_marked";
      else if(preliminary[old])outside="changed_coordinates";
      else if(a.link.at(old).o<0||a.originalCalls[old]=='N')outside="new_coordinate";
      else { int ac=0;for(auto& t:a.calls)ac+=t[old]!='N';
             outside=ac<15?"new_panel":"failed_initial"; }
     }
     cases["outside_"+outside].add(id,l,m,j);
    }
    if(!stage)cases[original_set[j]?"native_in_clock":"native_outside_clock"].add(id,l,m,j);
    if(stage)cases[stable_set[j]?"expanded_in_stable":"expanded_outside_stable"].add(id,l,m,j);
    if(strong>=2)cases[name+"_two_strong"].add(id,l,m,j);
    if(count>=2)cases[name+"_two"].add(id,l,m,j);
    if(modern==18)cases[name+"_complete"].add(id,l,m,j);
    if(!stage)continue;
    if(extra)cases["added_support"].add(id,l,m,j);
    if(!extra||pid.at(id)>=92)cases["expanded_92"].add(id,l,m,j);
    if(!extra||pid.at(id)>=95)cases["expanded_95"].add(id,l,m,j);
    if(id!="k119_180625")cases["expanded_omit"].add(id,l,m,j);
   }
   if(extra)candidates<<id<<'\t'<<pid.at(id)<<'\t'<<len<<'\t'<<called<<'\t'<<pairs<<'\t'<<supp<<'\t'<<dif<<'\t'<<trans<<'\n';
  }
 }
 ofstream result(tableDir+"sensitivity.tsv"),modern(tableDir+"references.tsv"),parts(tableDir+"contigs.tsv");
 result<<"case\tsites\tdifferences\ttransversions\tidentity_pct\tcontigs\tcloser_bin32\tequal\tcloser_long\n"<<fixed<<setprecision(6);
 modern<<"case\tgenome\tpositions\tbin32_differences\tlong_differences\tdelta\tbin32_tv\tlong_tv\tdelta_tv\n";
 parts<<"case\tcontig\tdifferences\n";
 ofstream omit(tableDir+"omit-one.tsv");
 omit<<"case\tomitted\tmin_delta\tmedian_delta\tmax_delta\tcloser_bin32\tequal\tcloser_long\tmedian_delta_tv\n"<<fixed<<setprecision(5);
 ofstream spectra(tableDir+"substitutions.tsv");
 spectra<<"case\tdifferences\tCT_GA\tTC_AG\ttransversions\n";
 for(auto& [key,s]:cases){
  require(s.ct+s.tc+s.t==s.d,"spectrum");
  spectra<<key<<'\t'<<s.d<<'\t'<<s.ct<<'\t'<<s.tc<<'\t'<<s.t<<'\n';
  int pos=0,neg=0;require(s.n>0&&s.d>=s.t,"counts");
  for(int i=0;i<17;i++){
   auto v=s.modern[i];pos+=v.u>v.o;neg+=v.o>v.u;
   modern<<key<<'\t'<<tips[i]<<'\t'<<v.n<<'\t'<<v.o<<'\t'<<v.u<<'\t'<<v.u-v.o<<'\t'<<v.ot<<'\t'<<v.ut<<'\t'<<v.ut-v.ot<<'\n';
  }
  if(key.find("lost_")!=0&&key.find("outside_")!=0&&key.find("native_failed")!=0)for(const auto& [id,counts]:s.bycontig){
   vector<double> gaps,tvs;int op=0,on=0;
   for(int m=0;m<17;m++){
    const auto& total=s.modern[m];const auto& sub=counts[m];
    int denominator=total.n-sub.n;
    int difference=(total.u-sub.u)-(total.o-sub.o);
    require(denominator>0,"empty omission sample");
    gaps.push_back(1e5*difference/denominator);op+=difference>0;on+=difference<0;
    tvs.push_back(1e5*((total.ut-sub.ut)-(total.ot-sub.ot))/denominator);
   }
   sort(gaps.begin(),gaps.end());sort(tvs.begin(),tvs.end());
   omit<<key<<'\t'<<id<<'\t'<<gaps.front()<<'\t'<<gaps.at(8)<<'\t'<<gaps.back()<<'\t'<<op<<'\t'<<17-on-op<<'\t'<<on<<'\t'<<tvs.at(8)<<'\n';
  }
  for(const auto &[id,num]:s.diff)parts<<key<<'\t'<<id<<'\t'<<num<<'\n';
  result<<key<<'\t'<<s.n<<'\t'<<s.d<<'\t'<<s.t<<'\t'<<100.0*(s.n-s.d)/s.n<<'\t'<<s.diff.size()<<'\t'<<pos<<'\t'<<17-pos-neg<<'\t'<<neg<<'\n';
 }
 require(cases.at("native_links").n==718565&&cases.at("expanded_links").n==1038970,"overlap");
 require(cases.at("native_pair").n==718565-51&&cases.at("expanded_pair").n==1038970-52,"unambiguous projections");
 require(cases.at("expanded_omit").n<=cases.at("expanded_support").n,"omit");
 require(spectra.good()&&missing.good()&&omit.good()&&result.good()&&modern.good()&&parts.good()&&candidates.good()&&lost.good(),"write error");
}
