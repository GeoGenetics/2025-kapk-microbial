#include <iostream>
#include <sstream>
#include <fstream>
#include <vector>
#include <map>
#include <string>
#include <cctype>
#include <stdexcept>
using namespace std;
struct Row {long long used=0,opp=0,hit=0,ctrl=0,rev=0;};
void need(bool x,string msg){if(!x)throw runtime_error(msg);}
char comp(char x){return x=='A'?'T':x=='T'?'A':x=='C'?'G':x=='G'?'C':'N';}
int main(int argc,char**argv){
 need(argc==3,"assembly and sample required");ios::sync_with_stdio(false);cin.tie(nullptr);
 string lib=argv[2],id,s;map<string,string> refs;
 ifstream in(argv[1]);while(getline(in,s)){if(s.empty())continue;if(s[0]=='>'){istringstream h(s.substr(1));h>>id;need(!refs.count(id),"FASTA IDs");}else refs[id]+=s;}
 need(refs.size()==(lib=="119_50"?381:489),"assembly contigs");
 map<pair<string,int>,Row> counts;map<string,long long> audit;map<string,long long> bases;
 while(getline(cin,s)){
  if(s.empty())continue;
  istringstream f(s);string name,ct,cg,mate,q,qual;int flag,pos,mq,mp,tlen;
  need(bool(f>>name>>flag>>ct>>pos>>mq>>cg>>mate>>mp>>tlen>>q>>qual),"SAM parse");
  audit["input"]++;
  if(flag&(4|512|2048|1024)){audit["flagged"]++;continue;}
  if(flag&256)audit["secondary_in_input"]++;
  if(!refs.count(ct)){audit["nonfocal"]++;continue;}
  bool rev=flag&16, paired=flag&1;
  bool merged=lib=="119_50"&&!paired&&name.rfind("M_",0)==0;
  if(!merged&&(!paired||flag&8||mate!="="||!((flag&64)^(flag&128))||bool(flag&32)==rev||(rev?mp>pos:mp<pos))){audit["other_geometry"]++;continue;}
  string stream=merged?"merged":"paired";
  audit[stream+"_before_length"]++;
  int n=q.size();if(n<30||qual.size()!=q.size()||(paired&&abs(tlen)<30)){audit["short_or_no_qualities"]++;continue;}
  if(cg.find('H')!=string::npos){audit["hardclip"]++;continue;}
  vector<int> p(n,-1);int x=pos-1,l=0,k=0;
  for(char op:cg){
   if(isdigit(op)){k=k*10+op-'0';continue;}
   need(k>0,"CIGAR length");
   if(op=='M'||op=='='||op=='X'){need(l+k<=n,"read length");while(k--){p[l++]=x++;}}
   else if(op=='D'||op=='N')x+=k;
   else if(op=='I'||op=='S')l+=k;
   else need(op=='P',"CIGAR");k=0;
  }
  const string& ref=refs.at(ct);
  need(l==n&&x<=int(ref.size()),"reference bounds");
  audit[stream+"_alignments"]++;if(flag&256)audit["secondary_used"]++;
  for(int side=0;side<2;side++){
   if(paired&&((side==0&&!(flag&64))||(side==1&&!(flag&128))))continue;
   // SAM stores a reverse alignment reverse-complemented. Express both ends looking inwards.
   bool right=merged?(rev!=bool(side)):rev;
   for(int d=0;d<15;d++){
    int j=right?n-1-d:d;if(p[j]<0||qual[j]<63)continue;
    char a=ref[p[j]],b=q[j];if(right){a=comp(a);b=comp(b);}
    if(string("ACGT").find(a)==string::npos||string("ACGT").find(b)==string::npos)continue;
    auto& t=counts[{stream+(side?"_3":"_5"),d+1}];t.used++;
    if(a=='C'){t.opp++;t.hit+=b=='T';}
    if(a=='G'){t.ctrl++;t.rev+=b=='A';}
   }
  }
 }
 need(!counts.empty(),"no valid records");
 cout<<"library\tstream_end\tposition\tbases\topp\thits\tcontrol_opp\tcontrol_hits\n";
 for(auto&kv:counts){auto&t=kv.second;cout<<lib<<'\t'<<kv.first.first<<'\t'<<kv.first.second<<'\t'<<t.used<<'\t'<<t.opp<<'\t'<<t.hit<<'\t'<<t.ctrl<<'\t'<<t.rev<<'\n';}
 for(auto&z:audit)cerr<<lib<<'\t'<<z.first<<'\t'<<z.second<<'\n';
}
