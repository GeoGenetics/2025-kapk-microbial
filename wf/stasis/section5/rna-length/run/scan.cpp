// Longest exact match (>=31 nt) of each mate, either strand, to each bin_32 gene. Input: vdb-dump READ_LEN<TAB>READ
#include <bits/stdc++.h>
using namespace std; typedef uint64_t u; static int C[256]; const int K=31; const u M=(1ULL<<62)-1;
int main(int c,char**v){ fill(C,C+256,-1);C['A']=0;C['C']=1;C['G']=2;C['T']=3;
 vector<string> genes; unordered_multimap<u,pair<int,int>> T; vector<bool> B(1ULL<<28);
 ifstream f(v[1]); string g,s; while(f>>g>>s){int id=genes.size();genes.push_back(g);u h=0;int n=0;
  for(int i=0;i<(int)s.size();i++){int b=C[(int)s[i]];if(b<0){n=0;h=0;continue;}h=((h<<2)|b)&M;if(++n>=K){T.emplace(h,make_pair(id,i-K+1));B[h&((1ULL<<28)-1)]=1;}}}
 char*buf=0;size_t L=0;long n=0,hit=0;
 while(getline(&buf,&L,stdin)>0){n++;char*r=strchr(buf,'\t');if(!r)return 2;int a=atoi(buf),b=atoi(strchr(buf,',')+1);r++;r[strcspn(r,"\n")]=0;if((int)strlen(r)!=a+b)return 3;
  map<int,int> best;
  for(int m=0;m<2;m++){string x(r+(m?a:0),m?b:a);for(int o=0;o<2;o++){
    if(o){reverse(x.begin(),x.end());for(char&q:x)q=q=='A'?'T':q=='C'?'G':q=='G'?'C':q=='T'?'A':'N';}
    u h=0;int k=0;map<pair<int,int>,pair<int,int>> run; // gene,diagonal -> last start, run length
    for(int i=0;i<(int)x.size();i++){int z=C[(int)x[i]];if(z<0){k=0;h=0;continue;}h=((h<<2)|z)&M;if(++k<K||!B[h&((1ULL<<28)-1)])continue;
     auto e=T.equal_range(h);for(auto t=e.first;t!=e.second;++t){int st=i-K+1;auto&R=run[{t->second.first,t->second.second-st}];R.second=(R.second&&R.first==st-1)?R.second+1:1;R.first=st;int len=R.second+K-1;int&w=best[t->second.first];w=max(w,len);}}}}
  if(best.size()){hit++;printf("%ld\t%s\t",n,r);bool q=0;for(auto&p:best){printf("%s%s:%d",q?",":"",genes[p.first].c_str(),p.second);q=1;}puts("");}}
 cerr<<n<<" spots "<<hit<<" with matches\n";return n==atol(v[2])?0:4;}
