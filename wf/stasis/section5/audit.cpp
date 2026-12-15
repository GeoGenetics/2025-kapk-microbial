#include <htslib/sam.h>
#include <cstring>
#include <iostream>
#include <map>
#include <string>
#include <vector>
int main(int argc,char** argv){
 if(argc!=2)return 2;
 samFile* f=sam_open(argv[1],"rb"); if(!f)return 2;
 auto* h=sam_hdr_read(f); auto* b=bam_init1();
 struct End {bam1_core_t c; double p;};
 std::map<std::string,std::vector<End>> pairs;
 int rc;
 while((rc=sam_read1(f,h,b))>=0){
  auto c=b->core;
  if((c.flag&(BAM_FUNMAP|BAM_FSECONDARY|BAM_FSUPPLEMENTARY|BAM_FMUNMAP))||!(c.flag&BAM_FPAIRED))continue;
  auto* z=bam_aux_get(b,"ZU");
  if(z && strcmp(bam_aux2Z(z),"single-mate")==0)continue;
  auto* p=bam_aux_get(b,"ZP"); if(!p)return 3;
  pairs[bam_get_qname(b)].push_back({c,bam_aux2f(p)});
 }
 if(rc!=-1)return 4;
 for(const auto& [name,v]:pairs){
  if(v.size()!=2){std::cerr<<"unexpected primary count "<<name<<" "<<v.size()<<"\n";return 5;}
  const auto& a=v[0].c;const auto& d=v[1].c;
  if(a.mtid!=d.tid || d.mtid!=a.tid || a.pos!=d.mpos || d.pos!=a.mpos || !((a.flag^d.flag)&BAM_FREAD1)){std::cerr<<"mate pointers inconsistent "<<name<<"\n";return 6;}
  if(a.tid!=d.tid)continue;
  const char* reason=nullptr;
  if(a.isize==0 && d.isize==0)reason="unknown_insert";
  else if(a.isize!=-d.isize)return 7;
  else if(!((a.flag^d.flag)&BAM_FREVERSE))reason="same_strand";
  else if(v[0].p!=v[1].p)return 8;
  if(reason)std::cout<<name<<"\t"<<reason<<"\n";
 }
 bam_destroy1(b);sam_hdr_destroy(h);sam_close(f);
}
