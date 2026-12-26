#include <png.h>
#include <vector>
#include <cmath>
#include <algorithm>
#include <iostream>
using namespace std;
int main(int argc,char**argv){
 if(argc!=4)return 1;
 png_image im{};im.version=PNG_IMAGE_VERSION;
 if(!png_image_begin_read_from_file(&im,argv[1]))return 2;
 im.format=PNG_FORMAT_RGBA;
 vector<unsigned char> data(PNG_IMAGE_SIZE(im));
 if(!png_image_finish_read(&im,nullptr,data.data(),0,nullptr))return 3;
 int w=im.width,h=im.height;
 vector<unsigned char> mask(w*h);
 // Separate the indigo sticks from subunit colours before adding the white halo.
 for(int i=0;i<w*h;++i){auto c=&data[i*4];mask[i]=c[3]>=128 && c[2]>1.65*max(c[0],c[1]);}
 double radius=stod(argv[3]);int k=ceil(radius+1);
 vector<double> dist(w*h,1e9);
 for(int y=k;y<h-k;y++)for(int x=k;x<w-k;x++){
   int i=y*w+x;
   if(!mask[i] || (mask[i-1]&&mask[i+1]&&mask[i-w]&&mask[i+w]))continue;
   for(int a=-k;a<=k;a++)for(int b=-k;b<=k;b++){
    int j=i+a*w+b;
    if(!mask[j])dist[j]=min(dist[j],double(a*a+b*b));
   }
 }
 int cnt=0;
 for(int i=0;i<w*h;i++){
   if(mask[i] || dist[i]>1e5)continue;
   double coverage=clamp(radius+.85-sqrt(dist[i]),0.,1.);
   auto c=&data[i*4];
   if(coverage<=0 || !c[3])continue;
   for(int t=0;t<3;t++)c[t]=lround(coverage*255+(1-coverage)*c[t]);
   cnt++;
 }
 if(!cnt||!png_image_write_to_file(&im,argv[2],0,data.data(),0,nullptr))return 4;
 cout<<argv[1]<<" outlined pixels "<<cnt<<endl;
}
