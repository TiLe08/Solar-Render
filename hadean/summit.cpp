#include "summit.hpp"
namespace summit {
V lunar,light;
double altitude(double az){
 // Scan from above to avoid skipping a high rim, then bracket its silhouette.
 double high=9.,low=-5.;
 for(double h=high;h>low;h-=.04){
  if(blocked(eyePt,direction(az,h),160000)){
   low=h;high=h+.04;break;
  }
 }
 for(int j=0;j<13;j++){
  double h=(low+high)*.5;
  if(blocked(eyePt,direction(az,h),160000))low=h;else high=h;
 }
 return high;
}
void setup(){
 seed=0;for(int i=0;i<1024*1024;i++)lut[i]=2*rnd(i)-1;
 terrain();clasts();build();
}
}
namespace summit {
#include "light.hpp"
int render(const char* out){
 W=readnum();H=readnum();spp=readnum();
 double pitch=readnum(),hfov=readnum();
 lunar=readv();light=readv();radMoon=.5*rad*readnum();tau=readv();thick=readv();
 for(auto& c:planck)c=readv();
 for(int i=0;i<600;i++){appH[i]=readnum();trueH[i]=readnum();mass[i]=readnum();}
 V forward=direction(0,pitch),up=direction(0,pitch+90);
 px=2*tan(hfov*rad*.5)/W;
 vector<array<F,2>> image(W*H,{F({}),F({})});
 #pragma omp parallel for schedule(dynamic,2)
 for(int j=0;j<H;j++){
  for(int i=0;i<W;i++){
   V one{},two{};rng=hash32(j*W+i);
   double a=draw(),b=draw();
   for(int k=0;k<spp;k++){
    double u=spp==1?.5:fmod(a+(k+.5)/spp,1.),v=spp==1?.5:fmod(b+k*.61803398875,1.);
    V d=(forward+X*((i+u-.5*W)*px)+up*((.5*H-j-v)*px)).unit();
    Pair c=summit::trace(d);one=one+c.thin;two=two+c.deep;
   }
   image[j*W+i]={one*(1./spp),two*(1./spp)};
  }
  if(j%250==0)fprintf(stderr,"row %d\n",j);
 }
 FILE* file=fopen(out,"wb");if(!file)return 1;
 return fwrite(image.data(),sizeof(array<F,2>),image.size(),file)==image.size()?0:2;
}
}
int main(int argc,char** argv){
 using namespace summit;
 setup();
 if(argc==1){
 for(int i=-1900;i<=1900;i++)printf("%.3f %.6f\n",i*.01,altitude(i*.01));
 return 0;
 }
 return render(argv[1]);
}
