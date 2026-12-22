// Lights in the sky that engine/lights.py computed for one camera: comets, aurora, plumes.
// Each layer adds light and may dim what lies behind it. No dependencies.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>
namespace lights{
struct Light{double r=0,g=0,b=0,through=1;};
struct Layer{
 bool on=false;int W=0,H=0,dw=0,dh=0;float q[10]{};std::vector<float> frame,dome;
 bool load(const std::string &path){
   FILE *f=fopen(path.c_str(),"rb");if(!f)return false;int h[4];bool ok=fread(h,4,4,f)==4&&fread(q,4,10,f)==10;
   if(ok){W=h[0];H=h[1];dw=h[2];dh=h[3];frame.resize(size_t(W)*H*4);dome.resize(size_t(dw)*dh*3);
     ok=fread(frame.data(),4,frame.size(),f)==frame.size()&&fread(dome.data(),4,dome.size(),f)==dome.size();}
   fclose(f);return on=ok;
 }
 // Inside the picture the fine image, outside of it a coarse map by azimuth and height.
 Light at(double x,double y,double z)const{
   if(!on)return {};
   double c=x*q[0]+y*q[1]+z*q[2];
   if(c>1e-6){
     double u=.5*W+(x*q[3]+y*q[4]+z*q[5])/c/q[9],v=.5*H-(x*q[6]+y*q[7]+z*q[8])/c/q[9];
     if(u>=0&&v>=0&&u<=W&&v<=H){auto g=[&](int k){return blend(frame.data(),W,H,4,k,u-.5,v-.5,false);};return {g(0),g(1),g(2),g(3)};}
   }
   return around(x,y,z);
 }
 Light around(double x,double y,double z)const{
   if(!dw)return {};
   double u=(std::atan2(x,y)/6.283185307179586+1)*dw-.5,v=(std::asin(std::clamp(z,-1.,1.))/3.141592653589793+.5)*dh-.5;
   auto g=[&](int k){return blend(dome.data(),dw,dh,3,k,u,v,true);};return {g(0),g(1),g(2),1};
 }
 static double blend(const float *a,int w,int h,int size,int k,double u,double v,bool wrap){
   v=std::clamp(v,0.,h-1.);if(!wrap)u=std::clamp(u,0.,w-1.);
   int i=int(u),j=int(v),I=i+1,J=std::min(j+1,h-1);double f=u-i,g=v-j;if(wrap){i%=w;I%=w;}else I=std::min(I,w-1);
   auto s=[&](int p,int q){return double(a[(size_t(q)*w+p)*size+k]);};return (s(i,j)*(1-f)+s(I,j)*f)*(1-g)+(s(i,J)*(1-f)+s(I,J)*f)*g;
 }
};
}
