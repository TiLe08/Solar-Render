// Reads the sky that engine/weather/sky.cpp computed, for a renderer of any world. No dependencies.
// Light is linear RGB. A white card facing the star outside the air has the value 1.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>
namespace weather{
struct Color{double r=0,g=0,b=0;};
struct Layer{
 bool on=false;int W=0,H=0,dw=0,dh=0,gw=0,gh=0,n=0,S=0;float q[16]{};std::vector<float> sky,dome,light,pass,shade;std::vector<double> stops;float under[3]{};
 bool load(const std::string &path){
   FILE *f=fopen(path.c_str(),"rb");if(!f)return false;int h[8];bool ok=fread(h,4,8,f)==8&&fread(q,4,16,f)==16;
   auto get=[&](std::vector<float> &a,size_t m){a.resize(m);ok=ok&&fread(a.data(),4,m,f)==m;};
   if(ok){W=h[0];H=h[1];dw=h[2];dh=h[3];gw=h[4];gh=h[5];n=h[6];S=h[7];get(sky,size_t(W)*H*6);get(dome,size_t(dw)*dh*3);ok=ok&&fread(under,4,3,f)==3;
     stops.resize(n);ok=ok&&fread(stops.data(),8,n,f)==size_t(n);get(light,size_t(gw)*gh*n*3);get(pass,size_t(gw)*gh*n*3);get(shade,size_t(S)*S);}
   fclose(f);return on=ok;
 }
 // Direct light of the star on the ground, without the shade of clouds.
 Color beam()const{return {q[10],q[11],q[12]};}
 // Share of it that clouds let through to a place x m east and y m north.
 double sunny(double x,double y)const{return blend(shade.data(),S,S,1,0,(x/q[13]+.5)*S-.5,(y/q[13]+.5)*S-.5,false);}
 // Place of a direction in the picture, false outside of it.
 bool place(double x,double y,double z,double &u,double &v)const{
   double c=x*q[0]+y*q[1]+z*q[2];if(c<=1e-6)return false;
   u=.5*W+(x*q[3]+y*q[4]+z*q[5])/c/q[9];v=.5*H-(x*q[6]+y*q[7]+z*q[8])/c/q[9];return u>=0&&v>=0&&u<=W&&v<=H;
 }
 // Light of air and clouds in front of the open sky, and what they let through from beyond.
 void open(double x,double y,double z,Color &L,Color &T)const{
   double u,v;if(place(x,y,z,u,v)){auto g=[&](int c){return blend(sky.data(),W,H,6,c,u-.5,v-.5,false);};L={g(0),g(1),g(2)};T={g(3),g(4),g(5)};return;}
   L=around(x,y,z);T={1,1,1};
 }
 // The same light from any direction, coarse, for lighting surfaces. Below the horizon it is the lit ground.
 Color around(double x,double y,double z)const{
   double s=std::sqrt(std::max(0.,z)),a=(std::atan2(x,y)/6.283185307179586+1)*dw-.5,b=s*dh-.5;Color c{blend(dome.data(),dw,dh,3,0,a,b,true),blend(dome.data(),dw,dh,3,1,a,b,true),blend(dome.data(),dw,dh,3,2,a,b,true)};
   if(z<0){double t=std::min(1.,-z*6);t=t*t*(3-2*t);c={c.r+(under[0]-c.r)*t,c.g+(under[1]-c.g)*t,c.b+(under[2]-c.b)*t};}return c;
 }
 // Air light in front of something t m away, and what gets through. Outside the picture the nearest edge counts.
 void haze(double x,double y,double z,double t,Color &L,Color &T)const{
   double u,v;place(x,y,z,u,v);int k=std::min(int(std::lower_bound(stops.begin(),stops.end(),t)-stops.begin()),n-1);double lo=k?stops[k-1]:0,f=std::clamp((t-lo)/(stops[k]-lo),0.,1.);
   auto g=[&](const std::vector<float> &a,int c,double none){double p=k?blend(a.data(),gw,gh,3*n,3*(k-1)+c,u/8,v/8,false):none,r=blend(a.data(),gw,gh,3*n,3*k+c,u/8,v/8,false);return p+(r-p)*f;};
   L={g(light,0,0),g(light,1,0),g(light,2,0)};T={g(pass,0,1),g(pass,1,1),g(pass,2,1)};
 }
 static double blend(const float *a,int w,int h,int size,int c,double u,double v,bool wrap){
   if(!wrap)u=std::clamp(u,0.,w-1.);v=std::clamp(v,0.,h-1.);int i=int(u),j=std::min(int(v),h-1),I=i+1,J=std::min(j+1,h-1);double f=u-i,g=v-j;if(wrap){i%=w;I%=w;}else I=std::min(I,w-1);
   auto s=[&](int p,int q){return double(a[(size_t(q)*w+p)*size+c]);};return (s(i,j)*(1-f)+s(I,j)*f)*(1-g)+(s(i,J)*(1-f)+s(I,J)*f)*g;
 }
};
}
