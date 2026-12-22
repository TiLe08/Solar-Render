#pragma once
// Small vectors, random numbers and noise for the ground. Needs nothing from any renderer.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <vector>
namespace terra{
constexpr double TAU=6.283185307179586;
struct P{ // Point, direction or color in single precision.
 float x=0,y=0,z=0;
 P operator+(P v)const{return {x+v.x,y+v.y,z+v.z};}
 P operator-(P v)const{return {x-v.x,y-v.y,z-v.z};}
 P operator*(float k)const{return {x*k,y*k,z*k};}
 float dot(P v)const{return x*v.x+y*v.y+z*v.z;}
 P cross(P v)const{return {y*v.z-z*v.y,z*v.x-x*v.z,x*v.y-y*v.x};}
 float len()const{return std::sqrt(dot(*this));}
 P unit()const{return *this*(1/std::max(1e-20f,len()));}
 float operator[](int k)const{return k==0?x:k==1?y:z;}
};
inline P low(P a,P b){return {std::min(a.x,b.x),std::min(a.y,b.y),std::min(a.z,b.z)};}
inline P high(P a,P b){return {std::max(a.x,b.x),std::max(a.y,b.y),std::max(a.z,b.z)};}
inline double clip(double a){return a<0?0:a>1?1:a;}
inline double ease(double a,double b,double x){x=clip((x-a)/(b-a));return x*x*(3-2*x);}
inline double lerp(double a,double b,double t){return a+(b-a)*t;}
inline double square(double x){return x*x;}
inline uint32_t stir(uint32_t x){x^=x>>16;x*=0x7feb352d;x^=x>>15;x*=0x846ca68b;x^=x>>16;return x;}
inline uint32_t stir(uint32_t a,uint32_t b){return stir(a^(stir(b+0x9e3779b9u)+0x7f4a7c15u+(a<<6)+(a>>2)));}
inline uint32_t cell(int64_t i,int64_t j,uint32_t key){return stir(uint32_t(i)*73856093u^uint32_t(j)*19349663u,key);}
inline double part(uint32_t h){return (h>>8)*(1./16777216.);}
struct Dice{uint32_t s;double operator()(){s=stir(s+0x9e3779b9u);return part(s);}double operator()(double a,double b){return a+(b-a)*(*this)();}};
// Gradient noise, about -1 to 1. Unlike value noise it has no blocky look, and it is zero-mean at every scale.
inline double slopes(uint32_t h,double x,double y){
 static const double g[16][2]={{1,0},{.9239,.3827},{.7071,.7071},{.3827,.9239},{0,1},{-.3827,.9239},{-.7071,.7071},{-.9239,.3827},
  {-1,0},{-.9239,-.3827},{-.7071,-.7071},{-.3827,-.9239},{0,-1},{.3827,-.9239},{.7071,-.7071},{.9239,-.3827}};
 const double *q=g[h>>28];return q[0]*x+q[1]*y;
}
inline double wave(double x,double y,uint32_t key){
 double fx=std::floor(x),fy=std::floor(y);int64_t i=int64_t(fx),j=int64_t(fy);x-=fx;y-=fy;
 double u=x*x*x*(x*(x*6-15)+10),v=y*y*y*(y*(y*6-15)+10);
 return 1.5*lerp(lerp(slopes(cell(i,j,key),x,y),slopes(cell(i+1,j,key),x-1,y),u),lerp(slopes(cell(i,j+1,key),x,y-1),slopes(cell(i+1,j+1,key),x-1,y-1),u),v);
}
// Several octaves, each turned against the last.
inline double waves(double x,double y,int n,uint32_t key,double gain=.5){
 double a=1,sum=0,all=0;
 for(int i=0;i<n;i++){sum+=a*wave(x,y,key+i*101);all+=a*a;a*=gain;double t=x;x=1.62*x-1.18*y+31.7;y=1.18*t+1.62*y+17.3;}
 return sum/std::sqrt(std::max(all,1e-9));
}
// In three dimensions, for the faces of stones.
inline float wave(P p,uint32_t key){
 float fx=std::floor(p.x),fy=std::floor(p.y),fz=std::floor(p.z);int i=int(fx),j=int(fy),k=int(fz);
 float x=p.x-fx,y=p.y-fy,z=p.z-fz,u=x*x*x*(x*(x*6-15)+10),v=y*y*y*(y*(y*6-15)+10),w=z*z*z*(z*(z*6-15)+10);
 auto g=[&](int a,int b,int c){
   uint32_t h=stir(uint32_t(i+a)*73856093u^uint32_t(j+b)*19349663u^uint32_t(k+c)*83492791u^key)>>28;float X=x-a,Y=y-b,Z=z-c;
   float p=h<8?X:Y,q=h<4?Y:h==12||h==14?X:Z;return ((h&1)?-p:p)+((h&2)?-q:q);};
 auto l=[](float a,float b,float t){return a+(b-a)*t;};
 return l(l(l(g(0,0,0),g(1,0,0),u),l(g(0,1,0),g(1,1,0),u),v),l(l(g(0,0,1),g(1,0,1),u),l(g(0,1,1),g(1,1,1),u),v),w);
}
inline float waves(P p,int n,uint32_t key,float gain=.5f){
 float a=1,sum=0,all=0;
 for(int i=0;i<n;i++){sum+=a*wave(p,key+i*101);all+=a*a;a*=gain;p={p.y*2.03f+5.1f,p.z*2.03f+11.7f,p.x*2.03f+1.3f};}
 return sum/std::sqrt(std::max(all,1e-9f));
}
}
