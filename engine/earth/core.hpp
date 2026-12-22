// Vectors, random numbers and noise shared by the Earth renderer.
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>
using std::vector;
constexpr float PI=3.14159265358979f;
struct V{
 float x=0,y=0,z=0;
 V operator+(V v)const{return {x+v.x,y+v.y,z+v.z};}
 V operator-(V v)const{return {x-v.x,y-v.y,z-v.z};}
 V operator-()const{return {-x,-y,-z};}
 V operator*(float k)const{return {x*k,y*k,z*k};}
 V operator*(V k)const{return {x*k.x,y*k.y,z*k.z};}
 V &operator+=(V v){x+=v.x;y+=v.y;z+=v.z;return *this;}
 float dot(V v)const{return x*v.x+y*v.y+z*v.z;}
 V cross(V v)const{return {y*v.z-z*v.y,z*v.x-x*v.z,x*v.y-y*v.x};}
 float len()const{return std::sqrt(dot(*this));}
 V unit()const{return *this*(1/std::max(1e-20f,len()));}
 float top()const{return std::max({x,y,z});}
};
inline float sat(float a){return a<0?0:a>1?1:a;}
inline float smooth(float t){t=sat(t);return t*t*(3-2*t);}
inline float step(float a,float b,float x){return smooth((x-a)/(b-a));}
inline float mix(float a,float b,float t){return a+(b-a)*t;}
inline V mix(V a,V b,float t){return a+(b-a)*t;}
inline float sq(float x){return x*x;}
inline float luma(V c){return .2126f*c.x+.7152f*c.y+.0722f*c.z;}
inline uint32_t scramble(uint32_t x){x^=x>>16;x*=0x7feb352d;x^=x>>15;x*=0x846ca68b;x^=x>>16;return x;}
inline uint32_t scramble(uint32_t a,uint32_t b){return scramble(a^(scramble(b)+0x9e3779b9u+(a<<6)+(a>>2)));}
inline float unit(uint32_t h){return (h>>8)*(1.f/16777216.f);}
// A stream of random numbers for one sample.
struct Rng{uint32_t s;float operator()(){s=scramble(s+0x9e3779b9u);return unit(s);}};
inline void basis(V n,V &a,V &b){
 float s=n.z>=0?1.f:-1.f,k=-1/(s+n.z),m=n.x*n.y*k;
 a={1+s*n.x*n.x*k,s*m,-s*n.x};b={m,s+n.y*n.y*k,-n.y};
}
inline V cosine(V n,float u,float v){
 float r=std::sqrt(u),p=2*PI*v;V a,b;basis(n,a,b);
 return (a*(r*std::cos(p))+b*(r*std::sin(p))+n*std::sqrt(std::max(0.f,1-u))).unit();
}
// Tiled value noise from -1 to 1. Doubles keep it smooth hundreds of kilometers out.
struct Noise{
 vector<float> t;
 void make(uint32_t seed){t.resize(1<<20);for(uint32_t i=0;i<t.size();i++)t[i]=2*unit(scramble(i,seed))-1;}
 float cell(int x,int y)const{return t[(x&1023)+((y&1023)<<10)];}
 float operator()(double x,double y)const{
   double fx=std::floor(x),fy=std::floor(y);int i=int(int64_t(fx)&1023),j=int(int64_t(fy)&1023);
   float u=x-fx,v=y-fy;u=u*u*u*(u*(u*6-15)+10);v=v*v*v*(v*(v*6-15)+10);
   return mix(mix(cell(i,j),cell(i+1,j),u),mix(cell(i,j+1),cell(i+1,j+1),u),v);
 }
 // Octaves are rotated, so that no grid direction shows.
 float fractal(double x,double y,int n,float gain=.5f)const{
   float a=1,sum=0,all=0;
   for(int i=0;i<n;i++){sum+=a*(*this)(x,y);all+=a;a*=gain;double q=x;x=1.62*x-1.18*y+31.7;y=1.18*q+1.62*y+17.3;}
   return sum/all;
 }
 float at(V p)const{ // Three dimensions, from slices of the same table.
   int k=std::floor(p.z);
   return mix((*this)(p.x+k*37.3,p.y+k*91.7),(*this)(p.x+(k+1)*37.3,p.y+(k+1)*91.7),smooth(p.z-k));
 }
};
