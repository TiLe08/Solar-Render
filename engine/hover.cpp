// Bodies without air seen by a camera that floats in space near them. Every body is a triangle mesh, lengths in km.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
constexpr double PI=3.141592653589793;
struct V{
 double x,y,z;
 V operator+(V v)const{return {x+v.x,y+v.y,z+v.z};}
 V operator-(V v)const{return {x-v.x,y-v.y,z-v.z};}
 V operator*(double k)const{return {x*k,y*k,z*k};}
 V operator*(V k)const{return {x*k.x,y*k.y,z*k.z};}
 double dot(V v)const{return x*v.x+y*v.y+z*v.z;}
 V cross(V o)const{return {y*o.z-z*o.y,z*o.x-x*o.z,x*o.y-y*o.x};}
 double len()const{return sqrt(dot(*this));}
 V unit()const{return *this*(1/max(1e-14,len()));}
};
V white{1,1,1};
V mix(V a,V b,double t){return a+(b-a)*t;}
#include "mesh.hpp"
uint32_t stir(uint32_t x){x^=x>>16;x*=0x7feb352d;x^=x>>15;x*=0x846ca68b;x^=x>>16;return x;}
struct Dice{uint32_t s;double operator()(){s=s*747796405u+2891336453u;return stir(s)/4294967296.;}};
mesh::Scene scene;
V sun;double sunRadius,px;
// Dark dusty ground scatters light back evenly over its disk (Lommel-Seeliger), brighter ground more like paper.
double reflect(V n,V in,V out){
 double a=n.dot(in),b=max(.0,n.dot(out));if(a<=0)return 0;
 return .35*a+.65*a/(a+b+.03);
}
V sunward(Dice &dice){ // One point on the disk of the Sun.
 V a=(abs(sun.z)<.8?sun.cross({0,0,1}):sun.cross({1,0,0})).unit(),b=sun.cross(a);double r=sunRadius*sqrt(dice()),t=2*PI*dice();
 return (sun+a*(r*cos(t))+b*(r*sin(t))).unit();
}
struct Ground{V p,n,flat,color;double t;int body;bool hit;};
Ground meet(V o,V d,double foot){
 auto h=scene.trace(o,d,1e12);if(h.index<0)return {{},{},{},{},0,-1,false};
 const auto &f=scene.faces[h.index];V flat=scene.normal(h.index,d),n=flat,p=o+d*h.t;scene.paint(h.index,p,foot*h.t,n,d);
 return {p,n,flat,f.color,h.t,int(f.gloss),true};
}
V sunlit(const Ground &g,V d,Dice &dice){
 V s=sunward(dice);double f=reflect(g.n,s,d*-1);
 if(f<=0||g.flat.dot(s)<=0)return {0,0,0};
 // Start a little above the triangle, so that its rounded copy does not shade itself.
 V o=g.p+g.flat*max(1e-6,g.t*px*.35);
 return scene.trace(o,s,1e12,true).index>=0?V{0,0,0}:g.color*f;
}
int main(int argc,char **argv){
 if(argc!=3)return 1;string folder=argv[1];
 int W,H,spp,bodies;uint32_t seed;V F,A,U;size_t n;
 cin>>W>>H>>spp>>seed>>px;for(V *v:{&F,&A,&U,&sun})cin>>v->x>>v->y>>v->z;cin>>sunRadius>>bodies>>n;
 {vector<float> raw(n*15);FILE *f=fopen((folder+"/mesh").c_str(),"rb");if(!f||fread(raw.data(),60,n,f)!=n)return 2;fclose(f);
  scene.faces.reserve(n);
  for(size_t i=0;i<n;i++){float *q=&raw[i*15];V a{q[0],q[1],q[2]};scene.faces.push_back({a,V{q[3],q[4],q[5]}-a,V{q[6],q[7],q[8]}-a,{q[9],q[10],q[11]},q[14],int(i)});}
  scene.skins.resize(n);f=fopen((folder+"/skin").c_str(),"rb");if(!f||fread(scene.skins.data(),sizeof(mesh::Skin),n,f)!=n)return 3;fclose(f);}
 scene.finish();
 vector<float> out(size_t(W)*H*3);vector<long long> seen(bodies*2);
 #pragma omp parallel
 {
  vector<long long> mine(bodies*2);
  #pragma omp for schedule(dynamic,2)
  for(int j=0;j<H;j++)for(int i=0;i<W;i++){
   V sum{0,0,0};Dice dice{stir(stir(j*W+i)+seed)};
   for(int q=0;q<spp;q++){
     double a=(q+dice())/spp,b=fmod(q*.61803398875+dice()/spp,1.);
     V d=(F+A*((i+a-.5*W)*px)+U*((.5*H-j-b)*px)).unit();Ground g=meet({0,0,0},d,px);if(!g.hit)continue;
     if(g.n.dot(d)>-.01)g.n=(g.n-d*(g.n.dot(d)+.01)).unit();
     V c=sunlit(g,d,dice);mine[g.body*2]++;mine[g.body*2+1]+=c.y>0;
     // Light that other sunlit ground throws into the shadows: from the opposite lobe, crater walls and neighbors.
     V x=(abs(g.n.z)<.8?g.n.cross({0,0,1}):g.n.cross({1,0,0})).unit(),y=g.n.cross(x),o=g.p+g.flat*max(1e-6,g.t*px*.35);
     const int rays=max(1,16/spp);
     for(int k=0;k<rays;k++){
       double r=sqrt((k+dice())/rays),t=2*PI*dice();V w=x*(r*cos(t))+y*(r*sin(t))+g.n*sqrt(1-r*r);if(w.dot(g.flat)<=0)continue;
       Ground e=meet(o,w,.05);if(e.hit){e.t=g.t;c=c+g.color*sunlit(e,w,dice)*(1./rays);}
     }
     sum=sum+c;
   }
   float *o=&out[(size_t(j)*W+i)*3];o[0]=sum.x/spp;o[1]=sum.y/spp;o[2]=sum.z/spp;
  }
  #pragma omp critical
  for(int k=0;k<bodies*2;k++)seen[k]+=mine[k];
 }
 for(int k=0;k<bodies;k++)printf("%lld %lld\n",seen[k*2],seen[k*2+1]);
 FILE *f=fopen(argv[2],"wb");return !f||fwrite(out.data(),4,out.size(),f)!=out.size()||fclose(f);
}
