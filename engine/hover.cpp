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
// Hapke's law for a dusty surface: single scattering albedo w, lean g of the grains (below 0 back to the light), the
// brightening close to full light (height and width) and the mean slope of roughness below a pixel. Per body.
struct Hapke{double w,g,rise,wide,slope,rough,mean;};
vector<float> tints; // What the bare metal of each triangle reflects at a right angle.
vector<Hapke> laws; // mean is the brightness of flat ground seen and lit from straight above, w=0 means the simple law.
double hapke(const Hapke &q,V n,V in,V out){
 double i0=n.dot(in),e0=n.dot(out);if(i0<=0||e0<=0)return 0;
 double a=acos(clamp(in.dot(out),-1.,1.)),tb=tan(q.slope),f=1/sqrt(1+PI*tb*tb),si=sqrt(max(0.,1-i0*i0)),se=sqrt(max(0.,1-e0*e0)),mi=i0,me=e0,S=1;
 if(tb>1e-4){
   double ci=i0/max(si,1e-6)/tb,ce=e0/max(se,1e-6)/tb; // Cotangents over the slope of roughness.
   double E1i=exp(-2/PI*ci),E1e=exp(-2/PI*ce),E2i=exp(-ci*ci/PI),E2e=exp(-ce*ce/PI);
   double ni=f*(i0+si*tb*E2i/(2-E1i)),ne=f*(e0+se*tb*E2e/(2-E1e));
   double cp=si*se<1e-9?1:clamp((cos(a)-i0*e0)/(si*se),-1.,1.),psi=acos(cp),s2=(1-cp)/2,F=exp(-2*tan(min(psi,PI-1e-6)/2));
   if(i0>=e0){ // The light stands higher than the camera.
     double d=2-E1e-psi/PI*E1i;mi=f*(i0+si*tb*(cp*E2e+s2*E2i)/d);me=f*(e0+se*tb*(E2e-s2*E2i)/d);
     S=me/ne*i0/ni*f/(1-F+F*f*i0/ni);
   }else{
     double d=2-E1i-psi/PI*E1e;mi=f*(i0+si*tb*(E2i-s2*E2e)/d);me=f*(e0+se*tb*(cp*E2i+s2*E2e)/d);
     S=me/ne*i0/ni*f/(1-F+F*f*e0/ne);
   }
 }
 double root=sqrt(1-q.w);auto H=[&](double x){return (1+2*x)/(1+2*x*root);};
 double p=(1-q.g*q.g)/pow(1+2*q.g*cos(a)+q.g*q.g,1.5),b=q.rise/(1+tan(a/2)/q.wide);
 return max(0.,q.w/4*mi/(mi+me)*((1+b)*p+H(mi)*H(me)-1)*S);
}
V sunward(Dice &dice){ // One point on the disk of the Sun.
 V a=(abs(sun.z)<.8?sun.cross({0,0,1}):sun.cross({1,0,0})).unit(),b=sun.cross(a);double r=sunRadius*sqrt(dice()),t=2*PI*dice();
 return (sun+a*(r*cos(t))+b*(r*sin(t))).unit();
}
struct Ground{V p,n,flat,color;double t;int body;bool hit;double bare=0,bright=1;V metal{0,0,0};};
Ground meet(V o,V d,double foot){
 auto h=scene.trace(o,d,1e12);if(h.index<0)return {{},{},{},{},0,-1,false};
 const auto &f=scene.faces[h.index];V flat=scene.normal(h.index,d),n=flat,p=o+d*h.t;scene.paint(h.index,p,foot*h.t,n,d);
 Ground g{p,n,flat,f.color,h.t,int(f.gloss),true};
 if(laws[g.body].rough>0){ // Share and brightness of bare metal, given at the corners.
   const float *c=scene.skins[f.id].uv;V q=p-f.a;double aa=f.e1.dot(f.e1),ab=f.e1.dot(f.e2),bb=f.e2.dot(f.e2),qa=q.dot(f.e1),qb=q.dot(f.e2),den=aa*bb-ab*ab;
   const float *m=&tints[size_t(f.id)*3];g.metal={m[0],m[1],m[2]};
   if(den>0){double u=clamp((bb*qa-ab*qb)/den,0.,1.),v=clamp((aa*qb-ab*qa)/den,0.,1.-u);g.bare=c[0]+u*(c[2]-c[0])+v*(c[4]-c[0]);g.bright=c[1]+u*(c[3]-c[1])+v*(c[5]-c[1]);}
 }
 return g;
}
V sunlit(const Ground &g,V d,Dice &dice){
 V s=sunward(dice);const Hapke &q=laws[g.body];double f=q.w>0?hapke(q,g.n,s,d*-1)/q.mean:reflect(g.n,s,d*-1);
 if(f<=0||g.flat.dot(s)<=0)return {0,0,0};
 // Start a little above the triangle, so that its rounded copy does not shade itself.
 V o=g.p+g.flat*max(1e-6,g.t*px*.35);
 return scene.trace(o,s,1e12,true).index>=0?V{0,0,0}:g.color*f;
}
// Rough bare metal: tiny mirrors that lean at random (Trowbridge-Reitz). It has no light of its own depth, so it shows
// the Sun, the ground across from it, and otherwise the black sky.
V fresnel(V f,double c){return f+(white-f)*pow(1-clamp(c,0.,1.),5);}
double hides(double c,double a){return 2*c/(c+sqrt(a*a+(1-a*a)*c*c));}
V glow(const Ground &g,V d,Dice &dice,int depth){
 const Hapke &q=laws[g.body];Ground h=g;V v=d*-1,c{0,0,0},o=g.p+g.flat*max(1e-6,g.t*px*.35);
 if(h.n.dot(v)<.01)h.n=(h.n+v*(.01-h.n.dot(v))).unit();
 V x=(abs(h.n.z)<.8?h.n.cross({0,0,1}):h.n.cross({1,0,0})).unit(),y=h.n.cross(x);
 if(g.bare<1){
   c=sunlit(h,d,dice);
   if(depth>0){double r=sqrt(dice()),t=2*PI*dice();V w=x*(r*cos(t))+y*(r*sin(t))+h.n*sqrt(1-r*r);
     if(w.dot(g.flat)>0){Ground e=meet(o,w,.05);if(e.hit){e.t=g.t;c=c+g.color*glow(e,w,dice,depth-1);}}}
   c=c*(1-g.bare);
 }
 if(g.bare>0){
   double a=q.rough,nv=h.n.dot(v);V f=g.metal*g.bright,s=sunward(dice);double ns=h.n.dot(s);
   if(ns>0&&g.flat.dot(s)>0&&scene.trace(o,s,1e12,true).index<0){
     V m=(s+v).unit();double k=h.n.dot(m),e=k*k*(a*a-1)+1;
     c=c+fresnel(f,m.dot(v))*(g.bare*a*a/(e*e)*hides(nv,a)*hides(ns,a)/(4*nv));
   }
   if(depth>0){
     double u=dice(),t=2*PI*dice(),k=sqrt((1-u)/(1+(a*a-1)*u)),r=sqrt(max(0.,1-k*k));V m=x*(r*cos(t))+y*(r*sin(t))+h.n*k;double vm=v.dot(m);V w=m*(2*vm)-v;double nw=h.n.dot(w);
     if(vm>0&&nw>0&&w.dot(g.flat)>0){Ground e=meet(o,w,.05);if(e.hit){e.t=g.t;c=c+fresnel(f,vm)*glow(e,w,dice,depth-1)*(g.bare*min(4.,hides(nv,a)*hides(nw,a)*vm/(nv*k)));}}
   }
 }
 return c;
}
int main(int argc,char **argv){
 if(argc!=3)return 1;string folder=argv[1];
 int W,H,spp,bodies;uint32_t seed;V F,A,U;size_t n;
 cin>>W>>H>>spp>>seed>>px;for(V *v:{&F,&A,&U,&sun})cin>>v->x>>v->y>>v->z;cin>>sunRadius>>bodies>>n;
 laws.resize(bodies);for(auto &q:laws){cin>>q.w>>q.g>>q.rise>>q.wide>>q.slope>>q.rough;V up{0,0,1};q.mean=1;if(q.w>0)q.mean=hapke(q,up,V{1e-4,0,1}.unit(),V{-1e-4,0,1}.unit());}
 {vector<float> raw(n*15);FILE *f=fopen((folder+"/mesh").c_str(),"rb");if(!f||fread(raw.data(),60,n,f)!=n)return 2;fclose(f);
  scene.faces.reserve(n);
  for(size_t i=0;i<n;i++){float *q=&raw[i*15];V a{q[0],q[1],q[2]};scene.faces.push_back({a,V{q[3],q[4],q[5]}-a,V{q[6],q[7],q[8]}-a,{q[9],q[10],q[11]},q[14],int(i)});}
  scene.skins.resize(n);f=fopen((folder+"/skin").c_str(),"rb");if(!f||fread(scene.skins.data(),sizeof(mesh::Skin),n,f)!=n)return 3;fclose(f);
  tints.resize(n*3);f=fopen((folder+"/tint").c_str(),"rb");if(!f||fread(tints.data(),12,n,f)!=n)return 4;fclose(f);}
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
     if(laws[g.body].rough>0){V c=glow(g,d,dice,3);mine[g.body*2]++;mine[g.body*2+1]+=c.y>0;sum=sum+c;continue;}
     V c=sunlit(g,d,dice);mine[g.body*2]++;mine[g.body*2+1]+=c.y>0;
     // Light that other sunlit ground throws into the shadows: from the opposite lobe, crater walls and neighbors.
     V x=(abs(g.n.z)<.8?g.n.cross({0,0,1}):g.n.cross({1,0,0})).unit(),y=g.n.cross(x),o=g.p+g.flat*max(1e-6,g.t*px*.35);
     const int rays=laws[g.body].w>0?max(3,16/spp):max(1,16/spp);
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
