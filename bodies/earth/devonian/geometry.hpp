// Reuse the Solar Render vector, noise, input, and lens conventions.
#define main solar_catalog_main
#include "../../../engine/render.cpp"
#undef main
#include <random>
#include <cassert>
namespace land {
using namespace std;
V Z{0,0,1},X{1,0,0},Y{0,1,0};
V cross(V a,V b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
V xy(double a){return {cos(a),sin(a),0};}
V side(V v){return cross(v,abs(v.z)>.9?Y:Z).unit();}
struct F{float x,y,z;
 F(V a):x(a.x),y(a.y),z(a.z){}
 operator V() const{return {x,y,z};}
};
mt19937 gen(72933);
double U(){return gen()*(1./4294967296.);}
double u(double a,double b){return mix(a,b,U());}
double sg(){return 2*U()-1;}
V dir(){return xy(U()*2*PI);}
double bell(double v){return exp(-v*v);}
double range(double a,double b,double v){return smooth((v-a)/(b-a));}
struct alignas(16) Ray{float x,y,z,near,dx,dy,dz,time,far;unsigned mask,id,flags;};
struct Hit{Ray ray;float nx,ny,nz,u,v;unsigned prim,geom,extra[13];};
// Minimal C ABI for the Embree 4 single-ray API, triangles only.
extern "C" {
void rtcReleaseScene(void*);void rtcReleaseDevice(void*); void* rtcNewDevice(const char*); void* rtcNewScene(void*); void* rtcNewGeometry(void*,int);
void rtcSetSharedGeometryBuffer(void*,int,unsigned,int,const void*,size_t,size_t,size_t);
void rtcCommitGeometry(void*);unsigned rtcAttachGeometry(void*,void*);
void rtcReleaseGeometry(void*);void rtcCommitScene(void*);int rtcGetDeviceError(void*);
void rtcIntersect1(void*,Hit*,void*);void rtcOccluded1(void*,Ray*,void*);
}
void* sc;
Ray ray(V p,V d,double limit=100000,double start=.00012){
 return {(float)p.x,(float)p.y,(float)p.z,(float)start,(float)d.x,(float)d.y,(float)d.z,0,(float)limit,~0u,0,0};
}
bool blocked(V p,V d,double lim=400,double start=.00018){
 Ray r=ray(p,d,lim,start);rtcOccluded1(sc,&r,nullptr);return r.far<0;
}
enum Kind{BED,STONE,AXIS,STEM,LEAF,DRY,HILL,BUG,WOOD};
struct Vertex{F p,n,c;int kind;};
struct Tri{unsigned a,b,c;};
vector<Vertex> vv;
vector<Tri> tt;
void build(){
 auto dev=rtcNewDevice(nullptr);sc=rtcNewScene(dev);
 auto obj=rtcNewGeometry(dev,0);
 rtcSetSharedGeometryBuffer(obj,1,0,0x9003,vv.data(),0,sizeof(Vertex),vv.size());
 rtcSetSharedGeometryBuffer(obj,0,0,0x5003,tt.data(),0,sizeof(Tri),tt.size());
 rtcCommitGeometry(obj);rtcAttachGeometry(sc,obj);rtcReleaseGeometry(obj);
 rtcCommitScene(sc);assert(rtcGetDeviceError(dev)==0);rtcReleaseDevice(dev);
 fprintf(stderr,"%zu vertices, %zu triangles\n",vv.size(),tt.size());
}
unsigned add(V p,V n,V c,int kind){vv.push_back({p,n,c,kind});return vv.size()-1;}
void quad(unsigned a,unsigned b,unsigned c,unsigned d){tt.push_back({a,b,c});tt.push_back({a,c,d});}
void stitch(unsigned k,unsigned m){
 unsigned b=vv.size()-k,a=b-k;
 for(unsigned i=0;i<k;i++){unsigned j=(i+1)%k;quad(a+i,a+j,b+j,b+i);}
}
void smoothNormals(unsigned start,unsigned first){
 for(unsigned i=first;i<tt.size();i++){
  Tri t=tt[i];V a=vv[t.a].p,b=vv[t.b].p,c=vv[t.c].p;
  V n=cross(b-a,c-a);
  for(unsigned j:{t.a,t.b,t.c})vv[j].n=V(vv[j].n)+n;
 }
 for(unsigned i=start;i<vv.size();i++) vv[i].n=V(vv[i].n).unit();
}
void tube(V a,V b,double r,double s,V c,int kind,int k=4){
 V d=(b-a).unit(),x=side(d),y=cross(d,x);
 for(int j=0;j<2;j++)for(int i=0;i<k;i++){
  double q=2*PI*i/k;V n=x*cos(q)+y*sin(q);
  add((j?b:a)+n*(j?s:r),n,c,kind);
 }
 stitch(k,0);
}
// Fine organs have two crossed strips with interpolated normals.
void twig(V a,V b,double r,double s,V c,int mat=LEAF){
 V d=(b-a).unit(),x=side(d),y=cross(x,d);
 for(V e:{x,y}){
  unsigned i=add(a-e*r,e*(-1),c,mat);add(a+e*r,e,c,mat);
  add(b+e*s,e,c,mat);add(b-e*s,e*(-1),c,mat);quad(i,i+1,i+2,i+3);
 }
}
double drain(double y){
 return -1.5*bell((y-1.6)/3.7)+1.02+.155*y+1.18*sin(.40*y-2.85)+1.85*sin(y*.133-2.4)+.065*y*sin(.074*y);
}
double bed(double x,double y){
 double bank=abs(x-drain(y)+.54*fb(x*1.1,y*.61,4)+.82*fb(x*.4,y*.19,4));
 double w=.93+.27*sin(y*1.2)+.052*max(0.,y-7);
 double shore=bank-w;
 double outer=range(.1,2.4,shore);
 double z=.19*tanh(shore*2)+outer*(.22+.29*fb(x*.36,y*.31)+.17*fb(x*.93,y*.8));
 z+=.11*fb(.84*x,.51*y,6)+.041*fb(3*x,4*y,5)+.011*fb(16*x,26*y,4)+.004*fb(73*x,66*y,3);
 z+=.25*range(8,30,y)*fb(.075*x,.078*y,5)+range(33,130,y)*(.65+1.8*fb(x*.041,y*.05));
 return z;
}
double ridges(double x,double y){
 double z=0,a=.63;
 for(int k=0;k<11;k++){
  double v=1-abs(noise(x,y));z+=v*v*a;
  double t=x;x=x*1.67-y*1.21+8;y=t*1.21+y*1.67-23;a*=.53;
 }
 return z;
}
double mountains(double x,double y){
 double q=x/y;
 double bend=780*fb(.00048*x,.00053*y);
 double ridge=bell((y-12400-1900*sin(.00073*x)-bend)/2800);
 double back=bell((y-20700+2800*sin(.00054*x)-bend)/4700);
 double near=bell((y-4300-900*sin(.0015*x)-bend*.37)/1400);
 double v=.87-.564*bell((q-.16)/.143);
 double a=(.6+.55*ridges(x*.00055,y*.00051)+.38*fb(x*.00036,y*.00048,7));
 return v*(ridge*(1410+480*sin(.0011*x))*a+back*1940*a+near*253*a)
    +min(1.,y/4600)*94*(ridges(.0016*x,.0014*y)+fb(x*.00084,y*.0012)) - (x*x+y*y)/12742000;
}
template<class T> void gridmesh(int w,int h,T pos,int kind){
 unsigned v=vv.size(),t=tt.size();
 for(int j=0;j<=h;j++)for(int i=0;i<=w;i++){
  unsigned k=add(pos(i,j),{},white,kind);
  if(i&&j)quad(k-w-2,k-w-1,k,k-1);
 }
 smoothNormals(v,t);
}
void ground(){
 gridmesh(1410,1500,[](int i,int j){
   double y=3.1*exp(j*.00275)-.95,x=(i/705.-1)*(.68*y+1.7);
   return V{x,y,bed(x,y)};
 },BED);
 gridmesh(1940,950,[](int i,int j){
   double y=154+33500*sq(j/950.),x=(i/970.-1)*.65*y;
   return V{x,y,mountains(x,y)*range(154,950,y)-.9*range(410,154,y)};
 },HILL);
}
V stoneColor(){
 static V c[]={{.125,.103,.079},{.075,.069,.061},{.19,.119,.079},{.246,.221,.19},{.068,.068,.07},{.37,.32,.25},{.124,.081,.063},{.25,.182,.123},{.086,.096,.088}};
 return c[int(U()*9)]*u(.58,1.3);
}
void pebble(V o,V x,double r,double b,double h,V col,int k,int kind=STONE){
 V y=cross(Z,x);double tilt=sg()*.48,skew=sg()*.49,a=u(.46,.95),w=U()*1024;
 unsigned start=vv.size(),first=tt.size();
 int rings=max(3,int(k*.58));
 for(int j=0;j<=rings;j++)for(int i=0;i<k;i++){
   double lat=PI*(j/double(rings)-.5),q=2*PI*i/k;
   V n={cos(lat)*cos(q),cos(lat)*sin(q),sin(lat)};
   double f=1+.235*vol(n*1.6+X*w,3)+.052*vol(n*6.2+X*w,4);
   auto shape=[=](double d){return copysign(pow(abs(d),a),d)*f;};
   double xx=shape(n.x),yy=shape(n.y),zz=shape(n.z);
   add(o+x*((xx+skew*zz)*r)+y*(yy*b)+Z*((zz+tilt*xx)*h),{},col,kind);
   if(i==k-1&&j)stitch(k,0);
 }
 smoothNormals(start,first);
}
void gravel(){
 for(int i=0;i<104000;i++){
   double y=3.1+pow(U(),1.7)*20,x=sg()*(.56*y+.1),h=bed(x,y);
   double r=min(.253,.0042*pow(max(.0001,U()),-.72))*(.8+.035*y);
   if(h<-.08&&r<.06)continue;
   double patch=fb(x*1.64,y*.9,4)+.46*fb(x*5,y*4,4)+.23*fb(x*20,y*15,3);
   if(patch<-.15||U()>(h>.28?.33:.79))continue;
   int k=clamp(int(5+630*r/y),6,64);
   pebble({x,y,h+r*u(-.31,.042)},xy(.4*sg()+.36+1.5*fb(x*.32,y*.21)),r,r*u(.45,1.),r*u(.23,.82),stoneColor(),k);
 }
}
}
