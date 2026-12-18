#include "camera.hpp"
namespace noto {
// Precompute spray extinction and illumination in the world frame. This is
// an optical closure based on distance from the ballistic sheet and toe,
// not a Navier-Stokes or salt-aerosol transport calculation.
struct Cloud{float sigma,light;};
constexpr double step=10;
constexpr int nx=350,ny=510,nz=112;
const V corner{-1050,-3430,-870};
vector<Cloud> fog(nx*ny*nz);
int index(int i,int j,int k){return i+nx*(j+ny*k);}
Cloud sample(V p){
 V f=(p-corner)*(1./step);
 int i=f.x,j=f.y,k=f.z;
 if(f.x<0||f.y<0||f.z<0||i<0||i>=nx-1||j<0||j>=ny-1||k<0||k>=nz-1)return {};
 auto q=&fog[index(i,j,k)];
 double x=f.x-i,y=f.y-j,z=f.z-k;
 auto value=[&](float Cloud::*m){
   auto sl=[&](int a){return mix(mix(q[a].*m,q[a+1].*m,x),mix(q[a+nx].*m,q[a+nx+1].*m,x),y);};
   return float(mix(sl(0),sl(nx*ny),z));
 };
 return {value(&Cloud::sigma),value(&Cloud::light)};
}
void volume(){
 #pragma omp parallel for schedule(dynamic)
 for(int j=0;j<ny;j++){
  double v=-corner.y-j*step;
  double x=impact(v),y=pool(x,v),m=margin(v);
  double lipU=lip(v),jet=headSpeed(v),h=surfaceBase(v);
  double strength=clamp(.42+1.23*fb(v*.004,1.3,4)+.38*fb(v*.012,9.3)+.49*bell((v+1100)/224),.08,1.17);
  for(int k=0;k<nz;k++){
   double z=corner.z+k*step;
   double flight=sqrt(max(0.,2*(h-z)/G));
   double spill=lipU+jet*flight;
   for(int i=0;i<nx;i++){
    double u=corner.x+i*step;
    double height=z-y;
    if(height< -75||z>145||m< -640)continue;
    V p={u,-v,z};
    double warp=vol(p*.0048,4);
    double a=height/(262+173*strength);
    double down=(u-x-103-height*.37+warp*140);
    double noise=vol(p*.013+Z*warp,5);
    double billow=vol(p*.048,3);
    double edge=range(-440,190,m+157*warp);
    double primary=1.01-sq(down/(306+135*a))-a*a+1.42*warp+.78*noise+.61*billow;
    double rho=.014*edge*range(-.03,.81,primary)*(1+.38*noise)*strength;
    // Entrainment beside the broken sheet and fine windborne droplets.
    double dist=u-spill+warp*71;
    double trail=range(140,-250,z)*range(-210,50,m);
    rho+=.0058*trail*bell(dist/(42+flight*8))*sat(.5+noise+.32*billow);
    rho+=.00038*range(-580,74,m)*bell((u-x-315)/853)*bell(height/510)*sat(.55+warp);
    fog[index(i,j,k)].sigma=max(0.,rho);
   }
  }
 }
 #pragma omp parallel for schedule(dynamic)
 for(int k=nz-1;k>=0;k--)for(int j=0;j<ny;j++)for(int i=0;i<nx;i++){
  auto &f=fog[index(i,j,k)];
  if(f.sigma<.000001)continue;
  V p=corner+V{double(i),double(j),double(k)}*step;
  double tau=0;
  for(double s=12;s<920&&tau<5;s+=28){
   V q=(p+sun*s-corner)*(1/step);
   if(q.x>=nx||q.y<0||q.z>=nz)break;
   tau+=fog[index(int(q.x),int(q.y),int(q.z))].sigma*28;
  }
  f.light=exp(-tau*1.7);
 }
}
V integrate(V color,V d,double limit,double jitter){
 if(limit<600||d.z>.012)return color;
 double spacing=17,trans=1;
 V L{};
 for(double t=510+jitter*spacing;t<limit&&trans>.007;t+=spacing){
   V p=camera+d*t;
   if(p.z< -860||p.y<corner.y||p.x<corner.x)break;
   auto f=sample(p);
   if(f.sigma<1e-6)continue;
   double filaments=vol(p*.063,3)+.54*vol(p*.26,3);
   double dt=1-exp(-f.sigma*spacing*max(.028,1+filaments*1.91));
   V source=V{.112,.161,.205}+V{1.18,1.143,1.045}*f.light;
   L=L+source*(trans*dt);
   trans*=1-dt;
 }
 return L+color*trans;
}
}
