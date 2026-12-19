#define main solar_main
#include "render.cpp"
#undef main
#include <random>
#include <string>
#include <array>
namespace fall {
struct RGB{float x,y,z;
 operator V() const{return {x,y,z};}
 RGB(V a={}):x(a.x),y(a.y),z(a.z){}
};
double bell(double x){return exp(-x*x);}
V colors[4097];
V temp(double T){return colors[clamp(int(4096*log(T/600)/log(500.)+.5),0,4096)];}
// Polar texture around the axis of descent. Three stellar population weights.
V field(V d){
 double x=.92*d.x-.392*d.y,y=.392*d.x+.92*d.y-.157*d.z,z=d.z;
 V p={x,y,z};
 double bulge=exp(4.5*(.59*x-.807*z-1));
 double core=exp(-sqrt(sq((x-.57)*7)+sq(y*12)+sq((z+.82)*6)));
 double a=vol(p*3.3,7),b=vol(p*13+V{13,11,45}+V{a,a*.45,0},7);
 double w=y+.069*a+.032*b;
 V q=p+V{b*.019,.055*a+.013*b,.034*a};
 double n=vol(q*24,7),m=vol(q*71+V{1,2,3}*n*.029,6);
 double f=vol(q*270,4),l=vol(q*860,3);
 double cloud=.8*a+.85*b+.67*n+.46*m+.23*f+.11*l;
 double fine=.5*n+.47*m+.32*f+.2*l;
 double lane=bell((w+.012*n)/.069);
 double ext=(.14*bell(w/.22)+1.85*lane+.035)*exp(2.9*cloud);
 double knot=vol(p*8+V{10,77,2},6);
 double old=(.008*bell(y/.36)+.039*bell(y/.20)+.092*bell(y/.095))*(.2+1.6*bulge)
             +.24*bulge*bell(y/.32)+1.52*core;
 double arm=(.005+.043*bulge+.043*bell(w/.16))*exp(1.9*knot+.9*fine)*bell(w/.164);
 double veil=exp(2.7*knot+1.27*b+1.5*fine)*(.0010+.0035*bell(w/.36));
 double glowing=exp(2.1*n+1.13*m+.74*f+.52*l+2.35*b)*(.001+.015*bulge)*bell(w/.17);
 double pix=exp(.54*l+.36*f);
 double warm=old*(.022+exp(-1.32*ext))*pix*exp(.42*b+.42*fine);
 double blue=(arm+veil)*exp(-2.2*ext)+.00043*exp(1.7*knot+.62*n);
 double red=glowing*exp(-ext*.47)+.76*old*(exp(-.51*ext)-exp(-1.32*ext))+.00016*exp(1.3*a);
 return {warm,blue,red};
}
int L;
vector<RGB> tex;
void sky(int n,bool save){
 L=n;tex.resize((long long)(L+1)*(2*L+1));
 string file="sky"+to_string(n)+".bin";
 if(!save){auto f=fopen(file.c_str(),"rb");if(!f||fread(tex.data(),sizeof(RGB),tex.size(),f)!=tex.size())abort();fclose(f);return;}
 #pragma omp parallel for schedule(dynamic)
 for(int i=0;i<=L;i++){
  double b=PI*i/L;
  for(int j=0;j<=2*L;j++){
   double a=PI*j/L;
   tex[i*(2*L+1)+j]=field({sin(b)*cos(a),sin(b)*sin(a),cos(b)});
  }
 }
 auto f=fopen(file.c_str(),"wb");fwrite(tex.data(),sizeof(RGB),tex.size(),f);fclose(f);
}
V sample(double b,double a){
 b=fmod(b,2*PI);
 if(b>PI)b=2*PI-b,a+=PI;
 if(a<0)a+=2*PI;
 if(a>=2*PI)a-=2*PI;
 double x=clamp(a*(L/PI),0.,2*L-.0001),y=clamp(b*(L/PI),0.,L-.0001);
 int ix=x,iy=y,k=iy*(2*L+1)+ix;
 const RGB *p=&tex[k],*q=p+2*L+1;
 return mix(mix(p[0],p[1],x-ix),mix(q[0],q[1],x-ix),y-iy);
}
// Past directed null orbit. u = 1/r, u'' + u = 3u^2; phi=0 here.
double orbit(double r,double a){
 double u=1/r,v=(cos(a)-sqrt(2/r))/(r*sin(a));
 double phi=0;
 auto accel=[](double x){return x*(3*x-1);};
 for(int i=0;i<4500;i++){
  double h=.012/sqrt(max(1.,u*3));
  double k1=accel(u),k2=accel(u+.5*h*v),k3=accel(u+.5*h*v+.25*h*h*k1);
  double un=u+h*v+h*h*(k1+k2+k3)/6;
  double vn=v+h*(k1+2*k2+2*k3+accel(u+h*v+.5*h*h*k2))/6;
  if(un<=0){
   double t=u/(u-un);
   for(int j=0;j<3;j++){
    double s=1-t;
    t-=(s*s*((1+2*t)*u+t*h*v)+t*t*((3-2*t)*un-s*h*vn))/(h*vn);
   }
   return phi+h*t;
  }
  u=un;v=vn;phi+=h;
 }
 return 50;
}
constexpr int Nray=4096;
double crit,speed,scale,ray[Nray+1],A[Nray+1];
void mapping(double r,double fov){
 speed=sqrt(2/r);scale=W/(rad*fov);
 crit=2*atan((r+(3-r)*sqrt(1+6/r))/(sqrt(27.)*(1+speed)));
 #pragma omp parallel for
 for(int i=0;i<=Nray;i++){
  double a=crit+(PI-crit-1e-6)*exp(-16.*i/Nray);
  A[i]=a;ray[i]=i?orbit(r,a):0;
 }
 for(int i=1;i<=Nray;i++)if(ray[i]<=ray[i-1])ray[i]=ray[i-1]+1e-7;
}
double bend(double a){
 double i=clamp(log((PI-crit)/(a-crit))*(Nray/16.),0.,Nray-.00001);
 return mix(ray[int(i)],ray[int(i)+1],i-int(i));
}
double shift(double a){return 1/(1-speed*cos(a));}
double gain(double g){return pow(g,1.92);}
double cp=1,sp=0;
double angle(double x,double y){
 double dist=hypot(x,y),t=dist/scale;
 if(sp==0)return t;
 return acos(clamp(cp*cos(t)+sp*y*sin(t)/max(1.e-10,dist),-1.,1.));
}
V look(double x,double y){
 double a=angle(x,y);
 if(sp!=0){
   double t=hypot(x,y)/scale;
   y=cp*y-sp*scale*t/tan(t);
 }
 if(a<=crit||a>=PI)return {};
 double b=bend(a),g=shift(a);
 V c=sample(b,atan2(y,x));
 double gs=pow(g,.51);
 return (temp(gs*2860)*c.x+temp(gs*11700)*V{.65,.87,1.25}*c.y+temp(gs*1170)*c.z)*gain(g);
}
vector<RGB> pixels;
#include "stars.hpp"
#include "film.hpp"
void render(double r,double fov){
 mapping(r,fov);
 fprintf(stderr,"r %.4f  shadow %.4f deg   pi lower sample %.5f 2pi lower sample %.5f\n",r,crit/rad,A[lower_bound(ray,ray+Nray,PI)-ray]/rad,A[lower_bound(ray,ray+Nray,2*PI)-ray]/rad);
 pixels.resize(W*H);
 #pragma omp parallel for schedule(dynamic,8)
 for(int j=0;j<H;j++)for(int i=0;i<W;i++){
  V c={};double x=i-W*.5,y=j-H*.5;
  int ns=spp;
  double dist=(angle(x+.5,y+.5)-crit)*scale;
  if(dist<-1)ns=0;
  else if(dist<3)ns=max(26,spp*4);
  else if(dist<17)ns=max(7,spp*2);
  else if(dist<48)ns=max(3,spp);
  for(int k=0;k<ns;k++){
   double u=(k+.5)/ns,v=fmod(.5+k*.61803398875,1.);
   c=c+look(x+u,y+v);
  }
  pixels[j*W+i]=c*(1./max(1,ns));
 }
}
}
#ifndef TEST_GEOMETRY
int main(int argc,char** argv){
 using namespace fall;
 seed=81281;for(int i=0;i<1024*1024;i++)lut[i]=2*rnd(i)-1;
 auto f=fopen("color.dat","rb");if(!f||fread(colors,sizeof(V),4097,f)!=4097)abort();fclose(f);
 sky(atoi(argv[1]),argc==2);if(argc==2)return 0;
 catalog();
 W=atoi(argv[2]);H=atoi(argv[3]);spp=atoi(argv[4]);
 for(int i=6;i<argc;i++){
  double r=atof(argv[i]),pitch=0,hfov=atof(argv[5]),e=.90;
  sscanf(argv[i],"%lf,%lf,%lf,%lf",&r,&pitch,&hfov,&e);
  cp=cos(pitch*rad);sp=sin(pitch*rad);
  render(r,hfov);
  starlight();
  if(getenv("DEVELOP"))develop(e);else fwrite(pixels.data(),sizeof(RGB),pixels.size(),stdout);
 }
}
#endif
