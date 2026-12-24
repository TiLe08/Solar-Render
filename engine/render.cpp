// Surface / CPU renderer. East, north, up. Ground in m, celestial distances in km.
#include <algorithm>
#include <array>
#include <functional>
#include <cmath>
#include <cstdio>
#include <vector>
#include <map>
#include <cstdint>
#include <cstdlib>
#include <string>
using namespace std;
constexpr double PI=3.141592653589793, rad=PI/180.;
double sat(double a){return clamp(a,0.,1.);}
double smooth(double t){t=sat(t);return t*t*(3-2*t);}
double mix(double a,double b,double t){return a+(b-a)*t;}
double sq(double x){return x*x;}
struct V{
 double x,y,z;
 V operator+(V v)const{return {x+v.x,y+v.y,z+v.z};}
 V operator-(V v)const{return {x-v.x,y-v.y,z-v.z};}
 V operator*(double k)const{return {x*k,y*k,z*k};}
 V operator*(V k)const{return {x*k.x,y*k.y,z*k.z};}
 double dot(V v)const{return x*v.x+y*v.y+z*v.z;}
 double len()const{return sqrt(dot(*this));}
 V unit()const{return *this*(1/max(1e-14,len()));}
};
V white{1,1,1};
V mix(V a,V b,double t){return a+(b-a)*t;}
V direction(double a,double e){return {sin(a*rad)*cos(e*rad),cos(a*rad)*cos(e*rad),sin(e*rad)};}
uint32_t seed;
uint32_t hash32(uint32_t x){
 x^=x>>16; x*=0x7feb352d; x^=x>>15; x*=0x846ca68b; x^=x>>16;return x;
}
double rnd(uint32_t x){return hash32(x+seed)*(1./4294967296.);}
float lut[1024*1024];
double lattice(int x,int y){return lut[(x&1023)+((y&1023)<<10)];}
double noise(double x,double y){
 int i=floor(x),j=floor(y); double u=smooth(x-i),v=smooth(y-j);
 return mix(mix(lattice(i,j),lattice(i+1,j),u),mix(lattice(i,j+1),lattice(i+1,j+1),u),v);
}
double fb(double x,double y,int oct=5){
 double a=.55,sum=0;
 for(int i=0;i<oct;i++){
   sum+=a*noise(x,y);double t=x;x=1.69*x-1.29*y+41;y=1.29*t+1.69*y+23;a*=.53;
 }return sum;
}
double vol(V p,int oct=4){
 double a=.58,sum=0;
 for(int i=0;i<oct;i++){
  int k=floor(p.z);
  sum+=a*mix(noise(p.x+k*73,p.y+k*37),noise(p.x+(k+1)*73,p.y+(k+1)*37),smooth(p.z-k));
  p={p.y*2.08+5,p.z*2.08+11,p.x*2.08+1};a*=.54;
 }return sum;
}
int W,H,spp,N,material;bool relief;double R,spacing,eye,rough,haze,expos,px,offx,offy,solarRad;
V sun,base,hue;
#include "fragments.hpp"
#include "mesh.hpp"
#include "weather/layer.hpp"
#include "lights.hpp"
fragments::Field clasts;
mesh::Scene models;
// Light that reaches the ground: color relative to unobstructed sunlight, zero in a total eclipse.
V beam{1,1,1};
double boulders=0;         // Blocks of 3 to 30 m, 1 as on Bennu.
double craters=0;          // Abundance of modeled impact craters below the elevation grid.
bool overcast=false;       // Dense atmosphere: no visible Sun or sky objects, light from the whole dome.
bool ambient=false;        // The same dome light under a clear black sky: starlight only.
V veil{};double sight=1e30; // Dome color and the distance over which contrast drops to 1/e.
struct SkyBody{int kind;V dir,light,pole,color;double d,a,b,r1,r2,strength;
 double band=1;bool solid=false;V prime{},ninety{};int w=0,h=0;vector<float> map{};
 V paint(V p)const{ // Equirectangular disk map. p is a unit body-centered position.
   double u=atan2(p.dot(ninety),p.dot(prime))/(2*PI)+.5,v=.5-asin(clamp(p.dot(pole),-1.,1.))/PI;
   double x=u*w-.5,y=clamp(v*h-.5,0.,h-1.);int i=floor(x),j=floor(y);double f=x-i,g=y-j;
   auto at=[&](int i,int j){const float *q=&map[(size_t(min(j,h-1))*w+((i%w)+w)%w)*3];return V{q[0],q[1],q[2]};};
   return mix(mix(at(i,j),at(i+1,j),f),mix(at(i,j+1),at(i+1,j+1),f),g);
 }
};
struct Feature{int kind;double x,y,r,h,angle,extent,density;};
vector<SkyBody> planets;
vector<Feature> features;
struct Cell{float z,r,g,b;};
vector<Cell> grid;
struct Level{int n;double step,edge;vector<Cell> cells;};
vector<Level> levels;      // Optional nested terrain, finest first. The base grid is one of them.
double reach=0;            // Half width of everything mapped, m.
template<bool color=false> V sampleOne(const vector<Cell> &grid,int N,double spacing,double x,double y){
 double i=clamp(x/spacing+N/2,0.,N-1.001),j=clamp(y/spacing+N/2,0.,N-1.001);
 const Cell *p=&grid[int(j)*N+int(i)];
 double f=i-int(i),g=j-int(j);
 auto ch=[&](float Cell::*m){return mix(mix(p[0].*m,p[1].*m,f),mix(p[N].*m,p[N+1].*m,f),g);};
 if constexpr(color)return {ch(&Cell::r),ch(&Cell::g),ch(&Cell::b)};
 return {ch(&Cell::z),0,0};
}
template<bool color=false> V sampleGrid(double x,double y){
 if(levels.empty())return sampleOne<color>(grid,N,spacing,x,y);
 double r=max(abs(x),abs(y));
 for(size_t k=0;k<levels.size();k++){
   const Level &l=levels[k];
   if(k+1<levels.size() && r>=l.edge)continue;
   V v=sampleOne<color>(l.cells,l.n,l.step,x,y);
   // Fade into the coarser level over the outer tenth, so that no step shows at the seam.
   if(k+1<levels.size() && r>.9*l.edge)
     v=mix(v,sampleOne<color>(levels[k+1].cells,levels[k+1].n,levels[k+1].step,x,y),smooth((r/l.edge-.9)*10));
   return v;
 }
 return {};
}
double macro(double x,double y){
 double z=sampleGrid(x,y).x-(sq(x)+sq(y))/(2*R);
 for(auto &f:features)if(f.kind>0){
   double u=(x-f.x)/f.r,v=(y-f.y)/f.r;
   double d=sqrt(sq(u)+sq(v));
   if(f.kind==1 && d<2) z+=f.h*(.26*exp(-sq((d-1)/.145))-sq(sat(1-d*d)));
   if(f.kind==2 && d<3) z+=f.h*exp(-d*d);
   if(f.kind==3) z+=f.h*exp(-sq(u*cos(f.angle)-v*sin(f.angle))-sq((u*sin(f.angle)+v*cos(f.angle))*f.r/f.extent));
 }return z;
}
double rubble(double x,double y){
 int i=floor(x),j=floor(y);
 double t=lattice(i+371,j+141);
 double a=(x-i-.50-.18*lattice(i,j)),b=(y-j-.50-.18*lattice(j+22,i));
 if(t<.56)return 0;
 double h=lattice(j+18,i+82),q=lattice(i+52,j+72);
 a+=.43*q*b;b+=.55*h*a;
 double edge=max(abs(a)*(1+.29*h),abs(b)*(1+.34*q))+.24*(abs(a)+abs(b));
 return max(0.,min((t-.58)*.44-edge,.054+.036*h+a*.39*q-b*.21*h)*(.98+.41*q));
}
// Bowl-shaped impacts, one candidate per cell and size class. Diameters step by 2.6 from
// 1.4 m to 164 m. Counts fall as the inverse square of diameter, as on a surface saturated
// with small craters. Depth is up to a fifth of the diameter, less for degraded bowls.
double impacts(double x,double y,double footprint){
 double z=0,size=164;
 for(int k=0;k<6;k++,size/=2.6){
   if(footprint>size*.3)break;
   double c=cos(1.1*k+.4),q=sin(1.1*k+.4),cell=size*2.3;
   double u=(x*c+y*q)/cell+17.3*k,v=(y*c-x*q)/cell+9.1*k;
   int i=floor(u),j=floor(v);
   double chance=lattice(i+31*k+7,j+13)*.5+.5;
   if(chance>.62*craters)continue;
   double age=lattice(i+5,j+77*k+3)*.5+.5,scale=.45+.55*(lattice(i+211,j+5*k)*.5+.5);
   double radius=size*.5*scale,room=max(0.,.5-1.45*radius/cell);
   double a=(u-i-.5-room*lattice(i+3,j+91*k))*cell,b=(v-j-.5-room*lattice(i+61*k,j+17))*cell;
   double d=sqrt(a*a+b*b)/radius;
   if(d>1.45)continue;
   double depth=2*radius*mix(.19,.045,age),rim=.2*depth;
   double bowl=d<1?(depth+rim)*(d*d-1)+rim:rim*sq(sat((1.45-d)/.45));
   z+=bowl*sat(2-footprint/(size*.15));
 }
 return z;
}
double height(double x,double y,double footprint){
 double z=macro(x,y);
 if(craters>0)z+=impacts(x+offx,y+offy,footprint);
 if(rough==0)return z;
 x+=offx+27.1;y+=offy+3.7;
 double u=.83*x+.56*y,v=.83*y-.56*x;
 double a=noise(u*.0023,v*.0045);
 double h=4.8*a+1.16*noise(x*.015,y*.02)+.26*noise(u*.067,v*.118);
 if(material==1){
   double reg=fb(x*.039,y*.039,3);
   h+=1.2*reg+.54*abs(noise(x*.034+.39*reg,y*.021));
 }
 if(footprint<4){
  h+=.068*noise(u*.19,v*.67)+.024*noise(x*1.7,y*2.4);
  if(footprint<.6){
    double q=noise(u*1.84,v*3.4);
    double warp=.60*noise(u*.52,v*.85)+.17*noise(u*1.3,v*2.35);
    double reef=abs(noise((u+warp)*.68,v*1.85+warp));
    h+=(material==0?.099:.049)*reef+.018*noise(u*2.8,v*6.4+3*reef)+.008*noise(u*7.9,v*16+q);
    x+=.029*q;y+=.044*warp;
    h+=.018*abs(q)+.012*noise(u*3.8,v*9+q*.87)+.006*noise(x*18,y*15);
    h+=.89*rubble(x*.83,y*.83)+.39*rubble(u*2.2,v*2.2)+.18*rubble(x*6,y*6);
    if(footprint<.09)h+=.006*noise(u*17,v*37)+.061*rubble(u*21,v*21)+.003*noise(x*59,y*69)+.0015*noise(x*120,y*140);
  }
 }
 return z+h*rough;
}
double trace(V d){
 if(d.z>.95 && !relief && features.empty())return -1;
 if(material==0 && d.z>.42 && rough<=1 && !relief && (features.empty()||(features.size()==1&&features[0].kind==0)))return -1;
 double t=.0001,t0=0,limit=reach,dz=0,gentle=relief&&!levels.empty()?.30:0;
 int cap=levels.empty()?900:1800;
 for(int i=0;i<cap && t<limit;i++){
   dz=eye+d.z*t-height(d.x*t,d.y*t,t*px*.33);
   if(dz<0){
    for(int k=0;k<8;k++){
     double m=.5*(t+t0);
     if(eye+d.z*m<height(d.x*m,d.y*m,m*px*.33))t=m;else t0=m;
    }return t;
   }
   t0=t;
   double slope=max(gentle,(t<40?.39:.12)*rough)+max(.0,-d.z)+.05;
   double step=max(max(.004,t*px*(i<500?1.34:4)),min(max(2.,t*.24),dz*.76/slope));
   if(relief && rough==0)step=min(step,spacing*.4);
   t+=step;
   if(d.z>0 && dz>40 && features.size()<=1 && (features.empty()||features[0].kind==0) && material==0 && !relief)return -1;
 }
 // A grazing ray can run out of steps just above the ground. That is ground, not sky.
 return t<limit && d.z<0 && dz<40*t*px ? t : -1;
}
// The computed sky of a world with air, where a scene has weather. See engine/skies.py.
weather::Layer aether;
V aetherUp{}; // Its light on level ground.
// Light of that sky on level ground as a multiple of the direct light.
V skyShare(){return {aetherUp.x/max(1e-9,beam.x),aetherUp.y/max(1e-9,beam.y),aetherUp.z/max(1e-9,beam.z)};}
V surface(V d,double t,V sun){
 double x=d.x*t,y=d.y*t,z=eye+t*d.z,fp=max(.001,px*t*.42);
 double e=max(relief && rough==0 ? spacing*.83 : .001,fp*.77);
 auto h=[&](double a,double b){return height(a,b,t*px*.33);};
 z=h(x,y); // The ray stops within a few mm of the ground, enough to shadow a slope in grazing light.
 V n=V{h(x-e,y)-h(x+e,y),h(x,y-e)-h(x,y+e),2*e}.unit();
 double u=x+offx+27.1,v=y+offy+3.7;
 double dust=fb(u*.91,v*.91,4), grit=fb(u*37,v*43,3);
 double rock=rubble(u*.83,v*.83)+rubble((.83*u+.56*v)*2.2,(.83*v-.56*u)*2.2);
 double fine=sat(.15/fp);
 n=(n+V{grit,noise(u*49,v*21),0}*(.31*fine*rough)).unit();
 double light=overcast?.45+.55*max(0.,n.z):sun.z>0?max(.0,n.dot(sun)):0,occ=0;
 for(double k:{.035,.22,1.3,8.}){
   if(k<fp)continue;
   occ+=sat((h(x+k,y)+h(x-k,y)+h(x,y+k)+h(x,y-k)-4*z)/k)*.155;
 }
 if(light>0 && !overcast){
   double maxr=reach;
   if(models.blocks({x,y,z+.01},sun))light=0;
   if(t<clasts.range && clasts.blocks({x,y,z+.00015},sun))light=0;
   for(double s=e*2;light>0 && s<maxr;s*=1.47){
     if(s>42 && sun.z>.65 && material==0 && !relief && features.size()==1 && features[0].kind==0)break;
     double xx=x+sun.x*s,yy=y+sun.y*s;
     if(abs(xx)>maxr||abs(yy)>maxr)break;
     double shadow=(height(xx,yy,max(t*.33*px,s*.00035))-z-.42*e)/s;
     if(shadow>sun.z){light=0;break;}
   }
 }
 V map=sampleGrid<true>(x,y);
 double value=map.dot({.26,.62,.12});
 V tint=mix(white,map*(1/max(.03,value)),.46)*(.64+.36*value);
 double silt=fb((.83*u+.56*v)*14,(.83*v-.56*u)*32,4);
 double patch=fb(u*.039,v*.06,4);
 double frost=fb((.83*u+.56*v)*1.5,(.83*v-.56*u)*4.3+.64*dust,5);
 double spots=smooth((dust+patch*.47+.33*grit-.23)*3.);
 double albedo=clamp(1.+(material==1?.69:1.)*rough*(.28*dust+.44*grit*fine+.28*patch+.39*frost+.39*silt*fine-.36*spots-.47*sat(rock*13)*fine),.23,1.26);
 // Dust coats low-slope surfaces more readily than exposed chips.
 double coating=smooth(.38+.65*dust+.46*patch+.22*silt-.89*(1-n.z));
 double contrast=(material==1?.36:.18)*sat(rough);
 V col=base*tint*albedo*mix(white,V{1.16,1.08,.96},coating*contrast)
       *mix(1.-contrast*.48,1.+contrast*.3,coating);
 double fill=overcast?0:(material==0?.122:.036)*(.65+.35*n.z)*smooth(sun.z*8);
 if(overcast)occ=min(.75,occ*1.7);
 double response=material==1?(.53*light+.47*light/(max(.0,-n.dot(d))+light+.001)):light;
 double sparkle=pow(sat(n.dot((sun-d).unit())),50)*.065;
  if(aether.on){
   weather::Color a=aether.around(n.x,n.y,max(n.z,.05));V up=mix(aetherUp,V{a.r,a.g,a.b},.25*(1-n.z)); // Sky light, a little of it from the side the ground leans to.
   return (beam*col*(response*aether.sunny(x,y))+col*up+beam*white*(sparkle*min(light*4,1.)*.5))*(1-occ);
 }
 return beam*(col*(response+fill)+white*(overcast?0:sparkle*min(light*4,1.)))*(1-occ);
}
// Intersect an oblate spheroid with a ray. Pole and Sun are in the same frame.
struct DiskCount { unsigned long long all=0, clear=0, lit=0; };
// Count the actual subpixel rays, including those blocked by solid foreground.
// Objects are serialized far to near. Only the last opaque hit is visible.
// Light of unresolved stars, in galactic coordinates.
struct Glow {
 int w=0,h=0;vector<float> map;V x,y,z;
 V at(V d)const{
   if(!w)return {};
   double u=(atan2(d.dot(y),d.dot(x))/(2*PI)+1)*w-.5,v=clamp((asin(clamp(d.dot(z),-1.,1.))/PI+.5)*h-.5,0.,h-1.001);
   int i=int(u),j=int(v);u-=i;v-=j;
   auto g=[&](int a,int b){const float *q=&map[(size_t(b)*w+a%w)*3];return V{q[0],q[1],q[2]};};
   return mix(mix(g(i,j),g(i+1,j),u),mix(g(i,j+1),g(i+1,j+1),u),v);
 }
} glow;
// Share of light from outside that a thin dusty atmosphere lets through.
double clear(V d){if(aether.on)return 1;return haze>0?exp(-.25*haze/(max(0.,d.z)+.03)):1;}
#include "globe.hpp"
struct Star {V dir,light;};
vector<Star> stars;
V veiled(V d,double t,V col){weather::Color L,T;aether.haze(d.x,d.y,d.z,t,L,T);return col*V{T.r,T.g,T.b}+V{L.r,L.g,L.b};}
V bodies(V d,DiskCount *counts,bool foreground,V behind={}){
 int owner=-1;
 bool illuminated=false;
 if(overcast&&!ambient)return veil*(.86+.14*exp(-3*max(0.,d.z)));
 double ca=sun.dot(d);
 V col=hue*(smooth(sun.z*8)*haze*(.003+.040*exp(-abs(d.z)*15)+.014*pow(max(0.,ca),12)));
 if(haze>.6){
   double optical=1-exp(-haze*.7);
   col=col+hue*(smooth(8*sun.z)*optical*(.135+.11*exp(-abs(d.z)*4)+.29*pow(max(0.,ca),12)));
 }
 if(aether.on)col={};
 col=col+behind;
 if(ca>cos(max(solarRad,px*.62)))col=(aether.on?white:beam*(1/max({beam.x,beam.y,beam.z})))*(80*min(1.,sq(solarRad/(px*.62))));
 for(size_t index=0;index<planets.size();index++){
   const auto &p=planets[index];
   if(p.solid)continue; // Drawn from its plate model instead.
   double cone=d.dot(p.dir);
   if(p.kind==399 && beam.x<1e-3 && beam.x>3*beam.z && cone>0){
     // Total eclipse: Earth's air bends red sunlight around the limb. The real band is about
     // 30 km deep. It is widened to one pixel with the same total light.
     double r0=p.a/p.d,w=max(30/p.d,px),a=acos(min(1.,cone))-r0;
     if(a>0 && a<w){
       V side=sun-p.dir;
       col=col+beam*(exp(1.5*(d-p.dir).unit().dot(side*(1/max(side.len(),1e-12))))/1.65/(2*r0*w));
     }
   }
   if(cone<0 || (1-cone*cone)*p.d*p.d>sq(max(p.r2,p.a)*1.012))continue;
   V o=p.dir*(-p.d); double f=sq(p.a/p.b)-1;
   double A=1+f*sq(d.dot(p.pole)),B=o.dot(d)+f*o.dot(p.pole)*d.dot(p.pole);
   double C=o.dot(o)+f*sq(o.dot(p.pole))-sq(p.a),disc=B*B-A*C;
   double t=1e30;
   if(p.kind==399 && p.w){
     // Work on a ball: stretch the polar axis until the ellipsoid is round.
     bool hit=disc>=0;
     if(hit){counts[index].all++;t=(-B-sqrt(disc))/A;}
     if(foreground)continue;
     double k=globe::RADIUS/p.a;auto round=[&](V v){return (v+p.pole*((p.a/p.b-1)*v.dot(p.pole)))*k;};
     V to=round(d);double speed=to.len();V land=hit?p.paint((o+d*t).unit()):V{};
     // In a total eclipse the bent sunlight above stands for the air.
     if(hit||!(beam.x<1e-3&&beam.x>3*beam.z))
       col=globe::shade(round(o),to*(1/speed),p.light,p.pole,p.prime,p.ninety,hit,t*speed,land,col);
     if(hit){owner=int(index);illuminated=(o+d*t).dot(p.light)>0;}
     continue;
   }
   if(disc>=0){
    counts[index].all++;
    if(foreground)continue;
    owner=int(index);
    t=(-B-sqrt(disc))/A;
    V pos=o+d*t;
    V n=(pos+p.pole*(f*pos.dot(p.pole))).unit();
    double mu=sat(-n.dot(d)),mu0=n.dot(p.light),lat=asin(clamp(pos.unit().dot(p.pole),-1.,1.));
    illuminated=mu0>0;
    double band=.038*sin(lat*25)+.025*sin(lat*52)+.033*fb(lat*96,pos.x/p.a*2);
    double ll=max(.0,mu0);
    V c=p.w?p.paint(pos.unit()):p.color*(1+band*p.band);
    if(p.kind==399){
      double q=vol(pos*(4/p.a),6);
      c=mix(c,V{.29,.265,.14},smooth(q*5));
      c=mix(c,white*.8,smooth((vol(pos*(11/p.a),6)+.13)*2.4));
    }
    double shade=(.58*ll+.42*ll/(ll+mu+.001))*(.74+.26*mu);
    // Rings block sunlight on the way to the globe.
    double ringlight=1;
    if(p.r2>0 && p.strength>.01 && mu0>0){
      double down=p.light.dot(p.pole);
      if(abs(down)>1e-6){
        double s=-pos.dot(p.pole)/down;
        double r=(pos+p.light*s).len();
        if(s>0 && r>p.r1 && r<p.r2){
          double a=p.strength;
          if(p.kind==699)a=r<92000?.18:r<117500?.93:r<122100?.10:.42;
          ringlight=1-a;
        }
      }
    }
    if(p.w&&p.band==0)shade=.5*(ll+2*ll/(ll+mu+.001)*.5); // Rocky regolith: little limb darkening.
    col=c*shade*ringlight;
    if(p.band>0||p.kind==499)col=col+V{.51,.77,.94}*((p.kind==499?.03:.08)*pow(1-mu,3)*smooth((mu0+.045)*8));
   }
   if(!foreground && p.r2>0 && abs(d.dot(p.pole))>1.e-9){
     double tr=-o.dot(p.pole)/d.dot(p.pole);
     // Rings seen from their own plane are thinner than a pixel. Blend them by coverage,
     // because a hit or miss test would break them into dots.
     double wide=px*p.d,tilt=abs(p.dir.dot(p.pole));
     if(tilt*p.r2<wide){
       V q=o+d*(-o.dot(d));
       double h=q.dot(p.pole),rho=sqrt(max(0.,q.dot(q)-h*h));
       if(rho<p.r2 && abs(h)<wide*.5 && (rho>p.a || t>1e29)){
         double cover=2*tilt*sqrt(sq(p.r2)-sq(max(rho,rho<p.r1?p.r1:0.)))/wide;
         col=mix(col,V{.73,.69,.62}*(.08+.38*abs(p.pole.dot(p.light))),min(1.,cover)*p.strength);
       }
     }else if(tr>0 && tr<t){
      V v=o+d*tr; double r=v.len();
      if(r>=p.r1 && r<=p.r2 && (v.dot(p.light)>0 || v.dot(v)-sq(v.dot(p.light))>sq(p.a))){
        double a=p.strength;
        if(p.kind==899)a*=((abs(r-53200)<60||abs(r-62930)<45)?.95:.07);
        if(p.kind==699)a=r<92000?.16:r<117500?.92:r<122100?.07:.55;
        if(p.kind==699 && abs(r-133590)<170)a=0;
        // Both faces: reflected light where Sun and viewer share a side, else light leaking through.
        double view=p.pole.dot(d*-1),lit=p.pole.dot(p.light);
        double bright=p.kind!=699?.08+.38*abs(lit):view*lit>0?.62*pow(abs(lit),.35)*(r<92000?.45:r<117500?1.:.82)
                                 :abs(lit)*(r>92000&&r<117500?.05:.42);
        col=mix(col,V{.73,.69,.62}*bright,a);
      }
     }
   }
 }
 if(owner>=0){
   counts[owner].clear++;
   if(illuminated)counts[owner].lit++;
 }
 return col;
}
lights::Layer distant,close; // Comets beyond all planets, and plumes or aurora in front of them.
V sky(V d,DiskCount *counts,bool foreground,V behind={}){
 V col=bodies(d,counts,foreground,behind);
 if(close.on&&!foreground){auto l=close.at(d.x,d.y,d.z);col=col*l.through+V{l.r,l.g,l.b};}
 if(!aether.on)return col;
 weather::Color L,T;aether.open(d.x,d.y,d.z,L,T);return col*V{T.r,T.g,T.b}+V{L.r,L.g,L.b};
}
V plume(V col,V d,double limit,const Feature& f){
 V wind{sin(f.angle),cos(f.angle),0},side{wind.y,-wind.x,0};
 V origin{f.x,f.y,macro(f.x,f.y)-eye};
 double a=d.dot(wind),b=d.dot(side),x=origin.dot(wind),y=origin.dot(side);
 double integ=0,scatter=0;
 // Approximate sunlit particulate column with turbulence at multiple scales.
 auto add=[&](double tau,double brightness){
   integ+=tau;scatter+=tau*brightness;
 };
 double t0=(d.x*f.x+d.y*f.y)/max(1e-8,1-d.z*d.z);
 double span=3.1*f.r/max(.04,sqrt(1-d.z*d.z));
 if(t0>0 && abs(f.x*d.y-f.y*d.x)<3.15*f.r && t0*d.z<origin.z+f.h+span){
   int steps=34;
   for(int i=0;i<steps;i++){
     double t=t0+span*(2.*(i+.5)/steps-1);
     if(t<=0||t>=limit)continue;
     V q=d*t-origin; double h=q.z/f.h;
     if(h<0||h>1.08)continue;
     double w=f.r*(.23+.51*sqrt(h)+.34*smooth((h-.82)*6));
     double u=(q.dot(wind)-f.r*(.14*sin(h*13)+.58*smooth((h-.87)*8)))/w;
     double v=(q.dot(side)-f.r*.10*sin(h*19))/w;
     if(u*u+v*v>14)continue;
     double k=vol({u*1.35+9,v*1.35,q.z/f.r*1.7},5);
     double den=exp(-(sq(u)+sq(v))*(1.55+k)-1.9*k)*smooth((1.08-h)*12);
     add(den*(2*span/steps)/w*(1.5-.85*h),.103+.044*k+.025*u);
   }
 }
 // Integrate a curved, widening cloud. Clip to a bounding box in wind coordinates.
 double lo=0,hi=min(limit,2*(f.extent+origin.len()));
 auto clip=[&](double dir,double offset,double mn,double mx){
   if(abs(dir)<1e-9){if(-offset<mn||-offset>mx)hi=-1;return;}
   double s=(mn+offset)/dir,t=(mx+offset)/dir;lo=max(lo,min(s,t));hi=min(hi,max(s,t));
 };
 clip(a,x,-2*f.r,f.extent);clip(b,y,-.15*f.extent,.15*f.extent);
 clip(d.z,origin.z,f.h-3*f.r-.15*f.extent-sq(f.extent)/(2*R),f.h+3*f.r+.03*f.extent);
 if(hi>lo){
  double mid=.5*(lo+hi),travel=max(0.,mid*a-x);
  double w=f.r+.047*travel;
  double tc=origin.z+f.h-sq(travel)/(2*R)-travel*(wind.x*f.x+wind.y*f.y)/R;
  clip(b,y,-4*w,4*w);clip(d.z,tc,-3*w,3*w);
  int steps=32;
  for(int i=0;i<steps && hi>lo;i++){
    double t=mix(lo,hi,(i+.5)/steps),r=t*a-x;
    double width=f.r+.057*max(0.,r),dep=.66*f.r+.027*max(0.,r);
    double z=t*d.z-origin.z-f.h+sq(r)/(2*R)+r*(wind.x*f.x+wind.y*f.y)/R;
    double u=(t*b-y)/width,v=z/dep;
    if(u*u+v*v>14)continue;
    double k=vol({r/(f.r*2.1+.012*abs(r)),u*1.28+11,v*1.35+19},5);
    v+=.51*noise(r/4200,3)+k*.77;
    double den=exp(-1.28*(sq(u)+sq(v))+k*3.05)*smooth((r/f.r+1.6)*.6)*smooth((f.extent-r)/(.48*f.extent));
    add(den*(hi-lo)/steps/width*pow(f.r/width,.74)*.67,.128+.038*k+.014*v);
  }
 }
 if(integ<1e-7)return col;
 return mix(col,V{1.,.945,.907}*(scatter/integ*smooth(sun.z*8)),1-exp(-f.density*integ));
}
// Stratified uniform solid angle on the observed solar disk. Use a single
// incident direction per subpixel for direct lighting and both shadow paths.
V solarSample(V x,V y,int q,uint32_t index,V sun,double solarRad){
 if(spp==1)return sun;
 double z=1-(1-cos(solarRad))*(q+rnd(index^0x7affbb81u))/spp;
 double a=2*PI*(q*.61803398875+rnd(index^0x83a44c63u));
 return sun*z+(x*cos(a)+y*sin(a))*sqrt(max(0.,1-z*z));
}
// Asks the terrain and stones of ground.hpp, where that is in use, whether they stand in the way.
function<bool(V,V)> natural;
V modelLight(int index,V d,double t,V sun){
   const auto &f=models.faces[index];
   V n=models.normal(index,d),p=V{0,0,eye}+d*t+n*.002;
   if(f.gloss>.4 && n.dot(d)<-.05){
     // Thin foil is never flat. Crumple the normal, not the outline.
     V c=n+V{vol(p*5,4),vol(p*5+V{9,2,4},4),vol(p*5+V{3,8,1},4)}*(.9*(f.gloss-.4)/.6+.25);
     if(c.dot(d)<0)n=c.unit();
   }
   V paint=models.paint(index,p,t*px,n,d)*f.color;
   double light=max(0.,n.dot(sun));
   if(overcast)light=.45+.55*max(0.,n.z);
   else if(light>0 && (models.blocks(p,sun)||(natural?natural(p,sun):clasts.blocks(p,sun))))light=0;
   // Shadows on a model are lit by the ground around it and, under an atmosphere, by the sky.
   V fill=overcast?V{}:(base*(.5*(1-n.z)*max(0.,sun.z))+hue*(.17*sat(haze/1.8)*(1+n.z))+white*.012)*smooth(sun.z*8);
   double glint=light>0&&!overcast?f.gloss*pow(sat(n.dot((sun-d).unit())),60)*1.2:0;
   if(aether.on)return paint*(beam*(light*aether.sunny(p.x,p.y))+aetherUp*(.6+.4*n.z))+beam*white*glint;
 return beam*(paint*(white*light+fill)+white*glint);
}
double (*dusty)(V n,V to,V d,double dark)=nullptr; // The law of the ground in ground.hpp.
vector<V> anchors; // For each triangle: where its model stands, or a huge number and the number of its sky object.
int nearby=0,neighbor=-1; // Triangles from the first number on belong to this sky object.
V neighborLight(mesh::Hit solid,V d,V sun,DiskCount *counts){
   // A neighbor so close that its real shape shows, such as Didymos above Dimorphos.
   const auto &f=models.faces[solid.index];V p=V{0,0,eye}+d*solid.t,n=models.normal(solid.index,d);
   int neighbor=anchors[f.id].y;models.paint(solid.index,p,solid.t*px,n,d);
   double fine=solid.t*px,shaded=1;V smoothed=n;
   if(f.gloss<1.5)for(double s:{26.,9.,3.2,1.1})if(s>2*fine){V q=p*(1/s);n=n+V{vol(q,3),vol(q+V{9,2,4},3),vol(q+V{3,8,1},3)}*.30;}
   n=n.unit();
   // Stones too small for triangles: balls in the cells of three grids, with the shadows they cast.
   if(f.gloss<.5)for(double s:{9.,4.4,2.1}){
     double weight=smooth((s-1.6*fine)/(1.6*fine));if(weight<=0)break;
     V q=p*(1/s);int i=floor(q.x),j=floor(q.y),k=floor(q.z);
     for(int a=-1;a<=1;a++)for(int b=-1;b<=1;b++)for(int e=-1;e<=1;e++){
       uint32_t h=hash32((i+a)*73856093u^(j+b)*19349663u^(k+e)*83492791u^uint32_t(s*100));
       if(rnd(h)>.22)continue;
       V to=V{i+a+rnd(h+1),j+b+rnd(h+2),k+e+rnd(h+3)}-q;double r=.17+.2*rnd(h+4),far=to.len();
       if(far<r)n=mix(n,(to*(-1/max(far,1e-6))+smoothed*.35+V{rnd(h+5)-.5,rnd(h+6)-.5,rnd(h+7)-.5}).unit(),weight*.9).unit();
       else{double along=to.dot(sun);if(along>0&&(to-sun*along).len()<r)shaded*=1-weight*.85*smooth((1.3-along)/.4);}
     }
   }
   if(n.dot(d)>0)n=(n-d*(1.02*n.dot(d))).unit();
   double mu0=max(0.,n.dot(sun))*shaded,mu=max(0.,-n.dot(d));
   if(mu0>0&&models.blocks(p+models.normal(solid.index,d)*max(.6,.3*fine),sun))mu0=0;
   counts[neighbor].all++;counts[neighbor].clear++;counts[neighbor].lit+=mu0>0;
   if(f.gloss>1.5&&dusty)return beam*f.color*(mu0>0?dusty(n,sun,d,1):0); // The same dusty ground as under the camera.
   // Spots smaller than a pixel would only be noise.
   double broad=sat(120/fine-1),small=sat(10/fine-1);
   return beam*f.color*(1+(broad>0?.10*broad*vol(p*(1/60.),4):0)+(small>0?.12*small*vol(p*(1/5.),3):0))*(.5*mu0+mu0/(mu+mu0+.05)*.5);
}
V pixel(V d,V sun,DiskCount *counts,unsigned long long &ground,V behind){
 double t=trace(d);
 auto hit=clasts.trace({0,0,eye},d,t>0?t:1.e20);
 auto solid=models.trace({0,0,eye},d,hit.index>=0?hit.t:t>0?t:1.e20);
 if(neighbor>=0&&solid.index>=0&&models.faces[solid.index].id>=nearby)return neighborLight(solid,d,sun,counts);
 bool foreground=t>=0||hit.index>=0||solid.index>=0;
 ground+=foreground;
 V col{};
 if(!foreground||!planets.empty())col=sky(d,counts,foreground,behind);
 if(overcast)sun={0,0,1};
 if(solid.index>=0){
   t=solid.t;
   col=modelLight(solid.index,d,t,sun);
 }else if(hit.index>=0){
   t=hit.t;
   V point=V{0,0,eye}+d*t;
   V local=base*mix(white,sampleGrid<true>(point.x,point.y),.36);
   V fill=local*(material==0?.14:.18)*smooth(sun.z*8);
   if(aether.on)fill=local*skyShare();
   col=beam*clasts.shade(hit,{0,0,eye},d,sun,local*(material==0?.77:.52),local*1.14,fill,
     [sun](V p){
       if(overcast)return false;
       if(models.blocks(p,sun))return true;
       double maxr=reach;
       for(double s=.012;s<maxr;s*=1.55){
         V q=p+sun*s;
         if(abs(q.x)>=maxr || abs(q.y)>=maxr)break;
         if(q.z+.001<height(q.x,q.y,s*.00035))return true;
       }
       return false;
     });
 }else if(t>=0)col=surface(d,t,sun);
 if(overcast && !ambient && t>0)col=mix(veil*.86,col,exp(-t/sight));
 if(aether.on){if(t>0)col=veiled(d,t,col);}
 else if(haze>0 && !overcast){
   double path=t>0?min(1.,t/32000):1.;
   double m=max(.0,d.z);
   double k=fb(d.x*8+d.y*6,m*47,6);
   double g=exp(-m*12)*(.47+1.20*k+.68*fb(d.x*21,d.z*119,4));
   col=mix(col,hue*.23,sat(path*smooth(sun.z*8)*haze*(.08+.39*max(.0,g))));
 }
 for(auto &f:features)if(f.kind==0)col=plume(col,d,t>0?t:1.e10,f);
 return col;
}
// ground.hpp replaces the function that finds the color of a ray where a scene asks for it.
V (*lens)(V,V,DiskCount*,unsigned long long&,V)=pixel;
// Add stars as points of light. Terrain, rocks, models, planets, rings and plumes in front of
// each one are found by asking what a white background would contribute in its direction.
V drift{};         // How far the sky turns while the shutter is open: axis times angle.
V turned(V d,double part){ // Direction of a sky point at part -0.5 to 0.5 of the exposure.
 double a=sqrt(drift.dot(drift));if(a==0)return d;
 V k=drift*(1/a);a*=part;
 V side{k.y*d.z-k.z*d.y,k.z*d.x-k.x*d.z,k.x*d.y-k.y*d.x};
 return d*cos(a)+side*sin(a)+k*(k.dot(d)*(1-cos(a)));
}
void scatterStars(vector<float> &out,V F,V right,V up,V sun){
 constexpr int far=24;
 double angle=sqrt(drift.dot(drift));
 if(angle>0){
   // A trail is a row of fainter images less than a pixel apart.
   vector<Star> images;V k=drift*(1/angle);
   double reach=sqrt(1+sq(.5*W*px)+sq(.5*H*px));reach=1/reach-.03;
   for(auto &s:stars){
     double c=k.dot(s.dir);int n=(8+int(angle*sqrt(max(0.,1-c*c))/px*1.5))/8*8;
     for(int g=0;g<n;g+=8){
       if(turned(s.dir,(g+4.)/n-.5).dot(F)<reach-12*px)continue;
       for(int i=g;i<g+8;i++)images.push_back({turned(s.dir,(i+.5)/n-.5),s.light*(1./n)});
     }
   }
   stars.swap(images);
 }
 vector<V> seen(stars.size());vector<double> x(stars.size()),y(stars.size());
 vector<V> open(stars.size(),V{-1,-1,-1});
 // Where both ends of eight neighboring images have the same view, so have the ones between.
 for(int pass=0;pass<(angle>0?2:1);pass++){
 #pragma omp parallel for schedule(dynamic,64)
 for(size_t i=0;i<stars.size();i++){
   if(angle>0&&(i%8==0||i%8==7)!=(pass==0))continue;
   V d=stars[i].dir;double c=d.dot(F);
   if(c<=.02)continue;
   x[i]=.5*W+d.dot(right)/c/px;y[i]=.5*H-d.dot(up)/c/px;
   if(x[i]<-far||y[i]<-far||x[i]>W+far||y[i]>H+far)continue;
   double scale=expos/(px*px*c*c*c);
   if(max({stars[i].light.x,stars[i].light.y,stars[i].light.z})*scale<(angle>0?1e-4:1e-5))continue;
   V a=open[i/8*8],b=open[min(open.size()-1,i/8*8+7)];
   if(pass==1&&fabs(a.y-b.y)<.03&&a.y>=0&&b.y>=0)open[i]=(a+b)*.5;
   else{
     vector<DiskCount> unused(planets.size());unsigned long long none=0;
     open[i]=lens(d,sun,unused.data(),none,white)-lens(d,sun,unused.data(),none,{});
   }
   // A pixel at the edge of a flat sensor covers less sky.
   seen[i]=stars[i].light*open[i]*(clear(d)*scale);
 }}
 // Lens: 97 percent of the light in a sharp core, 3 percent in a wide halo.
 for(size_t i=0;i<stars.size();i++){
   double top=max({seen[i].x,seen[i].y,seen[i].z});
   if(top<1e-5)continue;
   int n=top>.5?far:3,cx=int(floor(x[i])),cy=int(floor(y[i]));
   for(int part=0;part<2;part++){
     auto weight=[&](int a,int b){
       double r2=sq(a+.5-x[i])+sq(b+.5-y[i]);
       return part?pow(1+r2/3,-1.6):exp(-r2/(2*.5*.5));
     };
     int m=part?n:3;double sum=0;
     for(int b=cy-m;b<=cy+m;b++)for(int a=cx-m;a<=cx+m;a++)sum+=weight(a,b);
     for(int b=max(0,cy-m);b<=min(H-1,cy+m);b++)for(int a=max(0,cx-m);a<=min(W-1,cx+m);a++){
       V add=seen[i]*(weight(a,b)/sum*(part?.03:.97));
       double peak=max({add.x,add.y,add.z});
       if(peak>1)add=mix(add,white*peak,1-1/sqrt(peak)); // Full pixels of a sensor turn white.
       size_t k=(size_t(b)*W+a)*3;out[k]+=add.x;out[k+1]+=add.y;out[k+2]+=add.z;
     }
   }
 }
}
double readnum();V readv();
#ifndef main // Studies include this file for its tools and bring their own ground.
#include "ground.hpp"
#endif
double readnum(){double a;if(scanf("%lf",&a)!=1)exit(4);return a;}
V readv(){return {readnum(),readnum(),readnum()};}
bool load(const string &path,void *to,size_t bytes){
 FILE *f=fopen(path.c_str(),"rb");if(!f)return false;
 bool ok=fread(to,1,bytes,f)==bytes;fclose(f);return ok;
}
// Settings that follow the original parameter list. Large arrays come from files in a folder.
int extend(string folder,V &key,double &keyRad){
 distant.load(folder+"/distant");close.load(folder+"/close");
 if(aether.load(folder+"/air")){ // Mean light of the sky on level ground.
   for(int j=0;j<16;j++)for(int i=0;i<32;i++){double z=sqrt((j+.5)/16),a=2*PI*(i+.5)/32,r=sqrt(1-z*z);auto c=aether.around(r*sin(a),r*cos(a),z);aetherUp=aetherUp+V{c.r,c.g,c.b}*(1/512.);}
 }
 beam=readv();key=readv();keyRad=readnum()*PI/360;craters=readnum();
 overcast=readnum()>0;veil=readv();sight=readnum();
 for(auto &p:planets){
   p.band=readnum();p.prime=readv();p.w=readnum();p.h=readnum();
   p.ninety={p.pole.y*p.prime.z-p.pole.z*p.prime.y,p.pole.z*p.prime.x-p.pole.x*p.prime.z,p.pole.x*p.prime.y-p.pole.y*p.prime.x};
   if(p.w){
     p.map.resize(size_t(p.w)*p.h*3);
     if(!load(folder+"/disk"+to_string(p.kind),p.map.data(),p.map.size()*4))return 6;
   }
 }
 int count=readnum();
 for(int k=0;k<count;k++){
   Level l;l.n=readnum();l.step=readnum();l.edge=l.step*(l.n/2-2);
   l.cells.resize(size_t(l.n)*l.n);
   if(!load(folder+"/level"+to_string(k),l.cells.data(),l.cells.size()*sizeof(Cell)))return 7;
   levels.push_back(move(l));
 }
 if(count){reach=levels.back().edge;relief=true;eye=0;}
 int triangles=readnum();
 if(triangles){
   vector<float> raw(size_t(triangles)*15);
   if(!load(folder+"/mesh",raw.data(),raw.size()*4))return 8;
   for(int i=0;i<triangles;i++){
     float *q=&raw[size_t(i)*15];
     V a{q[0],q[1],q[2]},b{q[3],q[4],q[5]},c{q[6],q[7],q[8]};
     models.faces.push_back({a,b-a,c-a,{q[9],q[10],q[11]},q[12],i});
     anchors.push_back({q[13],q[14],0});
     if(q[13]>1e8){if(neighbor<0){nearby=i;neighbor=int(q[14]);}planets[int(q[14])].solid=true;}
   }
   int images=readnum();
   if(images>=0){ // Smooth corner normals, texture coordinates and an image number for each triangle.
     models.skins.resize(triangles);
     if(!load(folder+"/skin",models.skins.data(),size_t(triangles)*sizeof(mesh::Skin)))return 10;
     for(int i=0;i<images;i++){
       int w=readnum(),h=readnum();vector<uint8_t> raw(size_t(w)*h*3);
       if(!load(folder+"/image"+to_string(i),raw.data(),raw.size()))return 10;
       models.images.emplace_back(w,h,raw);
     }
   }
 }
 boulders=readnum();
 globe::clouds.w=readnum();globe::clouds.h=readnum();
 if(globe::clouds.w){
   globe::clouds.a.resize(size_t(globe::clouds.w)*globe::clouds.h*2);
   if(!load(folder+"/clouds",globe::clouds.a.data(),globe::clouds.a.size()*4))return 11;
 }
 ambient=readnum()>0;
 int points=readnum();
 if(points){
   vector<float> raw(size_t(points)*6);
   if(!load(folder+"/stars",raw.data(),raw.size()*4))return 9;
   for(int i=0;i<points;i++){float *q=&raw[size_t(i)*6];stars.push_back({{q[0],q[1],q[2]},{q[3],q[4],q[5]}});}
   glow.w=readnum();glow.h=readnum();glow.x=readv();glow.y=readv();glow.z=readv();
   glow.map.resize(size_t(glow.w)*glow.h*3);
   if(!load(folder+"/glow",glow.map.data(),glow.map.size()*4))return 9;
   drift=readv();
 }
#ifndef main
 return ground::read();
#endif
 return 0;
}
int main(int argc,char**argv){
 if(argc<3 || argc>5)return 1;
 W=readnum();H=readnum();spp=readnum();seed=readnum();
 double az=readnum(),el=readnum(),hfov=readnum();
 N=readnum();spacing=readnum();R=readnum();rough=readnum();haze=readnum();
 expos=readnum();material=readnum();offx=readnum();offy=readnum();
 base=readv();hue=readv();sun=readv();solarRad=readnum()*rad*.5;
 int count=readnum();
 while(count-->0){
  SkyBody p;p.kind=readnum();p.dir=readv();p.light=readv();p.pole=readv();p.color=readv();
  p.d=readnum();p.a=readnum();p.b=readnum();p.r1=readnum();p.r2=readnum();p.strength=readnum();
  planets.push_back(p);
 }
 count=readnum();
 while(count-->0){
   Feature f;f.kind=readnum();f.x=readnum();f.y=readnum();f.r=readnum();f.h=readnum();
   f.angle=readnum()*rad;f.extent=readnum();f.density=readnum();features.push_back(f);
 }
 grid.resize(N*N);FILE* file=fopen(argv[1],"rb");
 if(!file || fread(grid.data(),sizeof(Cell),N*N,file)!=size_t(N*N))return 2;
 fclose(file);
 relief=any_of(grid.begin(),grid.end(),[](Cell c){return c.z!=0;});
 for(int i=0;i<1024*1024;i++)lut[i]=2*rnd(i)-1;
 double abundance=readnum();
 double sensorHeight=1.6;
 if(argc>=4)sensorHeight=readnum();
 V key=sun;double keyRad=solarRad;
 reach=spacing*(N/2-2);
 if(argc==5){int e=extend(argv[4],key,keyRad);if(e)return e;}
 px=2*tan(hfov*rad*.5)/W;
#ifndef main
 if(ground::style.on)ground::raise(az,hfov,key);
#endif
 auto stand=[](double x,double y,double fp){
#ifndef main
   if(ground::style.on)return ground::pyramid.height(x,y);
#endif
   return height(x,y,fp);};
 eye=stand(0,0,0)+sensorHeight;
 // Models arrive with z above the ground at their anchor point.
 if(!models.faces.empty()){
#ifndef main
   if(ground::style.on)ground::park(anchors);else
#endif
   for(size_t i=0;i<anchors.size();i++)if(anchors[i].x<1e8)models.faces[i].a.z+=stand(anchors[i].x,anchors[i].y,.05);
   models.finish();
 }
 // Nobody parks on a boulder. Keep the footprint of each model free of anything bigger than a fist.
 vector<array<double,3>> parked;
 for(size_t i=0;i<anchors.size();i++){
   if(anchors[i].x>1e8)break;
   if(parked.empty()||parked.back()[0]!=anchors[i].x||parked.back()[1]!=anchors[i].y)parked.push_back({anchors[i].x,anchors[i].y,0});
 }
 for(auto &p:parked)for(auto &f:models.faces){
   if(abs(f.a.x-p[0])<20&&abs(f.a.y-p[1])<20)p[2]=max(p[2],hypot(f.a.x-p[0],f.a.y-p[1]));
 }
 clasts.taken=[&](double x,double y,double s){
   for(auto &p:parked)if(s>.09&&hypot(x-p[0],y-p[1])<p[2]*.85+s)return true;
   return false;
 };
#ifndef main
 if(ground::style.on){ground::scatter(clasts.taken,az,hfov);ground::start();}else
#endif
 clasts.make([](double x,double y){return height(x,y,0.);},abundance,0,boulders);
 V F=direction(az,el),right=direction(az+90,0),up=direction(az,el+90);
 vector<float> out(W*H*3);
 // One writer per scanline avoids atomics and thread-count dependence.
 vector<DiskCount> rows(H*planets.size());
 vector<unsigned long long> ground(H);
 V axisX=hypot(key.x,key.y)>1e-12 ? V{key.y,-key.x,0}.unit() : V{1,0,0};
 V axisY={-key.z*axisX.y,key.z*axisX.x,key.x*axisX.y-key.y*axisX.x};
 int side=int(sqrt(spp));
 #pragma omp parallel for schedule(dynamic,2)
 for(int j=0;j<H;j++)for(int i=0;i<W;i++){
   V col{};
   for(int q=0;q<spp;q++){
     double u=(q+.5)/spp,v=fmod(.5+q*.61803398875,1.);
     if(spp>1 && side*side==spp){
       uint32_t seq=uint32_t(j*W+i)*spp+q;
       u=(q%side+rnd(seq^0xba13e55u))/side;
       v=(q/side+rnd(seq^0x11a5c1fu))/side;
     }else if(spp>1){u=fmod(u+rnd(j*W+i),1.);v=fmod(v+rnd((j*W+i)^0xcd12a13),1.);}
     V d=(F+right*((i+u-.5*W)*px)+up*((.5*H-j-v)*px)).unit();
     auto counts=planets.empty()? nullptr : &rows[j*planets.size()];
     V behind{};
     if(distant.on){auto l=distant.at(d.x,d.y,d.z);behind=V{l.r,l.g,l.b}*clear(d);}
     if(glow.w){
       // The samples of one pixel share the moments of a long exposure.
       int n=min(200,1+int(sqrt(drift.dot(drift))/.0035));n=(n+spp-1)/spp;
       for(int m=0;m<n;m++){
         double t=drift.dot(drift)>0?(m*spp+q+rnd((j*W+i)*31u+q))/(n*spp):.5;
         behind=behind+glow.at(turned(d,.5-t))*(clear(d)/n);
       }
     }
     col=col+lens(d,solarSample(axisX,axisY,q,j*W+i,key,keyRad),counts,ground[j],behind);
   }
   col=col*(expos/spp);
   int k=(j*W+i)*3;out[k]=col.x;out[k+1]=col.y;out[k+2]=col.z;
 }
 if(!stars.empty())scatterStars(out,F,right,up,key);
 if(argc>=4){
   FILE* stats=fopen(argv[3],"w");if(!stats)return 5;
   unsigned long long total=0;
   for(auto n:ground)total+=n;
   fprintf(stats,"%llu\n",total);
   for(size_t i=0;i<planets.size();i++){
     DiskCount sum;
     for(int j=0;j<H;j++){
       auto c=rows[j*planets.size()+i];
       sum.all+=c.all;sum.clear+=c.clear;sum.lit+=c.lit;
     }
     fprintf(stats,"%d %llu %llu %llu\n",planets[i].kind,sum.all,sum.clear,sum.lit);
   }
   if(fclose(stats))return 5;
 }
 file=fopen(argv[2],"wb");if(!file)return 3;
 return fwrite(out.data(),sizeof(float),out.size(),file)==out.size() ? 0:4;
}
