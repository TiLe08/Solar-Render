// Surface / CPU renderer. East, north, up. Ground in m, celestial distances in km.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>
#include <cstdint>
#include <cstdlib>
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
fragments::Field clasts;
struct SkyBody{int kind;V dir,light,pole,color;double d,a,b,r1,r2,strength;};
struct Feature{int kind;double x,y,r,h,angle,extent,density;};
vector<SkyBody> planets;
vector<Feature> features;
struct Cell{float z,r,g,b;};
vector<Cell> grid;
template<bool color=false> V sampleGrid(double x,double y){
 double i=clamp(x/spacing+N/2,0.,N-1.001),j=clamp(y/spacing+N/2,0.,N-1.001);
 const Cell *p=&grid[int(j)*N+int(i)];
 double f=i-int(i),g=j-int(j);
 auto ch=[&](float Cell::*m){return mix(mix(p[0].*m,p[1].*m,f),mix(p[N].*m,p[N+1].*m,f),g);};
 if constexpr(color)return {ch(&Cell::r),ch(&Cell::g),ch(&Cell::b)};
 return {ch(&Cell::z),0,0};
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
double height(double x,double y,double footprint){
 double z=macro(x,y);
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
 double t=.0001,t0=0,limit=spacing*(N/2-2);
 for(int i=0;i<900 && t<limit;i++){
   double dz=eye+d.z*t-height(d.x*t,d.y*t,t*px*.33);
   if(dz<0){
    for(int k=0;k<8;k++){
     double m=.5*(t+t0);
     if(eye+d.z*m<height(d.x*m,d.y*m,m*px*.33))t=m;else t0=m;
    }return t;
   }
   t0=t;
   double slope=(t<40?.39:.12)*rough+max(.0,-d.z)+.05;
   double step=max(max(.004,t*px*1.34),min(max(2.,t*.24),dz*.76/slope));
   if(relief && rough==0)step=min(step,spacing*.4);
   t+=step;
   if(d.z>0 && dz>40 && features.size()<=1 && (features.empty()||features[0].kind==0) && material==0 && !relief)return -1;
 }return -1;
}
V surface(V d,double t,V sun){
 double x=d.x*t,y=d.y*t,z=eye+t*d.z,fp=max(.001,px*t*.42);
 double e=max(relief && rough==0 ? spacing*.83 : .001,fp*.77);
 auto h=[&](double a,double b){return height(a,b,t*px*.33);};
 V n=V{h(x-e,y)-h(x+e,y),h(x,y-e)-h(x,y+e),2*e}.unit();
 double u=x+offx+27.1,v=y+offy+3.7;
 double dust=fb(u*.91,v*.91,4), grit=fb(u*37,v*43,3);
 double rock=rubble(u*.83,v*.83)+rubble((.83*u+.56*v)*2.2,(.83*v-.56*u)*2.2);
 double fine=sat(.15/fp);
 n=(n+V{grit,noise(u*49,v*21),0}*(.31*fine*rough)).unit();
 double light=sun.z>0?max(.0,n.dot(sun)):0,occ=0;
 for(double k:{.035,.22,1.3,8.}){
   if(k<fp)continue;
   occ+=sat((h(x+k,y)+h(x-k,y)+h(x,y+k)+h(x,y-k)-4*z)/k)*.155;
 }
 if(light>0){
   double maxr=spacing*(N/2-1);
   if(t<350 && clasts.blocks({x,y,z+.00015},sun))light=0;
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
 double fill=(material==0?.122:.036)*(.65+.35*n.z)*smooth(sun.z*8);
 double response=material==1?(.53*light+.47*light/(max(.0,-n.dot(d))+light+.001)):light;
 double sparkle=pow(sat(n.dot((sun-d).unit())),50)*.065;
 return (col*(response+fill)+white*(sparkle*min(light*4,1.)))*(1-occ);
}
// Intersect an oblate spheroid with a ray. Pole and Sun are in the same frame.
struct DiskCount { unsigned long long all=0, clear=0, lit=0; };
// Count the actual subpixel rays, including those blocked by solid foreground.
// Objects are serialized far to near. Only the last opaque hit is visible.
V sky(V d,DiskCount *counts,bool foreground){
 int owner=-1;
 bool illuminated=false;
 double ca=sun.dot(d);
 V col=hue*(smooth(sun.z*8)*haze*(.003+.040*exp(-abs(d.z)*15)+.014*pow(max(0.,ca),12)));
 if(haze>.6){
   double optical=1-exp(-haze*.7);
   col=col+hue*(smooth(8*sun.z)*optical*(.135+.11*exp(-abs(d.z)*4)+.29*pow(max(0.,ca),12)));
 }
 if(ca>cos(max(solarRad,px*.62)))col=white*(80*min(1.,sq(solarRad/(px*.62))));
 for(size_t index=0;index<planets.size();index++){
   const auto &p=planets[index];
   double cone=d.dot(p.dir);
   if(cone<0 || (1-cone*cone)*p.d*p.d>sq(max(p.r2,p.a)*1.01))continue;
   V o=p.dir*(-p.d); double f=sq(p.a/p.b)-1;
   double A=1+f*sq(d.dot(p.pole)),B=o.dot(d)+f*o.dot(p.pole)*d.dot(p.pole);
   double C=o.dot(o)+f*sq(o.dot(p.pole))-sq(p.a),disc=B*B-A*C;
   double t=1e30;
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
    V c=p.color*(1+band);
    if(p.kind==399){
      double q=vol(pos*(4/p.a),6);
      c=mix(c,V{.29,.265,.14},smooth(q*5));
      c=mix(c,white*.8,smooth((vol(pos*(11/p.a),6)+.13)*2.4));
    }
    double shade=(.58*ll+.42*ll/(ll+mu+.001))*(.74+.26*mu);
    col=c*shade+V{.51,.77,.94}*(.08*pow(1-mu,3)*smooth((mu0+.045)*8));
   }
   if(!foreground && p.r2>0 && abs(d.dot(p.pole))>1.e-9){
     double tr=-o.dot(p.pole)/d.dot(p.pole);
     if(tr>0 && tr<t){
      V v=o+d*tr; double r=v.len();
      if(r>=p.r1 && r<=p.r2 && (v.dot(p.light)>0 || v.dot(v)-sq(v.dot(p.light))>sq(p.a))){
        double a=p.strength;
        if(p.kind==899)a*=((abs(r-53200)<60||abs(r-62930)<45)?.95:.07);
        if(p.kind==699 && r>117500&&r<122100)a*=.035;
        col=mix(col,V{.73,.69,.62}*(.08+.38*abs(p.pole.dot(p.light))),a);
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
V solarSample(V x,V y,int q,uint32_t index){
 if(spp==1)return sun;
 double z=1-(1-cos(solarRad))*(q+rnd(index^0x7affbb81u))/spp;
 double a=2*PI*(q*.61803398875+rnd(index^0x83a44c63u));
 return sun*z+(x*cos(a)+y*sin(a))*sqrt(max(0.,1-z*z));
}
V pixel(V d,V sun,DiskCount *counts,unsigned long long &ground){
 double t=trace(d);
 auto hit=clasts.trace({0,0,eye},d,t>0?t:1.e20);
 bool foreground=t>=0||hit.index>=0;
 ground+=foreground;
 V col{};
 if(!foreground||!planets.empty())col=sky(d,counts,foreground);
 if(hit.index>=0){
   t=hit.t;
   V point=V{0,0,eye}+d*t;
   V local=base*mix(white,sampleGrid<true>(point.x,point.y),.36);
   V fill=local*(material==0?.14:.18)*smooth(sun.z*8);
   col=clasts.shade(hit,{0,0,eye},d,sun,local*(material==0?.77:.52),local*1.14,fill,
     [sun](V p){
       double maxr=spacing*(N/2-1);
       for(double s=.012;s<maxr;s*=1.55){
         V q=p+sun*s;
         if(abs(q.x)>=maxr || abs(q.y)>=maxr)break;
         if(q.z+.001<height(q.x,q.y,s*.00035))return true;
       }
       return false;
     });
 }else if(t>=0)col=surface(d,t,sun);
 if(haze>0){
   double path=t>0?min(1.,t/32000):1.;
   double m=max(.0,d.z);
   double k=fb(d.x*8+d.y*6,m*47,6);
   double g=exp(-m*12)*(.47+1.20*k+.68*fb(d.x*21,d.z*119,4));
   col=mix(col,hue*.23,sat(path*smooth(sun.z*8)*haze*(.08+.39*max(.0,g))));
 }
 for(auto &f:features)if(f.kind==0)col=plume(col,d,t>0?t:1.e10,f);
 return col;
}
double readnum(){double a;if(scanf("%lf",&a)!=1)exit(4);return a;}
V readv(){return {readnum(),readnum(),readnum()};}
int main(int argc,char**argv){
 if(argc!=3 && argc!=4)return 1;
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
 if(argc==4)sensorHeight=readnum();
 eye=height(0,0,0)+sensorHeight;
 clasts.make([](double x,double y){return height(x,y,0.);},abundance);
 px=2*tan(hfov*rad*.5)/W;
 V F=direction(az,el),right=direction(az+90,0),up=direction(az,el+90);
 vector<float> out(W*H*3);
 // One writer per scanline avoids atomics and thread-count dependence.
 vector<DiskCount> rows(H*planets.size());
 vector<unsigned long long> ground(H);
 V axisX=hypot(sun.x,sun.y)>1e-12 ? V{sun.y,-sun.x,0}.unit() : V{1,0,0};
 V axisY={-sun.z*axisX.y,sun.z*axisX.x,sun.x*axisX.y-sun.y*axisX.x};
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
     col=col+pixel(d,solarSample(axisX,axisY,q,j*W+i),counts,ground[j]);
   }
   col=col*(expos/spp);
   int k=(j*W+i)*3;out[k]=col.x;out[k+1]=col.y;out[k+2]=col.z;
 }
 if(argc==4){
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
