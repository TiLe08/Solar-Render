// Clear air: molecules, aerosol and ozone around a round planet, with multiple scattering.
// Method: Bruneton and Neyret 2008 for transmittance, Hillaire 2020 for multiple scattering.
// Light is spectral here. It becomes red, green and blue only at the end.
#pragma once
#include "core.hpp"
#include <functional>
namespace air{
constexpr int NL=12;
using S=std::array<float,NL>;
inline double wave(int i){return 390+30*i;}
// Bruneton's reference tables, every 10 nm from 360 nm. Solar spectrum ASTM G173, W/m2/nm.
inline const double SOLAR[]={1.11776,1.14259,1.01249,1.14716,1.72765,1.73054,1.6887,1.61253,1.91198,2.03474,2.02042,2.02212,1.93377,1.95809,
 1.91686,1.8298,1.8685,1.8931,1.85149,1.8504,1.8341,1.8345,1.8147,1.78158,1.7533,1.6965,1.68194,1.64654,1.6048,1.52143,1.55622,1.5113,1.474,1.4482,1.41018,1.36775,1.34188};
// Ozone cross section in 1e-25 m2.
inline const double OZONE[]={.0118,.002182,.002818,.006636,.01527,.02763,.0552,.08451,.1582,.2316,.3669,.4924,.7752,.9016,1.48,1.602,2.139,2.755,
 3.091,3.5,4.266,4.672,4.398,4.701,5.019,4.305,3.74,3.215,2.662,2.238,1.852,1.473,1.209,.9423,.7455,.6566,.5105};
struct Source{V dir;float power;float size=0;V paint{1,1,1};}; // Sun and Moon. Power is relative to full sunlight. size is its radius in the sky if it is not that of the star.
struct Setup{double aod=.1,angstrom=1.3,ozone=300,pressure=1,absorb=.06,blue=0,g=.76,ground=0,haze=1500;double radius=6371000;V soil{.2f,.2f,.2f};
 double scale=8400,rayleigh=0;       // Height in which the gas thins to 1/e, and its scattering per m at 550 nm. 0 is Earth's air.
 double top=100000;                  // Where the air ends for the renderer, in m.
 vector<float> absorber;             // Optical depth of an absorbing gas such as methane above height 0, by wavelength, if it were mixed evenly.
 double cold=1e9,above=1;            // It condenses at this height. Share of it that is left above.
 double star=0;                      // Temperature in K of the star. 0 is the Sun.
 double disk=.0093;                  // Diameter of the star in the sky, radians.
 vector<float> extinction,albedo,phase,angles; // Aerosol from engine/aerosol.py by wavelength, instead of the Earth's haze.
};
struct Air{
 Setup s;S ray{},mie{},mieAbs{},oz{},soil{};
 double W[3][NL];           // Spectrum to linear sRGB.
 float ref[NL];             // Midday daylight, the white of the camera.
 double rTop,H,TOP=100000;bool gas=false;V tint{1,1,1}; // tint: color of the starlight outside the air.
 static constexpr int TM=256,TH=64,MM=32,MH=32;
 vector<S> trans,multi;
 void init(Setup q){
   s=q;TOP=s.top;gas=!s.absorber.empty();
   for(int i=0;i<NL;i++){
     double l=wave(i),k=std::pow(550/l,4.08);
     ray[i]=s.rayleigh>0?s.rayleigh*k:1.149e-5*k*s.pressure;
     double ext=s.aod/s.haze*std::exp(std::min(2500.,s.ground)/s.haze)*std::pow(550/l,s.angstrom);
     double lost=std::min(.4,s.absorb+s.blue*std::max(0.,(560-l)/170));
     if(!s.albedo.empty()){ext=s.aod/s.haze*s.extinction[i];lost=1-s.albedo[i];}
     mie[i]=ext*(1-lost);mieAbs[i]=ext*lost;
     int a=int((l-360)/10);
     oz[i]=OZONE[a]*1e-25*s.ozone*2.687e20/15000;
     if(gas)oz[i]=s.absorber[i]/s.scale;
     ref[i]=std::exp(-(.55*1.149e-5*k*8400+OZONE[a]*1e-25*300*2.687e20)*1.2);
   }
   color();if(s.star>0){S day;std::copy(ref,ref+NL,day.begin());tint=rgb(day);}
   // Give the soil a spectrum by its place between the three primaries.
   for(int i=0;i<NL;i++){double l=wave(i);
     soil[i]=l<490?s.soil.z:l<550?mix(s.soil.z,s.soil.y,float((l-490)/60)):l<620?mix(s.soil.y,s.soil.x,float((l-550)/70)):s.soil.x;}
   rTop=s.radius+TOP;H=std::sqrt(rTop*rTop-s.radius*s.radius);
   trans.resize(TM*TH);
   #pragma omp parallel for
   for(int j=0;j<TH;j++)for(int i=0;i<TM;i++){double r,mu;fromT(i/(TM-1.),j/(TH-1.),r,mu);trans[j*TM+i]=depth(r,mu);}
   multi.resize(MM*MH);
   #pragma omp parallel for schedule(dynamic)
   for(int j=0;j<MH;j++)for(int i=0;i<MM;i++)multi[j*MM+i]=bounce(s.radius+10+(TOP-20)*sq(j/(MH-1.)),-1+2*i/(MM-1.));
 }
 void color(){
   auto lobe=[](double l,double c,double a,double b){double t=(l-c)*(l<c?a:b);return std::exp(-.5*t*t);};
   const double M[3][3]={{3.2406,-1.5372,-.4986},{-.9689,1.8758,.0415},{.0557,-.2040,1.0570}};
   double white[3]={},Y=0;
   for(int i=0;i<NL;i++){
     double l=wave(i),x[3]={.362*lobe(l,442,.0624,.0374)+1.056*lobe(l,599.8,.0264,.0323)-.065*lobe(l,501.1,.0490,.0382),
       .821*lobe(l,568.8,.0213,.0247)+.286*lobe(l,530.9,.0613,.0322),1.217*lobe(l,437,.0845,.0278)+.681*lobe(l,459,.0385,.0725)};
     double e=SOLAR[int((l-360)/10)];
     for(int c=0;c<3;c++){W[c][i]=e*(M[c][0]*x[0]+M[c][1]*x[1]+M[c][2]*x[2]);white[c]+=W[c][i]*ref[i];}
     Y+=e*x[1];
   }
   (void)Y;
   for(int c=0;c<3;c++)for(int i=0;i<NL;i++)W[c][i]/=white[c];
   if(s.star>0){ // Another star has another color. The camera stays set to daylight on Earth, and the brightness stays that of 1 for a white card.
     auto planck=[](double l,double t){return 1/(std::exp(1.4387769e7/(l*t))-1);};
     double all=0,sum=0;for(int i=0;i<NL;i++){double k=planck(wave(i),s.star)/planck(wave(i),5772);for(int c=0;c<3;c++){double y=(c==0?.2126:c==1?.7152:.0722)*W[c][i];all+=y;sum+=y*k;}}
     for(int i=0;i<NL;i++){double k=planck(wave(i),s.star)/planck(wave(i),5772)*all/sum;for(int c=0;c<3;c++)W[c][i]*=k;}
   }
 }
 V rgb(const S &a)const{
   double o[3]={};for(int c=0;c<3;c++)for(int i=0;i<NL;i++)o[c]+=W[c][i]*a[i];
   return {float(std::max(0.,o[0])),float(std::max(0.,o[1])),float(std::max(0.,o[2]))};
 }
 // Filter effect of a transmittance spectrum on the light of the star. Clear air gives 1, so nothing takes the color of the star twice.
 V filter(const S &a)const{S b;for(int i=0;i<NL;i++)b[i]=a[i]*ref[i];V c=rgb(b);return s.star>0?V{c.x/std::max(1e-3f,tint.x),c.y/std::max(1e-3f,tint.y),c.z/std::max(1e-3f,tint.z)}:c;}
 void density(double h,double &r,double &m,double &o)const{
   h=std::max(0.,h);r=std::exp(-h/s.scale);m=std::exp(-h/s.haze);o=gas?r*(h<s.cold?1:s.above+(1-s.above)*std::exp((s.cold-h)/(.08*s.scale))):std::max(0.,1-std::abs(h-25000)/15000);
 }
 void fromT(double u,double v,double &r,double &mu)const{
   double rho=H*v;r=std::sqrt(rho*rho+s.radius*s.radius);
   double lo=rTop-r,hi=rho+H,d=lo+u*(hi-lo);
   mu=d<1e-6?1:std::clamp((H*H-rho*rho-d*d)/(2*r*d),-1.,1.);
 }
 S depth(double r,double mu)const{
   double d=std::max(0.,-r*mu+std::sqrt(std::max(0.,r*r*(mu*mu-1)+rTop*rTop)));
   constexpr int n=160;double a=0,b=0,c=0,last=0;
   for(int i=0;i<n;i++){
     double e=d*sq((i+1.)/n),t=.5*(e+last),x,y,z;
     density(std::sqrt(r*r+t*t+2*r*mu*t)-s.radius,x,y,z);
     a+=x*(e-last);b+=y*(e-last);c+=z*(e-last);last=e;
   }
   S o;for(int i=0;i<NL;i++)o[i]=std::exp(-(ray[i]*a+(mie[i]+mieAbs[i])*b+oz[i]*c));
   return o;
 }
 // Light left after passing from here to space. Nothing below the horizon of the globe.
 bool toSpace(double r,double mu,S &o)const{
   r=std::max(r,s.radius+1);
   double sinH=s.radius/r,cosH=-std::sqrt(std::max(0.,1-sinH*sinH));
   // The Sun is half a degree wide, so it sets gradually.
   double part=std::clamp((mu-cosH)/s.disk+.5,0.,1.);
   if(part<=0){o.fill(0);return false;}
   mu=std::max(mu,cosH+1e-5);
   double rho=std::sqrt(std::max(0.,r*r-s.radius*s.radius)),d=std::max(0.,-r*mu+std::sqrt(std::max(0.,r*r*(mu*mu-1)+rTop*rTop)));
   double lo=rTop-r,hi=rho+H,x=std::clamp((d-lo)/(hi-lo),0.,1.)*(TM-1),y=std::clamp(rho/H,0.,1.)*(TH-1);
   int i=std::min(int(x),TM-2),j=std::min(int(y),TH-2);float f=x-i,g=y-j;
   const S &a=trans[j*TM+i],&b=trans[j*TM+i+1],&c=trans[(j+1)*TM+i],&e=trans[(j+1)*TM+i+1];
   for(int k=0;k<NL;k++)o[k]=mix(mix(a[k],b[k],f),mix(c[k],e[k],f),g)*part;
   return true;
 }
 static double rayleigh(double c){return 3/(16*PI)*(1+c*c);}
 double haze(double c)const{
   double g=s.g,a=3/(8*PI)*(1-g*g)*(1+c*c)/((2+g*g)*std::pow(1+g*g-2*g*c,1.5));
   double b=-.35,e=(1-b*b)/(4*PI*std::pow(1+b*b-2*b*c,1.5));
   return .93*a+.07*e;
 }
 // Phase function of the aerosol by wavelength.
 void scatter(double c,S &o)const{
   if(s.phase.empty()){o.fill(float(haze(c)));return;}
   float a=float(std::acos(std::clamp(c,-1.,1.))*57.29577951);int n=int(s.angles.size()),k=std::clamp(int(std::upper_bound(s.angles.begin(),s.angles.end(),a)-s.angles.begin())-1,0,n-2);
   float f=sat((a-s.angles[k])/(s.angles[k+1]-s.angles[k]));for(int i=0;i<NL;i++)o[i]=mix(s.phase[i*n+k],s.phase[i*n+k+1],f);
 }
 S bounce(double r,double mus)const{
   V sun{float(std::sqrt(std::max(0.,1-mus*mus))),0,float(mus)};
   S L{},F{};constexpr int nd=48;
   for(int q=0;q<nd;q++){
     double z=1-2*(q+.5)/nd,p=q*2.39996323,h=std::sqrt(1-z*z);
     V d{float(h*std::cos(p)),float(h*std::sin(p)),float(z)};
     double disc=r*r*(z*z-1)+s.radius*s.radius,end;bool hit=z<0&&disc>0;
     end=hit?-r*z-std::sqrt(disc):-r*z+std::sqrt(std::max(0.,r*r*(z*z-1)+rTop*rTop));
     S T;T.fill(1);constexpr int n=24;
     for(int i=0;i<n;i++){
       double t0=end*sq(i/(double)n),t1=end*sq((i+1.)/n),t=.5*(t0+t1),dt=t1-t0,a,b,c;
       double rr=std::sqrt(r*r+t*t+2*r*z*t);density(rr-s.radius,a,b,c);
       double ms=(r*mus+t*d.dot(sun))/rr;S v;toSpace(rr,ms,v);
       for(int k=0;k<NL;k++){
         double sc=ray[k]*a+mie[k]*b,ex=sc+mieAbs[k]*b+oz[k]*c,e=std::exp(-ex*dt),w=ex>1e-12?(1-e)/ex:dt;
         L[k]+=T[k]*sc*w*v[k]/(4*PI);F[k]+=T[k]*sc*w;T[k]*=e;
       }
     }
     if(hit){
       double rr=s.radius,ms=(r*mus+end*d.dot(sun))/rr;S v;toSpace(rr,ms,v);
       for(int k=0;k<NL;k++)L[k]+=T[k]*soil[k]/PI*std::max(0.,ms)*v[k];
     }
   }
   S o;for(int k=0;k<NL;k++){double l=L[k]/nd,f=F[k]/nd;o[k]=l/(1-std::min(.98,f));}
   return o;
 }
 void many(double h,double mus,S &o)const{
   double x=std::clamp((mus+1)/2,0.,1.)*(MM-1),y=std::sqrt(std::clamp((h-10)/(TOP-20),0.,1.))*(MH-1);
   int i=std::min(int(x),MM-2),j=std::min(int(y),MH-2);float f=x-i,g=y-j;
   const S &a=multi[j*MM+i],&b=multi[j*MM+i+1],&c=multi[(j+1)*MM+i],&e=multi[(j+1)*MM+i+1];
   for(int k=0;k<NL;k++)o[k]=mix(mix(a[k],b[k],f),mix(c[k],e[k],f),g);
 }
 // Air light and transmittance from a height along a direction, reported at each distance.
 // Radiance is multiplied by pi: a white card in full sunlight outside the air has the value 1.
 void march(double h0,V d,const vector<Source> &src,const vector<double> &stops,const std::function<void(int,V,V)> &out)const{
   double r=s.radius+h0,z=d.z,disc=r*r*(z*z-1)+s.radius*s.radius;
   double space=-r*z+std::sqrt(std::max(0.,r*r*(z*z-1)+rTop*rTop));
   double end=z<0&&disc>0?std::min(space,(-r*z-std::sqrt(disc))*1.05+3000):space;
   S L{},T;T.fill(1);double t=0;
   vector<double> phase;vector<S> dust;
   // In twilight the edge of the shadow of the ground crosses the view far away. Long steps would show it as bands.
   bool dusk=false;for(auto &q:src)dusk|=q.dir.z<-.02f&&q.dir.z>-.4f;
   for(auto &q:src){double c=double(d.x)*q.dir.x+double(d.y)*q.dir.y+double(d.z)*q.dir.z;phase.push_back(rayleigh(c));dust.emplace_back();scatter(c,dust.back());}
   for(size_t i=0;i<stops.size();i++){
     double to=std::min(end,stops[i]);
     int n=std::clamp(int((to-t)/(.004*TOP+(dusk?.015:.12)*t))+1,1,dusk?500:60);
     double dt=(to-t)/n;
     for(int q=0;q<n&&dt>0;q++){
       double m=t+dt*(q+.5),rr=std::sqrt(r*r+m*m+2*r*z*m),a,b,c;density(rr-s.radius,a,b,c);
       S J{};
       for(size_t p=0;p<src.size();p++){
         double ms=(r*src[p].dir.z+m*d.dot(src[p].dir))/rr;S v,w;toSpace(rr,ms,v);many(rr-s.radius,ms,w);
         for(int k=0;k<NL;k++)J[k]+=src[p].power*((ray[k]*a*phase[p]+mie[k]*b*dust[p][k])*v[k]+(ray[k]*a+mie[k]*b)*w[k]);
       }
       for(int k=0;k<NL;k++){
         double ex=ray[k]*a+(mie[k]+mieAbs[k])*b+oz[k]*c,e=std::exp(-ex*dt),w=ex>1e-12?(1-e)/ex:dt;
         L[k]+=T[k]*J[k]*w*PI;T[k]*=e;
       }
     }
     t=std::max(t,to);
     out(int(i),rgb(L),filter(T));
   }
 }
 // Direct light on a surface facing the source.
 V beam(double h,V dir,float power,double x=0,double y=0)const{
   double r=s.radius+h;V up=V{float(x/r),float(y/r),1}.unit();S v;
   if(!toSpace(r,dir.dot(up),v))return {};
   return rgb(v)*power;
 }
};
}
