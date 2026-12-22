#pragma once
// Earth as a whole globe seen from space: air, sea, land and measured clouds.
// Light travels through a round shell of molecules (scale height 8 km), dust and salt (1.2 km) and
// an ozone layer at 22 km. All results are brightness relative to a white sheet facing the Sun.
#include <vector>
namespace globe{
struct Clouds{ // Two bands on even latitude and longitude: cover, and height of the tops as a share of 12 km.
 int w=0,h=0;std::vector<float> a;
 void at(double u,double v,double &cover,double &top)const{
   double x=u*w-.5,y=clamp(v*h-.5,0.,h-1.);int i=int(floor(x)),j=int(y);double f=x-i,g=y-j;cover=top=0;
   for(int q=0;q<4;q++){
     int I=((i+(q&1))%w+w)%w,J=min(j+(q>>1),h-1);double k=(q&1?f:1-f)*(q>>1?g:1-g);
     const float *c=&a[(size_t(J)*w+I)*2];cover+=k*c[0];top+=k*c[1];
   }
 }
} clouds;
const V MOLECULES{.0638,.0973,.193},OZONE{.037,.027,.004};
const double DUST=.07,RADIUS=6371,CEILING=70;
inline V fade(V tau){return {exp(-tau.x),exp(-tau.y),exp(-tau.z)};}
// Air mass along a slant path through a curved exponential layer (after Schueler 2012). x is radius over scale height.
inline double mass(double x,double c){
 double m=sqrt(1.5707963*x);
 if(c>=0)return m/((m-1)*c+1);
 double s=sqrt(max(0.,1-c*c));return min(1e6,2*m*sqrt(s)*exp(min(60.,x*(1-s)))-m/((m-1)*-c+1));
}
// Share of sunlight that arrives at a height (km) where the Sun has cosine c from the zenith.
inline V sunlight(double height,double c){
 double r=RADIUS+height;
 if(c<0&&r*sqrt(1-c*c)<RADIUS)return {};
 double m=exp(-height/8)*mass(r/8,c),d=DUST*exp(-height/1.2)*mass(r/1.2,c);
 double o=height<22?1/sqrt(max(.004,1-sq(r/(RADIUS+22))*(1-c*c))):c<0?2/sqrt(max(.004,1-sq(r/(RADIUS+22))*(1-c*c))):0;
 return fade(MOLECULES*m+white*d+OZONE*o);
}
struct Air{V high,low,through,rest;}; // Light and clearness above and below the cloud tops.
// From o along d, in km from the center of a round Earth, to distance end.
inline Air air(V o,V d,V sun,double begin,double end,double tops){
 Air a{{},{},white,white};const int steps=28;double ca=d.dot(sun);
 double ray=.75*(1+ca*ca),g=.72,mie=(1-g*g)/pow(1+g*g-2*g*ca,1.5);
 for(int i=0;i<steps;i++){
   double t=begin+(end-begin)*(i+.5)/steps,step=(end-begin)/steps;V p=o+d*t;double r=p.len(),h=max(0.,r-RADIUS);
   V tau=MOLECULES*(exp(-h/8)/8*step),dust=white*(DUST*exp(-h/1.2)/1.2*step);
   // Light scattered more than once brightens blue air by about a third.
   V in=sunlight(h,p.dot(sun)/r)*((tau*V{1.12,1.18,1.34})*(ray/4)+dust*(.93*mie/4));
   bool above=h>=tops;V &clear=above?a.through:a.rest;
   (above?a.high:a.low)=(above?a.high:a.low)+clear*in;clear=clear*fade(tau+dust);
 }
 return a;
}
// Color of the globe where the ray meets it, or of the air beside it. p is the point on the ellipsoid scaled
// to a ball of one radius, n its normal, land the map color there. behind is what stands behind the air.
inline V shade(V eye,V d,V sun,V pole,V prime,V ninety,bool hit,double t,V land,V behind){
 V mid=eye+d*(-eye.dot(d));double shell=RADIUS+CEILING,half=sqrt(max(0.,shell*shell-mid.dot(mid))),center=-eye.dot(d);
 if(!hit){
   if(half<=0)return behind;
   Air a=air(eye,d,sun,center-half,center+half,-1);
   return behind*a.through+a.high;
 }
 V p=eye+d*t,n=p.unit();double mu0=n.dot(sun),mu=max(.02,-n.dot(d));
 auto look=[&](V q,double &c,double &h){clouds.at(atan2(q.dot(ninety),q.dot(prime))/(2*PI)+.5,.5-asin(clamp(q.dot(pole),-1.,1.))/PI,c,h);};
 double cover=0,top=0;if(clouds.w)look(n,cover,top);
 double height=1+10*top*smooth(cover*3);
 Air a=air(eye,d,sun,center-half,t,height);
 // Water is almost black. The map shows the sea floor there, which nobody sees from space.
 double sea=smooth((land.z-1.2*max(land.x,land.y*.95))/(.25*land.z+.0004));
 V ground=mix(land,V{.010,.020,.036},sea);
 double lit=max(0.,mu0);V straight=sunlight(0,mu0)*lit;
 // Skylight on the ground: half of what the air scatters out of the beam.
 V dome=(white-fade(MOLECULES*(1/max(.06,lit+.03))))*(.5*lit+.012*smooth((mu0+.1)*8));
 double shadow=0;
 if(clouds.w&&mu0>0&&mu0<.7){ // Tall clouds shade what lies behind them.
   V side=(sun-n*mu0).unit();
   for(double s:{12.,30.,60.,110.}){double c,h;look((n+side*(s/RADIUS)).unit(),c,h);
     shadow=max(shadow,c*smooth(((1+10*h*smooth(c*3))-height*smooth(cover*3)-s*mu0/sqrt(1-mu0*mu0))/3+.2));}
 }
 V below=ground*(straight*(1-.75*shadow)+dome);
 if(sea>0&&mu0>0){ // Glitter of the Sun on waves, Cox and Munk 1954 for a wind of 7 m/s.
   V half=(sun-d).unit();double b=max(.05,half.dot(n)),w=.039*(1+.55*vol(n*17,4)),f=.02+.98*pow(1-sat(half.dot(sun)),5);
   below=below+straight*(sea*(1-shadow)*f*exp(-(1/(b*b)-1)/w)/(w*4*mu*max(.03,mu0)*b*b*b*b));
 }
 V sunny=sunlight(height,mu0)*lit;
 // Thick clouds spread light almost evenly, a little more toward low angles.
 double even=.80*cover*(.88+.24*(1-mu)*(1-.5*lit));
 V white_top=(sunny*(1-.6*shadow)+dome*.8)*even;
 double open=sq(1-.96*cover);
 return a.high+a.through*(white_top+(a.low+a.rest*below)*open);
}
}
