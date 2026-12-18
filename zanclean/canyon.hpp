// Shared Solar Render numerical primitives and Embree mesh helpers.
// Positions in metres. Renderer x = downstream u, y = -v, z = up.
// Heights relative to a nominal spillway crest, not modern sea level.
#include "../devonian/geometry.hpp"
#include <array>
namespace noto {
using namespace land;
constexpr int FLOOD=20, BASIN=21, SHORE=22;
struct Pt {double a,b;};
vector<Pt> rim,line;
V camera,forward,right,top;
double hfov,camU,camV,ang,pitch,U0,H0,leftBank,rightBank,G;
double lerp(const vector<Pt>& list,double x){
 if(x<=list.front().a)return list.front().b;
 for(unsigned i=1;i<list.size();i++)if(x<=list[i].a)
  return mix(list[i-1].b,list[i].b,(x-list[i-1].a)/(list[i].a-list[i-1].a));
 return list.back().b;
}
double crest(double v){
 for(unsigned i=5;i<rim.size();i++)if(v<=rim[i].b)
  return mix(rim[i-1].a,rim[i].a,(v-rim[i-1].b)/(rim[i].b-rim[i-1].b));
 return rim.back().a;
}
double lip(double v){
 return crest(v)+27*fb(v*.004,15,6)+7*fb(v*.031,27,5);
}
// Nearest distance to the digitized upper canyon perimeter. A negative value
// denotes the exposed plateau. Continue the outer walls beyond the last pick.
double depthInPlan(double u,double v){
 double d2=1e20,sign=1.;
 for(int i=1;i<int(rim.size());i++){
  auto p=rim[i-1],q=rim[i];double x=q.a-p.a,y=q.b-p.b;
  double a=u-p.a,b=v-p.b;
  double w=clamp((a*x+b*y)/(x*x+y*y),i==1?-30.:0.,i+1==int(rim.size())?30.:1.);
  double r=sq(a-w*x)+sq(b-w*y);
  if(r<d2){d2=r;sign=a*y-b*x>0?1:-1;}
 }
 return sign*sqrt(d2);
}
double margin(double v){return min(v-leftBank,rightBank-v);}
double rock(double u,double v){
 double r=hypot(u-camU,v-camV);
 double shore=depthInPlan(u,v);
 // Resolve a small jut of carbonate at the measurement station.
 double d=shore+range(10,700,r)*(62*fb(u*.003,v*.003,6)+19*fb(u*.024,v*.027,6));
 double a=margin(v);
 double x=u-lip(v);
 double channel=range(-720,48,a);
 double onFace=range(-560,10,a);
 double wrinkle=fb(u*.005,v*.005,6);
 double rough=fb(u*.034,v*.031,6);
 double distant=range(5500,14700,r);
 double axis=.23*(lerp(line,0)-lerp(line,min(0.,x)));
 double plate=121-.018*u+33*wrinkle+11*rough+49*fb(u*.00065,v*.00065,6);
 double extra=(109+144*ridges(u*.00051,v*.00051)+198*fb(u*.00031,v*.00025,8))*distant;
 double lipheight=mix(plate,axis+9*wrinkle+5*rough,channel)+extra;
 // Stranded carbonate ribs disrupt flow along both banks. Their widths
 // are scenario parameters, unconstrained by the map below survey scale.
 double rib=61*bell((v+909+46*wrinkle)/64)+35*bell((v+748+51*rough)/28)
          +32*bell((v-1560+70*wrinkle)/113)+37*bell((v-2431+29*rough)/92);
 lipheight += rib*range(-920,-6,x);
 // CIR-07 shape, normalized to the published gross head relief. The rim
 // distance sets the sides. The WSW–ENE section sets the center profile.
 double dist=mix(d,x,onFace);
 // Differential weathering and metre-to-decametre benches.
 double layer=fb(u*.00064,v*.00083,6);
 dist+=range(-42,112,dist)*(34*wrinkle+19*rough+12*layer);
 
 double basal=lerp(line,0)-lerp(line,430);
 double relief=(lerp(line,0)-lerp(line,clamp(dist,0.,430.)))/basal;
 double floor=-700-(lerp(line,max(430.,u))-lerp(line,430))+18*wrinkle+12*rough;
 double z=mix(lipheight,floor,relief);
 double terraces=sin(z*.118+wrinkle*3)+.55*sin(z*.44+rough*3.1);
 z+=relief*(1-relief)*(73*rough+26*terraces);
 // Local metric-scale rim anchors, preserving the surveyed station.
 double edge=shore+.28*fb(.48*u,.35*v)+.06*fb(u*2.7,v*2.7);
 // Jointed slab edges worn into ledges. Keep debris on supported ground.
 double fracture=abs(fb(u*.73,v*.57,6)+.09*fb(11*u,7*v));
 double ledge=range(.034,.009,fracture)*.068+.08*range(.09,-.07,fb(u*1.2,v*.63));
 double near=135+ .039*edge+.21*fb(u*.83,v*.7,6)+.089*fb(u*3.7,v*3.7,5)
    +.027*fb(u*23,v*22,4)-ledge-max(0.,edge)*(.88+.21*fb(u*.31,v*.31))-.46*range(.05,.13,edge)-1.12*range(.57,.98,edge);
 z=mix(near,z,range(8,46,r));
 return z-r*r/12742000;
}
double headSpeed(double v){
 double m=range(0,480,margin(v));
 double edge=(1-m)*(.19+.15*noise(v*.013,16));
 return U0*(1+.096*fb(v*.004,62,4)+.031*fb(v*.042,17,5)-edge);
}
double slot(double v){
 return 1-std::max({bell((v+909)/64.),.99*bell((v+748)/28.),.93*bell((v-1560)/113.),.96*bell((v-2431)/92.)});
}
double thickness(double v){
 return H0*range(0,212,margin(v))*slot(v)*(1+.36*fb(v*.008,75,5)+.19*fb(v*.056,8,4));
}
double surfaceBase(double v){
 return 1.2+thickness(v)+5*fb(v*.003,180,4);
}
double plunge(double v,double t){
 double speed=headSpeed(v);
 return surfaceBase(v)-.056*speed*t-.5*G*t*t;
}
double pool(double u,double v){
 return -624-.044*u+3*fb(v*.015,u*.006,5);
}
double fallTime(double v){
 double s=headSpeed(v),a=.012*s,b=surfaceBase(v)+624+.044*lip(v);
 return (sqrt(a*a+2*G*b)-a)/G;
}
double impact(double v){return lip(v)+headSpeed(v)*fallTime(v);}
double water(double u,double v){
 double du=u-lip(v),t=du/headSpeed(v);
 double z=t>0?plunge(v,t):surfaceBase(v)+.23*(lerp(line,0)-lerp(line,du));
 double r=fb(v*.034,du*.009,6);
 return z+(4.5+14*range(30,420,du))*(r+.32*fb(v*.19,du*.038,5));
}
void landform(){
 // Concentric rings give sub-centimetre spacing near the foreground and
 // metre-scale sampling at the rim. Radial seams coincide.
 gridmesh(6320,1120,[](int i,int j){
   double q=2*PI*i/6320.;
   double r=1.12*(exp(j*.00928)-1);
   double x=camU+r*cos(q),v=camV+r*sin(q);
   return V{x,-v,rock(x,v)};
 },SHORE);
}
bool wet(double v,double x){
 double breakup=fb(v*.047,x*.0088,4);
 return (slot(v)+.16*breakup>=.294 || x<=-460+135*breakup)
     && margin(v)>=39+88*breakup+8*range(10,420,x);
}
void cascade(){
 unsigned start=tt.size();
 double profileWidth=rightBank-leftBank;
 gridmesh(2870,784,[=](int i,int j){
   double v=leftBank+profileWidth*(i/2870.);
   double d=j<390?-4650*pow((390-j)/390.,1.8):(j-390)*1.99;
   double u=lip(v)+d;
   double z=water(u,v);
   return V{u,-v,z};
 },FLOOD);
 // Remove dewatered spans instead of stretching a sheet through rock.
 size_t out=start;
 for(unsigned i=start;i<tt.size();i++){
    auto t=tt[i];V p=vv[t.a].p;
    double v=-p.y,x=p.x-lip(v);
    if(!wet(v,x))continue;
    tt[out++]=t;
 }
 tt.resize(out);
 gridmesh(1250,763,[](int i,int j){
   double v=-2490+i*6.92,u=-895+j*10.4;
   return V{u,-v,pool(u,v)+9*fb(.024*u,.021*v,6)+4*fb(.07*u,.11*v,5)};
 },BASIN);
}
V limestone(double f){
 return mix(V{.092,.074,.054},V{.51,.425,.322},f);
}
void clasts(){
 for(int i=0;i<106000;i++){
  double r=.8+11*pow(U(),1.53);
  V d=xy(PI*1.5-ang+sg()*1.14);
  V p=camera+d*r;
  double v=-p.y,x=p.x;
  if(depthInPlan(x,v)>.28)continue;
  double patch=fb(x*1.4,v*1.4,5)+.34*fb(x*6,v*6,5);
  if(patch<-.24||U()>.52+patch)continue;
  double k=min(.31,.0066*pow(.0007+U(),-.71))*min(1.,r*.51);
  double b=k*u(.44,1),h=k*u(.24,.7);
  p.z=rock(x,v)+h*u(-.45,.29);
  pebble(p,xy(.52*sg()+fb(x,v)),k,b,h,limestone(u(.07,.97)),clamp(int(8+625*k/r),8,72));
 }
}
}
