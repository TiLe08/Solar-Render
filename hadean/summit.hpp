// Solar Render. Local coordinates in metres, right, forward, vertical.
#include "../devonian/geometry.hpp"
#include <array>
namespace summit {
using namespace land;
V eyePt;
constexpr int LAVA=11, BOMB=13;
double roughness(double x,double y){
 double a=fb(x*1.65,y*1.98,5);
 return .13*fb(x*.65,y*.67,6)+.072*a+.027*fb(6*x,7*y,5)
  +.013*fb(19*x,22*y,4)+.007*fb(51*x,58*y,3);
}
// Two breaks in the rim, an oblique channel and a source in a low spatter rampart.
double lane(double x,double y){
 double axis=-.235*y+1.9*sin(.21*y-.1)+2.4*sin(.106*y-1.6)+10*bell((y-14)/6.)-4.1*range(50,82,y);
 double a=abs(x-axis+.54*fb(.8*x,.57*y))-(1.4+.84*fb(x*.18,y*.23)+1.45*bell((y-29)/7));
 double b=abs(y-14-.75*sin(x*.72)-.73*fb(x*.64,y*.7))-1.22;
 return min(a+max(0.,14-y),b+max(0.,4-x));
}
double liquid(double x,double y){
 return -2.37+.027*y-.021*x+.038*fb(.88*x,.72*y,5)+.011*fb(4*x,3*y);
}
double rock(double x,double y){
 double q=fb(.17*x,.14*y,6),b=fb(.76*x,.65*y,5);
 double r=roughness(x,y),l=lane(x,y);
 double z=liquid(x,y)+.165+.42*q+.25*b+r*1.35+.44*range(.3,2,l);
 z+=.95*range(1,6,l)*fb(.079*x,.084*y,6);
 z-=.46*range(.24,-.42,l);
 z+=range(33,69,y)*(2.1*fb(x*.075,y*.067,6)+.44*fb(.49*x,.33*y))*range(0,4,l);
 double edge=6.25-.52*x+1.7*q+.51*b;
 double ledge=-.018*y+.31*q+.12*b+r+.24*bell((x+1.8)/1.)+.36*bell((x-3.7)/1.2);
 z=mix(ledge,z,range(edge-1.3,edge+2.7,y));
 // Collapse scar opening onto the cloud deck.
 double drop=range(7.3,15.,y)*range(-.186,-.089,x/max(1.,y)+q*.021);
 z-=drop*(y-7)*.53;
 double dist=hypot((x+24)*1.3,y-85);
 z+=max(0.,5.4-dist*.37+1.28*q+.26*b)*range(0.,3.1,l+max(0.,y-84));
 if(y>83)z-=.45*(y-83)*range(83,101,y);


 return z;
}
double distant(double x,double y){
 double v=fb(.000085*x,.0001*y,6);
 double a=hypot(x+11000,y-36000);
 double c=hypot(x-2600,y-54000);
 double elev=max(-720.-.163*a,-930.-.156*c);
 return elev+680*v+184*ridges(x*.00087,y*.00062)-(x*x+y*y)/12758000.;
}
void terrain(){
 vv.reserve(16500000);tt.reserve(31000000);
 eyePt={0,0,rock(0,0)+1.6};
 gridmesh(2370,2260,[](int i,int j){
   double y=2.2*exp(j*.00206)-1.4,x=(i/1185.-1)*(.49*y+1.95);
   return V{x,y,rock(x,y)};
 },BED);
 gridmesh(840,1300,[](int i,int j){
   double y=11.7+73.3*sq(j/1300.),x=(i/420.-1)*.43*y;
   double z=liquid(x,y)-range(7.3,15,y)*range(-.186,-.089,x/y+fb(.17*x,.14*y,6)*.021)*(y-7)*.53-2.5*range(14,11.7,y)-5*range(1.05,3,lane(x,y));
   return V{x,y,z};
 },LAVA);
 gridmesh(1230,620,[](int i,int j){
   double y=965+j*2.35,x=(i/1230.-.34)*.83*y;
   double r=hypot((x-501)*1.12,y-1650);
   double h=79-.36*r+27*fb(x*.008,y*.006,6)+7*fb(x*.064,y*.055,5)+1.4*fb(x*.31,y*.32);
   return V{x*9,y*9,9*(h-57*range(.199,-.05,x/y))-62};
 },HILL);
 gridmesh(1400,740,[](int i,int j){
   double y=7600+j*101.,x=(i/700.-1)*.48*y;
   return V{x,y,distant(x,y)};
 },HILL);
}
// Fracture blocks. Asymmetric, chipped faces and smooth normals.
void clinker(V o,double r,int k,V color){
 V x=dir(),y=cross(Z,x);
 double w=u(.44,1),h=u(.24,.91),shear=sg()*.48,tilt=sg()*.48;
 double a=u(.31,.78),key=u(0,888);
 unsigned v=vv.size(),t=tt.size();
 int rings=max(4,k/2);
 for(int j=0;j<=rings;j++)for(int i=0;i<k;i++){
  double lat=PI*(j/double(rings)-.5),q=2*PI*i/k;
  auto fac=[=](double s){return copysign(pow(abs(s),a),s);};
  V n={fac(cos(lat)*cos(q)),fac(cos(lat)*sin(q)),fac(sin(lat))};
  double f=1+.32*vol(n*1.48+X*key,4)+.12*vol(n*5.7+Y*key,3)+.038*vol(n*15+Z*key,3);
  V d=x*(n.x+shear*n.z)+y*(n.y*w)+Z*(n.z*h+tilt*n.y);
  add(o+d*(r*f),{},color,STONE);
  if(i==k-1&&j)stitch(k,0);
 }
 smoothNormals(v,t);
}
void clasts(){
 for(int i=0;i<129000;i++){
  double y=3.25+pow(U(),2.54)*82.,x=sg()*.437*y;
  double patch=fb(x*1.23,y*.78,4)+.7*fb(x*4.4,y*3.1,4)+.32*fb(x*16,y*11,3);
  double r=min(.29,.0048*pow(max(1.e-6,U()),-.735))*(.62+.086*y);
  if(i<2200){y=u(6,76);x=sg()*.46*y;r=u(.055,.29)*(1+.018*y);}
  if((patch<-.07&&r<.14)||U()>.57+.38*patch||abs(lane(x,y)+.8)<.9&&y>11.)continue;
  double z=rock(x,y);
  if(z<-4.)continue;
  if(y>32)r=min(r,.39);
  int k=clamp(int(7+1050*r/y),7,106);
  V color=mix(V{.061,.058,.056},V{.102,.085,.073},U()*U())*u(.46,1.44);
  clinker({x,y,z-r*.11},r,k,color);
 }
 // Irregular gas pulses give partial sheets of spatter and fine detached tails.
 // Sample lanes through a short fissure. The vertical speed decreases with time.
 gen.seed(873505);
 for(int jet=0;jet<178;jet++){
  double src=sg(),angle=U()*2*PI,speed=u(1.7,10.8)*(1.-.38*abs(src));
  double lateral=u(.15,2.52),size=u(.45,1.52);
  double spread=u(.04,.31),t0=u(.05,1.93)*speed/9.81;
  V origin={-4.1-.235*84+1.9*sin(.21*84-.1)+2.4*sin(.106*84-1.6)+src*.76,
            83.6+sg()*.63,0};
  origin.z=liquid(origin.x,origin.y);
  for(int j=0;j<138;j++){
   double t=max(.001,t0+sg()*.091);
   double f=j<33?.27:1;
   double v=speed*(1+sg()*spread*f);
   V velocity=xy(angle)*lateral+dir()*(spread*f*2.7)+Z*v;
   V o=origin+velocity*t-Z*(4.905*t*t);
   if(o.z<origin.z-.14)continue;
   V axis=(velocity-Z*(9.81*t)).unit(),a=side(axis),b=cross(axis,a);
   double r=(.0028+.034*pow(U(),5))*size*(j<33?1.54:.81);
   double temp=1450-125*t-78*t/(.47+24*r)-138*pow(U(),3)+38*sg();
   double length=r*(1+1.4*U())+.004*(velocity-Z*(9.81*t)).len();
   int k=r>.028?12:7;
   double shape=U()*712;
   for(int ring=0;ring<=5;ring++)for(int h=0;h<k;h++){
    double az=2*PI*h/k,lat=PI*(ring/5.-.5);
    V n=(a*cos(az)+b*sin(az))*cos(lat)+axis*sin(lat);
    double warp=1+.39*vol(n*1.52+X*shape,3);
    add(o+(n*r+axis*(sin(lat)*(length-r)))*warp,n,{temp,0,0},BOMB);
    if(h==k-1&&ring)stitch(k,0);
   }
  }
 }
}
}
