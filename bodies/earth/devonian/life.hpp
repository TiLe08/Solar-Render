#include "geometry.hpp"
namespace land {
V herb(){return mix(V{.028,.064,.019},V{.147,.22,.069},U())*u(.68,1.3);}
V straw(){return mix(V{.053,.03,.013},V{.31,.185,.067},U());}
void proto(double x,double y,double h,double r,int arms,double lean=0){
 V o{x,y,bed(x,y)-.12},bend=dir()*(h*u(.034,.079)),c=mix(V{.083,.049,.029},V{.215,.173,.124},U());
 double a=6*U(),w=U()*135;
 auto path=[=](double t){return o+Z*(h*t)+bend*(t*t)+X*(lean*t+r*.26*sin(5*t+a))+Y*(.3*r*sin(6*t));};
 int k=y<24?99:36,n=y<24?380:100;
 double flutes=u(.06,.157);
 unsigned start=vv.size(),first=tt.size();
 for(int j=0;j<=n;j++){
  double t=double(j)/n;
  double taper=(1-.4*t-.34*pow(t,4)+.57*exp(-14*t))*(sqrt(max(.0001,1-pow(range(.952,1,t),2))));
  V p=path(t);
  for(int i=0;i<k;i++){
   double q=2*PI*i/k;V e=xy(q);
   double f=1+flutes*(.64*cos(5*q+3*t)+.31*cos(9*q-2*t)+.49*cos(3*q+t))+ .157*vol(e*2+Z*(t*6+w),4)+.064*vol(e*9+Z*(t*15+w),3)+.019*vol(e*22+Z*(t*37+w),3);
   add(p+e*(r*taper*f),{},c*(.86+.25*t),AXIS);
  }
  if(j)stitch(k,0);
 }
 smoothNormals(start,first);
 for(int j=0;j<arms;j++){
  double t=.979-int(j/2)*u(.075,.098)-.022*(j%2),l=u(.73,1.198)*min(1.,h/5.6);
  V d=xy(a+(j%2)*PI+(j/2)*2.1+sg()*.35),p=path(t);
  double angle=u(.21,.455),b=min(.05,r*u(.15,.26));
  V f=side(d);
  // Sweep one closed profile along the entire branch to avoid joint cracks.
  unsigned v0=vv.size(),t0=tt.size();
  for(int m=0;m<=64;m++){
   double v=m/64.;V q=path(t)+Z*(l*v*cos(angle))+d*(sin(angle)*l*v*(1.59-.61*v)+.033*l*sin(9*v)*sin(j*26.))+f*(l*.054*sin(5*v+a)-l*.054*sin(a));
   double r0=b*(1-.39*v)*(sqrt(max(.0001,1-pow(v,33))));
   for(int k=0;k<19;k++){
    V e=xy(k*2*PI/19);
    add(q+e*(r0*(1+.11*vol(q*14+e*1.6))),{},c,AXIS);
   }
   if(m)stitch(19,0);
  }
  smoothNormals(v0,t0);
 }
}
// A rachis with lateral systems of narrow, divided branchlets. No blades.
void spray(V p,V d,double l,double w,V col,int count,double droop){
 V x=side(d),z=cross(d,x);
 double angle=U()*PI;V B=x*cos(angle)+z*sin(angle),A=cross(d,B);
 V root=p;
 for(int i=1;i<=count;i++){
   double t=double(i)/count;
   V end=root+d*(l*t)+Z*(l*t*(1-t)*droop)+A*(sin(t*3)*l*.06);
   twig(p,end,w*(1.08-t+.9/count),w*(1.08-t),col,STEM);
   for(int j:{-1,1}){
    double span=l*u(.16,.27)*pow(sin(PI*.96*t),.55);
    V a=(B*j+A*(sg()*.6)+d*u(.3,.95)+Z*(.27-.37*t)).unit();
    V tip=p+a*span;
    twig(p,tip,w*.52,w*.16,col);
    for(int m=0;m<6;m++){
     V start=mix(p,tip,.28+m*.122),e=(a*.64+A*((m%2?1:-1)*.84)+Z*.35).unit();
     twig(start,start+e*(span*u(.21,.455)),w*.36,w*.09,col*u(.86,1.2));
    }
   }
   p=end;
 }
}
void crown(double x,double y,double h){
 V p{x,y,bed(x,y)-.15},c=straw(),a=dir()*(h*.042);
 double r=h*.025;
 for(int j=0;j<15;j++){
   double t=(j+1.)/15;V q={x,y,bed(x,y)-.15+h*t};q=q+a*(sin(t*3)+t);
   auto width=[=](double t){return r*(1-.54*t+.85*exp(-18*t));};
   tube(p,q,width(t-1./15),width(t),c*.77,WOOD,16);p=q;
 }
 V color=herb()*.72;
 for(int j=0;j<19;j++){
  double t=(j+U())/19;
  V d=xy(j*2.4+sg()*.3),e=(d*(.94-t*.7)+Z*(t*1.35-.26)).unit();
  spray(p-Z*(.123*h*(1-t)),e,h*u(.20,.327),.0056*h,color*u(.7,1.14),y>110?6:11,.7);
 }
}
void spire(V o,double l,V v,V c,int n){
 V p=o,b=dir()*u(.03,.24);
 double w=.022*l,a=6*U();
 bool fertile=U()<.14;
 for(int i=1;i<=n;i++){
  double t=double(i)/n;
  V q=o+v*(t*l)+Z*(t*t*l*.31)+b*(l*sin(t*3));
  tube(p,q,w*(1.07-.7*t),w*(1-.7*t),c*.79,STEM,5);
  V d=(q-p).unit(),x=side(d),y=cross(x,d);
  for(int j=0;j<5;j++){
   double z=a+2.4*(i*5+j),s=l*u(.085,.15)*(.72+.4*sin(3*t))*(1-.59*pow(t,6));
   V start=mix(p,q,j/5.),e=(x*cos(z)+y*sin(z))*(.96-.47*t)+d*(.18+t*.74+sg()*.17);
   V color=(fertile&&t>.84?straw():c)*(.61+t*.57)*u(.7,1.21);
   // Curving, narrow, keeled microphyll with a central fold.
   V lateral=cross(e,d).unit(),normal=cross(lateral,e).unit();
   double curl=sin(z*15.3+t*18);
   color=color*V{.75,.85,.77};
   int segments=o.y<9?5:3;
   for(int k=0;k<=segments;k++){
    double a=double(k)/segments;
    V center=start+e*(s*a)+d*(s*(.53*a*a-.18*a))+lateral*(s*.124*curl*sin(3*a));
    double half=w*(.24+.22*sin(PI*a))*(1-pow(a,2.4));
    for(int m=-1;m<=1;m++){
     V nn=(normal+lateral*(m*.47+curl*a*.5)-e*(a*.3)).unit();
     unsigned id=add(center+lateral*(half*m)-normal*(half*.31*abs(m)),nn,color*(.62+.53*a),LEAF);
     if(k&&m>-1)quad(id-4,id-3,id,id-1);
    }
   }
  }
  p=q;
 }
}
void life(){
 proto(-4.85,17.4,5.44,.362,6,.22);
 proto(-5.96,16.9,3.8,.268,0,-.18);
 proto(-4.15,19.5,2.38,.21,1,.04);
 proto(-2.8,29,6.45,.38,4,-.54);
 proto(-1.3,34,4.7,.28,0);
 proto(-3.9,36,3.9,.26,0);
 proto(1.63,23.5,2.29,.21,0,-.23);
 proto(5.37,12.55,3.69,.314,0,-.18);
 proto(5.95,13.35,2.16,.181,0);
 proto(7.7,23.5,5.26,.289,5,.25);
 proto(7.81,31.9,6.54,.414,0);
 for(int i=0;i<54;i++){
  double y=u(36,147),x=sg()*.55*y;
  if(bed(x,y)<.19||abs(x/y-.17)<.063)continue;
  proto(x,y,u(1.63,7.92),u(.12,.43),int(U()*7),sg()*.49);
 }
 for(int i=0;i<223;i++){
  double y=u(58,173),x=sg()*.6*y;
  if(abs(x/y-.17)<.073||bed(x,y)<.17||fb(x*.104,y*.083)<-.06)continue;
  crown(x,y,u(4,9.3));
 }
 for(int i=0;i<4200;i++){
  double y=4.2+pow(U(),.82)*118,x=sg()*.57*y;
  if(x/y>.096&&x/y<.24&&y>35)continue;
  double h=bed(x,y);
  if(h<.13||fb(x*.36,y*.31)<-.22)continue;
  double r=u(.26,1.09)*min(1.,y*.08);V c=herb();
  V o{x,y,h-.05};
  for(int j=0;j<6;j++){
   V d=(dir()*U()+Z*u(.51,1.13)).unit();V p=o+d*(r*u(.4,.96));
   tube(o,p,.011*r,.0028*r,c*.71,STEM,7);
   if(y<34)spray(p,d,r*u(.25,.68),r*.009,c*u(.82,1.36),6,.57);
   else for(int k=0;k<8;k++)twig(mix(o,p,u(.58,1)),p+dir()*(.32*r*U())+Z*(r*sg()*.27),.02*r,.004*r,c);
  }
 }
 for(int i=0;i<1670;i++){
  double y=u(3.35,15),x=sg()*.56*y,h=bed(x,y);
  if(h<.10||fb(x*1.7,y*1.3)+fb(x*.62,y*.58)<.08)continue;
  V c=herb(),o{x,y,h-.021};double l=u(.065,.394);
  for(int j=0;j<6;j++){
   V d=(dir()*u(.12,.94)+Z*u(.17,1.16)).unit();
   spire(o,l*u(.42,1.08),d,c*u(.67,1.13),y<8?15:8);
  }
 }
 for(int i=0;i<4900;i++){
  double y=u(3.6,15),x=sg()*.56*y,h=bed(x,y);
  if(h<.013||fb(x*.87,y*.53)<-.05)continue;
  V p{x,y,h+.004},d=xy(.5+sg()*1.35);double l=.03+pow(U(),4)*.85,r=l*u(.009,.051);
  V c=straw();
  for(int j=1;j<=6;j++){
   V q=V{x,y,0}+d*(l*j/6.);q.z=bed(q.x,q.y)+r*.45;
   // Small tapered, overlapping pieces avoid the look of milled rods.
   V step=(q-p).unit();
   tube(p-step*(r*.54),q+step*(r*.56),r*.52,r*.421,c*.67,DRY,11);
   if(j==1)tube(p-step*(r*.54),p-step*(r*1.91),r*.52,.00002,c*.58,DRY,11);
   if(j==6)tube(q+step*(r*.55),q+step*(r*2.9),r*.42,.00002,c*.83,DRY,11);
   r*=.855;
   if(U()<.19)twig(q,q+(d+dir())*(l*.12)+Z*(.07*l),r*.29,r*.045,c*.78,DRY);
   p=q;
  }
 }
}
}
