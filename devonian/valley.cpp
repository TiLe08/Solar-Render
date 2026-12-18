#include "scatter.hpp"
namespace land {
V lunar,apparent,light,pole,subearth,origin;
double radius,flatten;
V air(V d){
 double h=max(0.,d.z);
 double t=range(0,.35,pow(h,.87));
 V c=mix(V{.714,.469,.358},V{.071,.153,.296},pow(t,.77));
 c=c+V{.17,.063,.029}*bell((h-.08)/.046);
 return c;
}
V clouds(V d,V c){
 double h=d.z;
 if(h<.064)return c;
 double x=d.x/(h+.026),y=d.y/(h+.026);
 double warp=fb(.73*x,.52*y);
 double thin=fb(x*1.3+6,y*6.1+warp,7)+.36*fb(x*4.6,y*19,5);
 c=mix(c,V{1.2,.73,.604},range(-.17,.77,thin)*range(.064,.207,h)*.43);
 x=1.27*x+.47*warp;y=1.24*y+.2*warp;
 double main=fb(x*.415,y*.57,6)+.19*warp;
 double b=fb(x*2+4,y*4+8,7);
 double a=main+.34*fb(x*2.7+.51*b,y*4.1+.61*b,7)+.24*b+.16*fb(x*8.6,y*21,6);
 double den=range(-.045,.39,a)*range(.085,.18,h);
 double shadow=fb(x*.415-.147,y*.57-.31,6)+.23*b;
 V cloud=mix(V{1.64,.846,.492},V{.162,.19,.276},range(-.06,.56,a*.52+shadow*.59+.55*b));
 return mix(c,cloud,den*.945);
}
V skydome(V d){
 V c=clouds(d,air(d));
 if((d-apparent).len()>radius*1.08)return c;
 V right=V{lunar.y,-lunar.x,0}.unit(),up=cross(right,lunar);
 double x=d.dot(right)/radius,y=d.dot(cross(right,apparent))/(radius*flatten);
 double z=1-x*x-y*y;
 if(z<=0)return c;
 V n=right*x+up*y-lunar*sqrt(z);
 double mu=n.dot(light);if(mu<=0)return c;
 V east=cross(pole,subearth).unit(),front=cross(east,pole);
 double lat=asin(n.dot(pole))/rad,lon=atan2(n.dot(east),n.dot(front))/rad;
 double f=fb(x*13,y*13,5);
 auto mare=[=](double a,double b,double w,double h){return range(1.22,.72,sq((lon-a)/w)+sq((lat-b)/h)+.51*f);};
 double m=max({mare(-17,33,22,18),mare(-52,17,20,29),mare(-28,5,16,12),mare(-17,-21,14,12),mare(-40,-24,8,7),mare(18,28,12,11),mare(31,8,14,12),mare(58,17,11,8),mare(52,-5,11,15),mare(35,-16,7,6),mare(-6,56,41,4)});
 double v=(1-.49*m)*(.97+.24*f)*2*mu/(mu+sqrt(z));
 double A=1/(d.z+.50572*pow(asin(d.z)/rad+6.07995,-1.6364));
 return c+V{exp(-.069*A),.9*exp(-.113*A),.804*exp(-.209*A)}*(4.5*v);
}
thread_local unsigned state;
double rand01(){state=hash32(state+1787);return state*2.3283064365386963e-10;}
V diffuse(V n){
 double t=rand01(),a=rand01()*PI*2;V x=side(n);
 return (x*cos(a)+cross(x,n)*sin(a))*sqrt(t)+n*sqrt(1-t);
}
double grain(V p){return vol(p*108,4)+.44*vol(p*678,3);}
V shade(V d,Hit &hit,V start,int ao){
 double t=hit.ray.far;
 V p=start+d*t;
 auto face=tt[hit.prim];auto &a=vv[face.a],&b=vv[face.b],&c=vv[face.c];
 V n=(V(a.n)*(1-hit.u-hit.v)+V(b.n)*hit.u+V(c.n)*hit.v).unit();
 V flat=V{hit.nx,hit.ny,hit.nz}.unit();
 if(flat.dot(d)>0)flat=flat*(-1);
 if(n.dot(flat)<0)n=n*(-1);
 V col=a.c;double x=p.x,y=p.y,z=p.z,wet=0,glint=.0;
 int kind=a.kind;
 if(kind==HILL){
  double q=fb(x*.003,y*.003,7)+.51*fb(x*.024,z*.036,5);
  double rock=range(.57,.87,1-n.z+.6*q);
  col=mix(V{.099,.089,.059},V{.187,.147,.129},rock)*(.87+q*.5);
  n=(n+V{fb(x*.053,z*.064),fb(y*.052,z*.035),q}*.39).unit();
 }else if(kind==BED||kind==STONE||kind==AXIS||kind==DRY||kind==WOOD){
  double g=grain(p);
  double broad=vol(p*3,5),l=vol(p*19,4);
  wet=range(.244,.019,z+.035*l+.03*broad);
  if(kind==BED){
    double mask=fb(x*.92,y*.81,5)+.57*broad+.45*l+.17*g;
    double mat=range(.32,.68,mask)*range(.11,.29,z);
    double s=fb(x*3.6,y*6.2+mask,6);
    col=mix(V{.088,.054,.037},V{.323,.236,.153},range(-.55,.65,s+.45*l+.18*g));
    col=mix(col,V{.075,.114,.021}*(1+.68*g),mat);
    col=col*(.92+.32*broad+.36*l+.46*g);
    glint=.035+.48*wet;
  }else if(kind==AXIS){
    double warp=vol(p*5,4);
    double wr=sin(528*z+warp*28+vol(p*41,3)*4.3);
    double fibers=fb((x+.7*y)*79+warp*1.7,z*9,4);
    col=mix(col,V{.077,.083,.039},range(.26,.66,broad+.4*l+.19*g)*.82);
    col=col*(.77+.42*broad+.36*l+.33*g+.39*fibers+.076*wr);
    n=(n+Z*(.14*wr+.32*l)).unit();
  }else{
    col=col*(.89+.39*l+.36*g+.36*broad);
    if(kind==WOOD)col=col*(.77+.34*fb((x+.7*y)*43,z*3)+.16*sin(z*30+l*2));
    double v=abs(vol(p*9,4)+.16*g+.18*sin(50*z+16*x));
    col=mix(col,V{.47,.412,.32},range(.042,0,v)*.124);
    glint=.044+.29*wet;
  }
  col=col*(1-.5*wet);
  n=(n+V{g,grain(p+X*3),grain(p+Y*3)}*(kind==BED?.405:.235)).unit();
 }
 bool leaf=kind==LEAF||kind==STEM;
 if(leaf)col=col*(.87+.28*vol(p*15,3)+.24*vol(p*133,3));
 col={max(.001,col.x),max(.001,col.y),max(.001,col.z)};
 double vis=0;
 double eps=max(.000135,t*.000001);
 V o=p+flat*eps;
 int count=t>250?1:ao;
 for(int i=0;i<count;i++){
  V e=diffuse(n);
  vis+=(e.dot(flat)<0||blocked(o,e,t>250?390:.73,eps))?0.:1.;
 }
 vis/=count;
 double ambient=(.12+.88*vis)*(.61+.39*n.z);
 if(leaf)ambient=.19+.49*vis+.12*n.z;
 V sky=V{.539,.742,.98}*ambient;
 double theta=rand01()*PI*2,rr=sqrt(rand01())*.00465;
 V s=(sun+(X*cos(theta)+Z*sin(theta))*rr).unit();
 double cosine=n.dot(s);
 double lit=(leaf?.157+.76*abs(cosine):max(0.,cosine));
 double shadow=(lit>0&&!blocked(o,s,t>350?30000:255,eps))?1.:0.;
 double beam=(.47+1.82*range(-.28,.25,fb(x*.042+44,y*.039,5)))*range(-.42,.84,z+.32*fb(x*.39,y*.31));
 V sunlight=V{1.72,.802,.372}*(shadow*beam);
 V color=col*(sky+sunlight*lit);
 if(glint>0){
   V r=d-n*(2*n.dot(d));
   color=color+air(r)*(glint*(.08+.91*pow(1-sat(-n.dot(d)),4))*vis);
 }
 double haze=1-exp(-t*.000079-.281*(1-exp(-.012*t)));
 V mist=mix(V{.238,.305,.39},V{.61,.424,.412},range(8000,31000,t));
 if(kind==HILL){
   double band=fb(x*.00044,y*.0009,5);
   color=color*(.47+.47*range(-.05,.44,band));
   haze=1-exp(-t*.000089-.21*exp(-max(0.,z)/235));
 }
 return mix(color,mist,haze);
}
V traceRay(V p,V d,int ao){
 Hit hit{};hit.geom=~0u;hit.ray=ray(p,d);
 rtcIntersect1(sc,&hit,nullptr);
 if(hit.geom==~0u)return skydome(d);
 return shade(d,hit,p,ao);
}
V cameraRay(V d){
 Hit h{};h.geom=~0u;h.ray=ray(origin,d);rtcIntersect1(sc,&h,nullptr);
 double tw=-origin.z/d.z;
 if(tw>0&&tw<h.ray.far&&tw<154){
  V p=origin+d*tw;double x=p.x,y=p.y;
  double q=fb(4*x,13*y,5);
  V n=V{.024*fb(x*12+q,y*19,5),.041*fb(9*x+q,y*39,5)+.021*q,1}.unit();
  V refl=traceRay(p+Z*.0003,(d-n*(2*n.dot(d))).unit(),2);
  double f=.0204+.9796*pow(1-sat(-n.dot(d)),5);
  V r=d*.75-n*(sqrt(1-.5625*(1-sq(n.dot(d))))+.75*n.dot(d));
  Hit water{};water.geom=~0u;water.ray=ray(p,r);rtcIntersect1(sc,&water,nullptr);
  V sediment{.046,.058,.041};
  if(water.geom!=~0u)sediment=mix(sediment,shade(r,water,p,2)*V{.81,.944,.865},exp(-water.ray.far*4.5));
  return mix(sediment,refl,f);
 }
 return h.geom==~0u?skydome(d):shade(d,h,origin,4);
}
int run(const char* out){
 W=readnum();H=readnum();spp=readnum();
 double pitch=readnum(),hfov=readnum();
 sun=readv();lunar=readv();apparent=readv();light=readv();pole=readv();subearth=readv();
 radius=readnum()*rad*.5;flatten=readnum();
 seed=0;for(int i=0;i<1024*1024;i++)lut[i]=2*rnd(i)-1;
 origin={0,0,bed(0,0)+1.6};
 vv.reserve(29000000);tt.reserve(34000000);
 ground();gravel();life();floodplain();build();animals();rtcReleaseScene(sc);build();
 // Sample the lower limb in altitude and probe the terrain on that same bearing.
 double elev=asin(apparent.z)/rad,az=atan2(apparent.x,apparent.y)/rad;
 double gap=100;
 for(int k=-64;k<=64;k++){
  double q=k/64.,bearing=az+q*radius/rad/cos(rad*elev);
  double limb=elev-sqrt(max(0.,1-q*q))*radius/rad*flatten;
  for(double e=limb+.12;e>=limb-1.;e-=.002){
    if(blocked(origin,direction(bearing,e),50000)){gap=min(gap,limb-e);break;}
  }
 }
 fprintf(stderr,"lower limb gap %.4f deg\n",gap);
 printf("%.6f\n",gap);
 V forward=direction(0,pitch),up=direction(0,pitch+90);
 px=2*tan(hfov*rad*.5)/W;
 vector<F> image(W*H,F({}));
 #pragma omp parallel for schedule(dynamic,2)
 for(int j=0;j<H;j++){
  for(int i=0;i<W;i++){
   V color{};state=hash32(j*W+i);
   double a=rand01(),b=rand01();
   for(int k=0;k<spp;k++){
    double u=spp==1?.5:fmod(a+(k+.5)/spp,1.),v=spp==1?.5:fmod(b+k*.61803398875,1.);
    V d=(forward+X*((i+u-.5*W)*px)+up*((.5*H-j-v)*px)).unit();
    color=color+cameraRay(d);
   }
   image[j*W+i]=color*(1./spp);
  }
  if(j%200==0)fprintf(stderr,"row %d\n",j);
 }
 FILE* file=fopen(out,"wb");if(!file)return 1;
 return fwrite(image.data(),sizeof(F),image.size(),file)==image.size()?0:2;
}
}
int main(int argc,char**argv){return argc==2?land::run(argv[1]):1;}
