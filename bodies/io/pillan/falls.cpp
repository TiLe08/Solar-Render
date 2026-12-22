#define main solar_main
#include "../../../engine/render.cpp"
#undef main
#include <string>
#include <array>
namespace pillan {
constexpr double grav=1.796, lip=1230., eyeZ=54.;
double focal,cp,sp,cy=1.,sy=0.;
bool closeup=false;
V world(V p){return {cy*p.x+sy*p.y,cy*p.y-sy*p.x,p.z};}
V camera(V p){return {cy*p.x-sy*p.y,cy*p.y+sy*p.x,p.z};}
V observer{0,0,eyeZ},S;
struct RGB{float x,y,z;operator V()const{return {x,y,z};}};
RGB spectrum[1601];float timeT[10001],mapSSI[256*512];
template<class T> void load(const char*path,T&buf){
 FILE*f=fopen(path,"rb");if(!f||fread(&buf,1,sizeof buf,f)!=sizeof buf)exit(21);fclose(f);
}
V emission(double kelvin){
 double u=clamp(kelvin-300.,0.,1599.99);
 int i=int(u);return mix(V(spectrum[i]),V(spectrum[i+1]),u-i);
}
double cool(double t){
 double u=clamp(t*10.,0.,9999.99);int i=int(u);
 return mix(timeT[i],timeT[i+1],u-i);
}
double mottling(double x,double y){
 double u=125+x/19.,v=256+y/19.;
 int i=floor(u),j=floor(v);u-=i;v-=j;
 auto get=[](int x,int y){return double(mapSSI[(x&255)+256*(y&511)]);};
 return mix(mix(get(i,j),get(i+1,j),u),mix(get(i,j+1),get(i+1,j+1),u),v);
}
struct Pixel{float t=1e15f,u=0,v=0;int kind=0;};
struct Point{double x,y,t,u,v;};
vector<Pixel> film;
Point project(V p,double u=0,double v=0){
 p=camera(p-observer);
 double t=p.y*cp+p.z*sp;
 return {W*.5+focal*p.x/t,H*.5-focal*(p.z*cp-p.y*sp)/t,t,u,v};
}
V ray(double i,double j){
 double x=(i+.5-W*.5)/focal,y=(H*.5-j-.5)/focal;
 return world({x,cp-y*sp,sp+y*cp});
}
#include "dust.hpp"
void triangle(Point a,Point b,Point c,int kind){
 if(min({a.t,b.t,c.t})<=.03)return;
 int i0=max(0,int(ceil(min({a.x,b.x,c.x})-.5))),i1=min(W-1,int(floor(max({a.x,b.x,c.x})-.5)));
 int j0=max(0,int(ceil(min({a.y,b.y,c.y})-.5))),j1=min(H-1,int(floor(max({a.y,b.y,c.y})-.5)));
 if(i1<i0||j1<j0)return;
 double bx=b.x-a.x,by=b.y-a.y,cx=c.x-a.x,cy=c.y-a.y,det=bx*cy-cx*by;
 if(abs(det)<1e-14)return;
 for(int j=j0;j<=j1;j++)for(int i=i0;i<=i1;i++){
   double x=i+.5-a.x,y=j+.5-a.y;
   double v=(x*cy-y*cx)/det,w=(y*bx-x*by)/det,u=1-v-w;
   if(min({u,v,w})<-1.e-7)continue;
   Pixel &out=film[j*W+i];
   u/=a.t;v/=b.t;w/=c.t;
   double t=1/(u+v+w);
   if(t<out.t)out={float(t),float((u*a.u+v*b.u+w*c.u)*t),float((u*a.v+v*b.v+w*c.v)*t),kind};
 }
}
template<class F> void mesh(int nx,int ny,int kind,F sample){
 vector<Point> points((nx+1)*(ny+1));
 #pragma omp parallel for schedule(dynamic,8)
 for(int y=0;y<=ny;y++){
   for(int x=0;x<=nx;x++)points[y*(nx+1)+x]=sample(double(x)/nx,double(y)/ny);
 }
 for(int y=0;y<ny;y++)for(int x=0;x<nx;x++){
   auto p=&points[y*(nx+1)+x];
   triangle(p[0],p[1],p[nx+1],kind);
   triangle(p[1],p[nx+2],p[nx+1],kind);
 }
}
struct Chute{double x,halfWidth,speed,depth;};
const Chute channels[]={{-1160,37,5.6,.72},{-818,65,8.7,1.23},{-506,220,10.8,1.81},{-198,44,7.7,.74},{-38,17,5.8,.56},{721,134,8.6,1.33},{906,46,6.8,.9},{1545,30,4.7,.71}};
double open(double x){
 double a=0;
 for(auto k:channels)a=max(a,1-smooth((abs(x-k.x)-k.halfWidth-12)/125));
 return a;
}
double rim(double x){
 double upland=77+334*fb(x/484,4.2,6)+92*fb(x/90,67,5)+18*noise(x/13,28.);
 return lip+(1-open(x))*upland+3.8*fb(x/37,2,4);
}
double brink(double x){
 return 2540+.29*x+165*noise(x/655,3.8)+53*fb(x/244,8.1,5)+19*fb(x/58,11,4);
}
double wall(double x,double z){
 double depth=abs(z-rim(x)),blend=smooth(depth/180.);
 double layers=.08*x+z+41*fb(x/370,z/620,5);
 double tectonic=fb(x/563,z/816,5);
 double joint=abs(fb(x/85+tectonic,z/244,5));
 double ledge=fb(x/149,layers/32,5);
 double scar=atan(8*fb(x/288,z/633,4));
 double change=142*tectonic+132*(joint-.27)+25*ledge+35*fb(x/37,z/63,5)+48*scar;
 return brink(x)-.038*depth+blend*change+smooth(depth/18)*6*fb(x/11,z/18,4);
}
double flight(double height){return sqrt(2*height/grav);}
double launch(double x,Chute k){
 return k.speed*(1+.14*fb(x/43,31,4)+.065*fb(x/12,37,3));
}
double landing(Chute k){return brink(k.x)-flight(lip)*k.speed;}
V trail(double x,double t,Chute k){
 double v=launch(x,k),f=t/flight(lip);
 double striation=fb(x/16,t*.08,3);
 return {x+f*(44*noise(x/114,9)+9*striation+8*fb(x/28,t/2,4)),
         brink(x)-v*t+f*(12*striation+18*fb(.023*x,t/14,4)),
         rim(x)-.5*grav*t*t};
}
double skirt(double x,double y){
 double dist=brink(x)-y, h=1-smooth((dist+20.)/525.);
 return h*h*(151+78*fb(x/173,y/189,6)+24*fb(x/37,y/56,4)+9*fb(x/12,y/11,4))*(1-.97*open(x));
}
// The camera stands on a remnant of a flow bench just above the active front.
double bench(double x,double y){
 double ledge=9.7-y+.92*x+1.6*fb(x/4,y/7,4)+.37*fb(x/1.1,y/.8,3);
 double amt=smooth((ledge+4.)/5.);
 if(amt<=0)return 0;
 double h=52.4+.49*fb(x/1.9,y/1.4)+.104*fb(.98*x,2.4*y,4)+.024*noise(x*15,y*14);
 return (h+.06*min(0.,ledge-4)+.04*noise(x*5,y*4))*amt;
}
double lane(double x,double y){
 double c=-48-218*sin(y*.0037)+.095*y+56*fb(x/120,y/145,4);
 return (x-c)/(102+min(y,1350.)*.38);
}
double cells(double,double);
double fissures(double x,double y){
 double th=fb(x/22,y/27,4),p=fb(x/6,y/12,3);
 double xx=x/7+.36*th+.108*p,yy=y/10+.29*th+.19*p;
 return cells(xx,yy);
}
double bottom(double x,double y){
 double rock=bench(x,y);
 if(rock>13)return rock;
 double dy=fb(x/88,y/116,4);
 double islands=smooth((abs(lane(x,y))-.87+dy*.86+fb(x/45,y/49)*.6)*1.6);
 double channel=.45+.28*dy+.23*fb(x/18,y/26,4)+.114*fb(x/3,y/4,4);
 if(y<800)channel+=.37*smooth(fissures(x,y)/.14)+.07*noise(x/.46,y/.78);
 double land=islands*(4.4+4.4*dy+2.6*fb(x/20,y/15,5)+1.4*fb(x/3,y/3,5)+.75*abs(fb(x/1.78,y/1.05,4)));
 land+=islands*max(0.,2.55*noise(x/7,y/4)-.95);
 double pile=y>950?skirt(x,y):0;
 return max(rock,channel+land+pile);
}
fragments::Field rocks;
void relief(double quality){
 mesh(int(3200*quality),int(920*quality),1,[](double u,double v){
   double x=mix(-3050.,4960.,u),z=mix(-40.,rim(x),v);
   return project({x,wall(x,z),z},x,z);
 });
 mesh(int(1800*quality),int(1980*quality),2,[](double u,double v){
   double y=1.5*exp(v*8.15),x=(u-.5)*2.12*y;
   return project({x,y,bottom(x,y)},x,y);
 });
 rocks.make([](double x,double y){return bench(x,y)>18?bench(x,y):-200.;},2.1,4.65);
}
void curtains(double quality){
 for(int i=0;i<8;i++){
   auto k=channels[i];
   mesh(max(80,int(4*k.halfWidth*quality)),260,3+i,[&](double u,double v){
      double x=k.x+k.halfWidth*(2*u-1);
      double t=(flight(lip)+.4)*v;
      return project(trail(x,t,k),x,t);
   });
 }
}
void bead(V p,double radius,double temperature){
 auto a=project(p);if(a.t<=0)return;
 double r=radius*focal/a.t;
 if(a.x<-r||a.x>W+r||a.y<-r||a.y>H+r)return;
 int x0=max(0,int(a.x-r-1)),x1=min(W-1,int(a.x+r+1));
 int y0=max(0,int(a.y-r-1)),y1=min(H-1,int(a.y+r+1));
 for(int y=y0;y<=y1;y++)for(int x=x0;x<=x1;x++){
   double d=hypot(a.x-x-.5,a.y-y-.5);
   if(d>r)continue;
   Pixel &v=film[y*W+x];
   if(v.t>a.t)v={float(a.t),float(temperature),float(d/r),14};
 }
}
void spatter(){
 uint32_t seq=775361;
 auto r=[&](){return rnd(seq++);};
 for(auto k:channels){
   for(int i=0;i<k.halfWidth*294;i++){
     double x=k.x+k.halfWidth*(2*r()-1);
     V p=trail(x,flight(rim(x)),k);
     double w=(4.+23.*pow(r(),6))*(.96+.34*noise(x/23,14)),u=(r()-.5)*25,v=(r()-.85)*25;
     double t=2*w*r()/grav;
     V q=p+V{u*t,v*t,w*t-.5*grav*t*t};
     bead(q,.32+1.78*pow(r(),3),cool(t+.4+12*r())-220*sq(r()));
   }
   for(int i=0;i<k.halfWidth*89;i++){
     double x=k.x+k.halfWidth*(2*r()-1),t=flight(lip)*r();
     V q=trail(x,t,k)+V{(r()-.5)*t*3.48,-t*r()*2.2,(r()-.5)*4};
     bead(q,.14+1.68*pow(r(),3),cool(t*r())-175*r());
   }
 }
}
V radiated(V p,V n){
 V value{};
 for(auto k:channels){
   double d=abs(p.x-k.x);
   if(d>2000)continue;
   // Approximate solid angles of finite emitter patches along a waterfall.
   for(int j=0;j<5;j++){
     double h=(j+.5)*lip/5;
     V l=V{k.x,brink(k.x)-k.speed*flight(lip-h),h}-p;
     double area=k.halfWidth*2*lip/5;
     double f=area/(PI*l.dot(l)+area);
     value=value+V{.91,.089,.009}*(f*sat(n.dot(l.unit()))*.65);
   }
   V l=V{k.x,landing(k),30.}-p;
   double area=k.halfWidth*2*190.;
   value=value+V{3.7,.42,.041}*(area/(area+PI*l.dot(l))*sat(.22+n.dot(l.unit())));
 }
 return value;
}
V cliff(V a){
 double x=a.x,z=a.z;
 double e=1.6;
 V n=V{wall(x+e,z)-wall(x-e,z),-2*e,wall(x,z+e)-wall(x,z-e)}.unit();
 double fracture=fb(x/13+.012*z,z/41,4),basalt=fb(x/77,z/93,5);
 double layers=fb(x/284,(.056*x+z+28*basalt)/23,4);
 double grit=vol(a*.39,3);
 n=(n+V{fracture*.62,0,layers*.47+grit*.73}).unit();
 double direct=max(.0,n.dot(S));
 if(direct>0)for(double s=4;s<1600;s*=1.53){
    V b=a+S*s;
    if(b.z>=rim(b.x))break;
    if(wall(b.x,b.z)<b.y-.48){direct=0;break;}
 }
 double c=clamp(1+.59*layers+.49*fracture+.36*grit+.29*basalt+.084*mottling(x,z),.17,1.9);
 double rust=smooth(.42+layers*.96+.59*basalt+.22*n.z);
 V stone=mix(V{.055,.052,.054},V{.135,.098,.078},rust);
 stone=mix(stone,V{.39,.31,.215},smooth(1.34*n.z+basalt+.53*layers-.75)*.6);
 return stone*1.08*c*(white*(.028+.73*direct)+radiated(a,n));
}
V sheet(double x,double t,int which,bool &voided){
 auto k=channels[which];
 double f=t/flight(lip);
 double phase=t;
 double broad=fb(x/42.,phase/10,4);
 double strands=fb(x*.14+.63*broad,phase*.33+.35*broad,5);
 double rip=fb(x*.59+.65*strands,phase*1.1,4);
 double stretch=hypot(launch(x,k),grav*t)/launch(x,k);
 double depth=k.depth/stretch;
 double edge=abs(x-k.x)/k.halfWidth;
 double holes=fb(x/16+.6*broad,phase/4+.21*strands,4);
 double jets=noise(x/7,39.7);
 voided=edge>.93+.21*broad+.19*strands+.14*rip ||
    holes+.67*strands+.31*rip+.5*jets>1.19-.51*f-.32*edge ||
    (jets<-.86+.15*f && strands<.26 && depth<.76);
 double ruptures=fb(x*.039+strands*.11,phase*.69+.71*broad,4);
 double fresh=smooth(.19+1.43*strands+.88*rip+.71*broad+.49*jets+.15*f+.67*ruptures);
 double broken=smooth(.53+1.64*holes+.59*jets+.94*broad);
 double age=(1.2+t)*(1.-.94*fresh)+2.4+8*sq(1-fresh);
 double cold=162*broken*(1.-fresh)+102*sq(sat(-2*strands)) +190*exp(-t/8)*broken+64*abs(rip);
 double T=cool(age)-cold+42*rip-22.+42*ruptures;
 return emission(min(1650.,T-47+25*jets))+V{.007,.003,.001};
}
double cells(double x,double y){
 int i=floor(x),j=floor(y);double a=1e5,b=1e5;
 for(int u=i-1;u<=i+1;u++)for(int v=j-1;v<=j+1;v++){
   double q=sq(x-u-.5-.46*lattice(u,v))+sq(y-v-.5-.45*lattice(u+14,v-91));
   if(q<a){b=a;a=q;}else b=min(b,q);
 }
 return sqrt(b)-sqrt(a);
}
V floorShade(V p,V d,double dist){
 double x=p.x,y=p.y;
 double eps=clamp(dist*.55/focal,.003,1.3);
 auto h=[&](double a,double b){return bottom(a,b);};
 double rough0=fb(x*.36,y*.55,4);
 double micro=fb(x*12,y*17,4),grain=fb(x*73,y*65,3);
 double v=x*.019,w=y*.022;
 double blob=fb(v,w,5);
 double ash=fb(x/13,y/18,4);
 double warp=fb(x/4,y/7,4);
 double edge=abs(lane(x,y))-.87+fb(x/88,y/116,4)*.86+fb(x/45,y/49)*.6;
 double pool=1-smooth(edge*3.+.16);
 double impact=0;
 for(auto k:channels){
    double dx=(x-k.x)/(k.halfWidth+68.);
    double dy=(y-landing(k))/170.;
    impact=max(impact,sat(1-.55*(dx*dx+dy*dy)));
 }
 double liquid=max(pool,impact)*(1-smooth((p.z-1)/2.));
 V n=V{h(x-eps,y)-h(x+eps,y),h(x,y-eps)-h(x,y+eps),2*eps}.unit();
 double detail=.37-.21*liquid;
 n=(n+V{detail*(micro+.42*grain+rough0),detail*(noise(x*28,y*19)+warp*.87),0}).unit();
 double cracks=fissures(x,y);
 double splits=cells(x/1.76+rough0*.45,y/3.2+.67*warp);
 double streaks=abs(fb(x*.085+.62*blob,y*.019+.9*ash,5));
 double drive=fb(.003*x,.006*y,5);
 double rib=abs(fb(x*.009+.33*blob,y*.005+drive*.31,5));
 double release=1-smooth((rib-.04)/.115);
 double hot=smooth(.04+.65*ash+.48*blob+rough0*.34+.13*micro+.54*impact+.51*release+.17*drive);
 double skin=mix(680.,1430.,hot);
 double fissure=max(1-smooth((cracks-.004)/(.045+.13*hot)),.54*(1-smooth(splits/.064)));
 double young=smooth(.26+hot+.55*rough0+.35*warp-streaks+impact*.85);
 double T=mix(skin,cool(9+35*(1-young)),fissure);
 T=mix(T,1530+48*rough0,impact);
 double glare=liquid*sat(.003+sq(hot)*.045+.42*impact);
 V warm=V{1.,.139,.014};
 double direct=max(.0,n.dot(S));
 if(p.z>17 && dist<120){
    if(rocks.blocks(p+V{0,0,.002},S))direct=0;
    for(double t=.03;t<3;t*=1.6){
      V q=p+S*t;
      if(bench(q.x,q.y)>q.z+.012){direct=0;break;}
    }
 }
 double aa=1+micro*.45+.36*grain+.51*warp+.41*ash+.08*mottling(x,y);
 V dry=mix(V{.044,.039,.037},V{.115,.077,.055},smooth(.31+ash+.63*warp+.31*micro));
 V color=mix(dry,V{.021,.020,.023},liquid);
 V reflected=radiated(p,n)+warm*(.056+.13*hot+.19*pool);
 double rockFace=smooth((p.z-18)/20);
 double crust=fb(x*3.4,y*4.1,4)+fb(x*16.,y*19.,3)*.65;
 aa+=rockFace*(.63*crust+.32*grain+.39*rough0);
 V c=color*(white*(.033+direct*.73)+reflected)*clamp(aa,.13,1.84);
 c=c+V{.036,.003,.001}*(rockFace*sat(-n.x+.22*n.z));
 if(liquid>.01){
    // Wide specular image of the falls broken by rough cooling plates.
    V r=d-n*(2*d.dot(n));
    if(r.y>0 && r.z>.0){
      double q=0;
      for(auto k:channels){
        double dist0=(brink(k.x)-p.y)/r.y;
        if(dist0>0 && r.z*dist0<lip)
          q+=exp(-sq((x+dist0*r.x-k.x)/(110+k.halfWidth)));
      }
      c=c+warm*(q*liquid*.17);
    }
    c=c+emission(T)*liquid+warm*glare;
 }
 return c;
}
vector<Pixel> background;
double sheetFlux(){
 double rate=0;
 for(auto k:channels)for(int j=0;j<512;j++)rate+=launch(k.x+k.halfWidth*((j+.5)/256.-1),k)*k.depth*k.halfWidth/256.;
 return rate;
}
V shade(int i,int j){
 int k=j*W+i;
 auto pix=film[k];
 V d=ray(i,j);
 if(pix.kind>=3&&pix.kind<11){
   bool hole=false;
   V col=sheet(pix.u,pix.v,pix.kind-3,hole);
   if(!hole)return col;
   pix=background[k];
 }
 if(pix.kind==14)return emission(pix.u-97*pix.v);
 V p=observer+d*pix.t;
 V dir=d.unit();
 if(pix.kind==1)return cliff(p);
 if(pix.kind==2){
    double t=d.len()*pix.t;
    auto hit=rocks.trace(observer,dir,t);
    if(hit.index>=0){
      V c=rocks.shade(hit,observer,dir,S,{.055,.046,.041},{.124,.087,.063},{.12,.048,.022},[](V q){return false;});
      return c+V{.077,.009,.0009}*sat(hit.normal.dot(V{-.45,.85,.29}));
    }
    return floorShade(p,dir,t);
 }
 return halo.at(i,j);
}
#include "surface.hpp"
int render(int argc,char**argv){
 if(argc<4)return 1;
 W=atoi(argv[1]);H=atoi(argv[2]);
 if(W<1||W>10000||H<1||H>10000)return 2;
 S=readv();double fov=readnum(),pitch=readnum();
 if(argc==5 && string(argv[4])=="sky"){fov=73.;pitch=27.;}
 cp=cos(pitch*rad);sp=sin(pitch*rad);
 focal=W*.5/tan(fov*.5*rad);
 seed=73216;
 for(int i=0;i<1024*1024;i++)lut[i]=2*rnd(i)-1;
 load("tile.bin",mapSSI);load("color.bin",spectrum);load("cool.bin",timeT);
 closeup=argc==5 && string(argv[4])=="near";
 bool ground=closeup || (argc==5&&string(argv[4])=="surface");
 if(ground){
   double dist=readnum(),az=readnum();
   surface::drop=readnum();
   if(surface::drop<140||surface::drop>680)return 3;
   observer.z=surface::bed(0,0)+1.6;
   if(closeup){
     double x=readnum(),y=readnum(),yaw=readnum();
     cy=cos(yaw*rad);sy=sin(yaw*rad);S=world(S);
     surface::position(x,y);
     double lipX=surface::feeds[2].x;
     V delta=V{lipX,surface::edge(lipX),surface::crest(lipX)}-observer;
     double range=hypot(delta.x,delta.y);
     printf("%.3f %.3f %.3f\n",range,delta.z,atan2(delta.z,range)/rad);
     prepareVent(dist,az+yaw,surface::drop*.001);
     ventOrigin=ventOrigin+V{x*.001,y*.001,0};
   }else prepareVent(dist,az,surface::drop*.001);
   halo.fill(.012);
 }else{prepareVent();halo.fill();}
 film.resize(W*H);
 double quality=clamp(W/2300.,.54,1.52);
 if(ground)surface::geometry(quality);
 else{
   relief(quality);
   background=film;
   curtains(quality);
   spatter();
 }
 vector<RGB> img(W*H);
 double a750=0,a1000=0;
 #pragma omp parallel for schedule(dynamic,2) reduction(+:a750,a1000)
 for(int y=0;y<H;y++)for(int x=0;x<W;x++){
   double depth=0;
   V c=ground?surface::sample(x,y,depth):shade(x,y);
   if(ground&&surface::skinK>500){
     double da=.94*surface::areaFraction*sq(depth/focal)/ray(x,y).len();
     a750+=surface::effectiveArea(surface::skinK,.75,da);
     a1000+=surface::effectiveArea(surface::skinK,1.,da);
   }
   img[y*W+x]={float(c.x),float(c.y),float(c.z)};
 }
 if(ground)printf("%.3f %.3f\n",a750,a1000);
 if(!ground)fprintf(stderr,"Free fall %.2f s, vertical speed %.2f m/s, full-width flux %.2f m3/s\n",flight(lip),grav*flight(lip),sheetFlux());
 FILE*f=fopen(argv[3],"wb");
 if(!f || fwrite(img.data(),sizeof(RGB),img.size(),f)!=img.size())return 9;
 fclose(f);return 0;
}
}
#ifndef PILLAN_NO_MAIN
int main(int argc,char**argv){return pillan::render(argc,argv);}
#endif
