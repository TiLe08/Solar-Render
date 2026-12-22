#define main baseline_main
#include "../../../engine/render.cpp"
#undef main
fragments::Field rocks;
#include <string>
#include <chrono>
#include <array>
using namespace std;
V cross(V a,V b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
V X,Y,Z{0,0,1},P,J,L,S;
double az,el,Dist,longW,peakx,D,top,earthR;
struct Moon{int id;V d,s;double r,km;};
vector<Moon> moons;
struct RGB{float x,y,z;operator V()const{return {x,y,z};}};
vector<RGB> opal(3600*1800),juno(450*450);
float prof[146];
template<class T> void load(const char*name,T*dest,size_t n){
 FILE*f=fopen(name,"rb");
 if(!f || fread(dest,sizeof(T),n,f)!=n)exit(21);fclose(f);}
V tex(const vector<RGB>&img,int n,int h,double x,double y){
 x=x-n*floor(x/n);y=clamp(y,0.,h-1.00001);
 int i=x,j=y,k=(i+1)%n;double u=x-i,v=y-j;
 return mix(mix(img[j*n+i],img[j*n+k],u),mix(img[(j+1)*n+i],img[(j+1)*n+k],u),v);
}
V tolocal(V d){return {X.dot(d),Y.dot(d),d.z};}
V planet(V d){
 V color{};
 double arcmin=0.0,nearest=1e20;
 double c=d.dot(J);
 if(c>.982){
  const double a=71492.,b=66854.;
  V o=J*(-Dist);double f=sq(a/b)-1.;
  double A=1+f*sq(d.dot(P)),B=o.dot(d)+f*o.dot(P)*d.dot(P);
  double C=sq(Dist)+f*sq(o.dot(P))-a*a,disc=B*B-A*C;
  if(disc>=0){
   nearest=(-B-sqrt(disc))/A;
   V q=o+d*nearest;
   V n=(q+P*(f*q.dot(P))).unit();
   V obs=(J*(-1)+P*J.dot(P)).unit(),east=cross(P,obs);
   double mu=sat(-n.dot(d)),mu0=n.dot(L);
   double lon=atan2(q.dot(east),q.dot(obs))/rad-longW;
   double lat=asin(clamp(n.dot(P),-1.,1.))/rad;
   V k=tex(opal,3600,1800,lon*10-.5,900-lat*10-.5);
   V nearcol=tex(opal,3600,1800,lon*10+4,900-lat*10+3);
   k=k+(k-nearcol)*.18;
   // Approximate RGB from calibrated, de-limbed narrow-band maps
   V al{1.16*k.x-.16*k.y,.22*k.x+.78*k.y,1.13*k.z-.13*k.x};
   al=(al-white*.68)*1.54+white*.68;
   double day=smooth((mu0+.035)*14.);
   double slope=pow(max(0.,mu0+.013),.82)*pow(max(.04,mu),.07);
   color=al*(.59*slope)+V{.55,.67,.91}*(day*(.032*pow(1-mu,3)+.014*pow(1-sat(mu0),6)));
   color=color+V{.14,.11,.08}*(.00032*mu);
  }else if(disc>-3e7){
   V q=(o-d*(B/A)).unit();
   color=V{.55,.68,1}*(.015*exp(disc/2.5e6)*sat(q.dot(L)*5));
  }
 }
 for(const auto&m:moons){
   double q=d.dot(m.d);
   if(q<.99999||m.km>nearest)continue;
   V delta=(d*q-m.d)*(1/m.r);
   double r=delta.dot(delta);
   if(r>1)continue;
   V n=delta-d*sqrt(1-r);
   V refl=m.id==502?V{.77,.7,.57}:V{.14,.085,.064};
   color=refl*sat(n.dot(m.s));
 }
 return color;
}
double profile(double t){
 double u=clamp(t,0.,144.99999);int j=u;
 return mix(prof[j],prof[j+1],u-j);
}
#include "relief.hpp"
bool separated=false,spire=false;
double warp(double x,double y){return fb(x*.00055+2,y*.0009+3,5);}
double mass(double x,double y,double D,double top){
 // Shadow-derived summit spine and unconstrained break-up of exposed flanks
 double X0=x,Y0=y-D;
 double mag=hypot(X0,Y0),blend=sat(mag/2400);
 double w=warp(x,y);
 double u=x+.19*Y0+blend*(w*590+180*fb(x*.002+15,y*.003,4));
 double v=Y0-.14*x+blend*400*fb(x*.00075,y*.00062,4);
 double flank=profile(peakx-330+u/(u>0?490.:420.));
 // The PJ57 shadow constrains cross-ridge relief, not the hidden flank.
 double ridge=880*blend*fb(u*.00064,54,4);
 v+=ridge;
 double side=sqrt(sq(.90*u)+sq(v));
 double theta=atan2(u,max(60.,-v));
 double a=fb(x/2140,y/2100,6),b=fb(x/544,y/610,5);
 double r=fb(x*.00055,y*.00051);
 double d=abs(fb(x*.0014+.29*w,y*.0014+.14*b,5));
 double butt=abs(fb(theta*5+.42*w,side/4600.,6))-.22;
 double ribs=abs(fb(u*.00125+.00028*v+1.36*r,v*.00041,6))-.18;
 double spine=pow(max(.0,flank),2.1);
 double toe=1-smooth((abs(v)-450.)/(v<0?12200.:17500.));
 double limb=pow(sat(1-abs(v)/9700.),2.3);
 double z=top*(.086*toe*(.57+.43*flank)+.28*limb*spine);
 double shape=abs(x+v*.16+sat(mag/640.)*(ribs*193.+w*198.+b*91.));
 double nose=hypot(shape*1.12,v*.75);
 double sk=atan2(u,abs(v)+1);
 double flutes=fb(10*sk+.63*w,side*.00075,4);
 double ridge1=sat(1.-pow(nose/6850.,.66));
 double needle=exp(-nose/684.)*.46+ridge1*.54;
 double amp=smooth(mag/210);
 double left=smooth((u+500)/1100);
 z+=top*.634*needle*(.71+.29*flank);
 double baseK=smooth(z/880);
 double k=amp*baseK;
 z+=k*(a*235+b*108+(d-.18)*158+298*butt+196*ribs+129*flutes);
 z+=k*(37*fb(x/100,y/144,4)+12*noise(x/28,y/31));
 double strata=(z+.23*x+.11*y+118*a+140*r+48*b+52*d)/110.;
 z+=k*(17*abs(fb(x*.0014+u*.0011,strata*1.1,4))+13*fb(x*.019,y*.021,4));
 z+=baseK*smooth(mag/105)*(24*fb(x*.019+w,y*.011,5)+35*fb(theta*20,side/310,4)+9*noise(x/11,y/14));
 double shelf=145+150*fb(x/2600+21,y/1850,6)+27*fb(x/321,y/452,4);
 double foot=smooth((y-4500)/6300);
 double bench=(290+368*fb(x/3700+27,y/2200,5))*
     smooth((abs(x)-2700)/4300)*exp(-sq((y-16000-2300*w)/5100));
 z=max(z+bench,shelf*foot); z*=1.-.56*smooth((abs(x)-5800)/4400);
 z=min(z,top-1250*(1-exp(-mag/465.))-.16*mag);
 return max(.0,z);

}
double block(double x,double y){
 int i=floor(x),j=floor(y);
 double f=lattice(i,j);
 if(f<.17)return 0;
 double a=lattice(i+12,j+9),b=lattice(i-9,j+6),c=lattice(i-90,j+67);
 double u=x-i-.5-.145*b,v=y-j-.5-.14*a;
 u+=.45*v*c;v-=.32*u*c;
 double rot=c*3.14;double U=u*cos(rot)-v*sin(rot),Vv=v*cos(rot)+u*sin(rot);
 double shape=max(max(abs(U)*(.92+b*.38),abs(Vv)*(1.22-.39*c)),.68*abs(U+Vv)+.15*abs(Vv-U));
 double r=f*.24-.021;
 if(shape>=r*1.14)return 0;
 double chipped=.028*fb(16*x,16*y,4)+.011*noise(31*x,31*y);
 double h=min((r-shape+chipped)*2.59,.057+.045*c+.032*b+.19*a*u+.23*b*v+chipped*.76);
 return max(0.,h*(.58+.25*b));
}
double plain(double x,double y,double res){
 double u=.785*x+.62*y+17,v=.785*y-.62*x+53;
 double h=1.6*noise(u/335,v/263)+.7*noise(u/147,v/97);
 if(res<8)h+=.69*fb(u/34,v/42,4)+.48*abs(noise(u/41,v/24));
 if(res<1)h+=.16*fb(x/6,y/5,4)+.07*abs(noise(u/4,v/5));
 if(res<.4){
   double n=fb(x*.51,y*.27,3),m=fb(x*1.1,y*1.9,3);
   h+=.062*n+.038*abs(m)+.016*fb(x*3.1,y*5.2,3);
   h+=.007*noise(x*15,y*19);
   h+=.012*abs(n+m);
 }
 if(res<.08){
   h+=.012*fb(u*9,v*6,4)+.005*noise(x*21,y*16);
   h+=.003*noise(u*21,v*12);
   h+=block(x*16,y*14)*.046;
 }
 if(res<.035)h+=.0017*noise(u*68,v*58)+.001*noise(x*135,y*120)+block(x*41,y*41)*.021;
 return h;
}
double baseline;
struct Tile{
 int n,levels;double step,x0,y0;
 vector<float> z;vector<vector<float>> m;
 double get(double x,double y)const{
   double u=clamp((x-x0)/step,0.,n-.00001),v=clamp((y-y0)/step,0.,n-.00001);
   int i=u,j=v;u-=i;v-=j;
   const float*p=&z[j*(n+1)+i];return mix(mix(p[0],p[1],u),mix(p[n+1],p[n+2],u),v);
 }
 bool inside(double x,double y,double margin=0.)const{
   return x>=x0+margin&&y>=y0+margin&&x<=x0+n*step-margin&&y<=y0+n*step-margin;
 }
 void make(int power,double size,double ycenter,Tile* outer,int id){
   n=1<<power;levels=power;step=size/n;x0=-size*.5;y0=ycenter-size*.5;
   z.resize((n+1)*(n+1));
   string path=(separated?string(spire && id==4?"spire":"wide")+to_string(n)+"-":(id==4?"v6tile":"f7tile"))+to_string(id)+".bin";
   FILE*f=fopen(path.c_str(),"rb");
   if(f){if(fread(z.data(),sizeof(float),z.size(),f)!=z.size())exit(23);fclose(f);}
   else{
    #pragma omp parallel for schedule(dynamic,8)
    for(int j=0;j<=n;j++)for(int i=0;i<=n;i++){
      double x=x0+i*step,y=y0+j*step;
      double r=hypot(x,y);
      double h=plain(x,y,step)-baseline-r*r/(2*earthR);
      if(!outer){
       double mag=hypot(x,y-D);
       if(separated){
         double reliefM=0;
         if(spire){
           // Preserve the original ridge in summit-relative coordinates.
           // V2 used tangent-plane heights and a 1,833 km local radius.
           constexpr double oldD=19455.415,oldTop=4897.419386;
           if(mag<38000.){
             double val=mass(x,y-D+oldD,oldD,oldTop);
             double fade=1-smooth((mag-26000)/12000.);
             reliefM=(val+sq(oldD)/(2.*1833000.)*smooth(val/45.))*fade;
             if(mag<.001)reliefM=5000.;
           }
         }else reliefM=wideRelief(x,y);
         h=h*(1-smooth(reliefM/100.))+(reliefM-sag(r*r))*smooth(reliefM/100.);
       }else{
       double M=mass(x,y,D,top);
       h=mix(h,M+(D*D-r*r)/(2*earthR),smooth(M/45.));
       }
      }else{
       double t=smooth(7*(max(abs(x),abs(y))/(.5*size)-.857));
       if(t>0 && outer->inside(x,y))h=mix(h,outer->get(x,y),t);
      }
      z[j*(n+1)+i]=h;
    }
    f=fopen(path.c_str(),"wb");if(!f)exit(25);fwrite(z.data(),sizeof(float),z.size(),f);fclose(f);
   }
   m.resize(levels+1);m[0].resize(n*n);
   for(int j=0;j<n;j++)for(int i=0;i<n;i++){
     auto p=&z[j*(n+1)+i];
     m[0][j*n+i]=max(max(p[0],p[1]),max(p[n+1],p[n+2]));
   }
   for(int k=1;k<=levels;k++){
    int l=n>>k;m[k].resize(l*l);
    for(int j=0;j<l;j++)for(int i=0;i<l;i++){
     auto p=&m[k-1][j*l*4+2*i];m[k][j*l+i]=max(max(p[0],p[1]),max(p[l*2],p[l*2+1]));
    }
   }
 }
 double end(V start,V d)const{
   double tx=(x0+(d.x>0?n*step:0)-start.x)/(abs(d.x)>1.e-14?d.x:1e-14);
   double ty=(y0+(d.y>0?n*step:0)-start.y)/(abs(d.y)>1.e-14?d.y:1e-14);
   return min(tx,ty);
 }
 double hit(V o,V d,double t,double stop,double minstep)const{
   int k=levels-1;
   double eps=step*.000001;
   while(t<stop){
     V a=o+d*t;
     double u=(a.x-x0)/step,v=(a.y-y0)/step;
     int i=int(floor(u))>>k,j=int(floor(v))>>k;
     if(i<0||j<0||i>=(n>>k)||j>=(n>>k))return -1;
     double next=min(stop,t+step*min(abs(d.x)<1e-14?1e20:(((i+(d.x>0))<<k)-u)/d.x,
                                    abs(d.y)<1e-14?1e20:(((j+(d.y>0))<<k)-v)/d.y));
     if(min(a.z,o.z+next*d.z)<=m[k][j*(n>>k)+i]){
       if(k>0){--k;continue;}
       double prev=t;
       for(int s=0;s<3;s++){
        double t1=mix(t,next,s*.5);V b=o+d*t1;
        if(b.z<=get(b.x,b.y)){
          double lo=prev,hi=t1;
          for(int l=0;l<9;l++){
           double mid=(lo+hi)*.5;V c=o+d*mid;
           if(c.z<=get(c.x,c.y))hi=mid;else lo=mid;
          }
          return hi;
        } prev=t1;
       }
     }
     t=next+eps;k=min(levels-1,k+1);
   }return -1;
 }
};
Tile tiles[5];
V O;
int locate(double x,double y){
 for(int i=0;i<4;i++)if(tiles[i].inside(x,y))return i;
 return 4;
}
double trace2(V o,V d,double t){
 int l=locate(o.x,o.y);
 for(int i=l;i<5;i++){
  const auto&g=tiles[i];
  V a=o+d*t;
  if(!g.inside(a.x,a.y)){
    if(i==4 && a.y<0 && d.y>0)t=-o.y/d.y+.0001;
    else continue;
  }
  double end=g.end(o,d);
  if(d.z>0 && o.z+d.z*t>g.m[g.levels][0]){t=end+.000001;continue;}
  double r=g.hit(o,d,t,end,0.);
  if(r>=0)return r;
  t=end+.000001;
 }return -1;
}
V geology(V d,double t){
 V a=O+d*t;double x=a.x,y=a.y,z=a.z;
 int lev=locate(x,y);
 const auto& g=tiles[lev];
 double foot=t*px;
 double e=max(g.step*.55,foot*.35);
 double g0=g.get(x,y);
 V n=V{g.get(x-e,y)-g.get(x+e,y),g.get(x,y-e)-g.get(x,y+e),2*e}.unit();
 double slope=1-n.z;
 double u=x+.19*(y-D),v=y-D-.14*x;
 double w=fb(x/2083,y/1210);
 double rough=fb(x/217,y/297);
 double h=z+sq(t)/(earthR*2);
 double rock=smooth(h/620);
 double bands=fb(x/5400+37,.0054*(h+.16*u+213*w),5);
 double crack=fb(x*.012+h*.003,y*.0064+.007*h,5);
 double fine=fb(x*.033-.017*h,y*.028+.014*h,4);
 double dust=fb(x*4.1-z*2.7,y*4.4+2.6*z,4);
 double grain=fb(x*38+21*z,y*45+35*z,4);
 double ash=fb(x*.31+1,y*.24,4);
 double p=fb(x*.046+1.3*ash,y*.055);
 double patch=smooth((.7*rough+1.15*p+ash*.68+.2)*1.6);
 double ao=0;
 for(double k:{2.,7.,27.,91.}){
   double q=k*e;
   double curvature=(g.get(x+q,y)+g.get(x-q,y)+g.get(x,y+q)+g.get(x,y-q)-4*g0)/q;
   ao+=sat(curvature*.65)*.18;
 }
 // Relative color and large-scale texture from the PJ57 polar view
 V pos=X*x+Y*(y-D);
 double ci=peakx-200+(-.176*pos.x-1.368*pos.y)*.001;
 double cj=262+(-1.318*pos.x+.256*pos.y)*.001;
 V local=tex(juno,450,450,ci,cj);
 double ground=smooth(.6+ash+.42*dust+.24*grain+.51*rough);
 V plain=mix(V{.272,.121,.083},V{.57,.30,.136},patch);
 plain=mix(plain,V{.49,.221,.105},ground*.48);
 double grit=(.54*grain+.39*dust+.42*ash+.20*rough);
 V c=plain*clamp(1.+grit,.32,1.5);
 double level=sat(11*(g0-.25*(g.get(x+.31,y)+g.get(x-.31,y)+g.get(x,y+.31)+g.get(x,y-.31))));
 double stone=smooth(slope*3.1+level*.71+grain*.19-.24);
 c=mix(c,V{.245,.164,.119}*clamp(1.+grit*.9,.38,1.6),stone*.85);
 double whitefield=smooth(.54+.76*w+.81*rough+.44*crack+.62*ash+.23*bands-1.13*slope);
 whitefield=sat(whitefield*.84+.22*smooth(.65*w+rough+.58*ash))*(1-stone*.71);
 c=mix(c,V{.80,.669,.51}*(1+.22*dust+.15*grain),whitefield);
 V wall=mix(V{.222,.123,.082},V{.57,.373,.26},sat(.68+.24*rough+.44*bands+.24*w+.32*crack-1.07*slope));
 wall=mix(wall,V{.71,.59,.48},smooth(.68+rough+.43*bands+.32*crack+.21*fine-1.4*slope));
 c=mix(c,wall*(1.+.31*crack+.29*fine+.27*bands),rock)*mix(white,local,.54);
 double micro=mix(grain,fine,smooth(t*.01));
 double fleck=noise(102*x+84*z,97*y+110*z);
 double veins=fb(x*.08-.035*z,y*.072+.028*z,3);
 c=c*mix(clamp(1+.42*grain+.19*fleck+.23*dust,.42,1.63),clamp(1+.41*veins+.29*fine,.5,1.56),smooth(t/3100));
 V normal=(n+V{micro,noise(x*60+32*z,y*77+52*z),0}*(.144+.10*rock)).unit();
 double light=normal.dot(S);
 double bias=g.step*.040;
 V orig=a+V{0,0,bias};
 double rSun=.000932*sqrt(rnd(uint32_t(t*4317)));
 double angle=6.283185*rnd(uint32_t(t*31772));
 V beam=S+V{-S.y,S.x,0}*(rSun*cos(angle))+V{0,0,rSun*sin(angle)};
 double shadow=light>0?trace2(orig,beam,e*.18):-1;
 if(shadow<0 && light>0 && t<310 && rocks.blocks(orig,beam))shadow=0;
 double illum=shadow<0?max(0.,light):0;
 double vdiff=max(.06,-normal.dot(d));
 double refl=.69*illum+.31*illum/(vdiff+illum+.15);
 double ambient=.003+.005*sat(n.z)+.006*smooth(.17+rough);
 V indirect=V{1.,.79,.65}*(ambient*(1-ao)) + V{1.,.94,.89}*(.014*max(.0,n.dot(tolocal(J))));
 V rgb=c*(white*refl+indirect)*(1-ao);
 return rgb;
}
int main(int argc,char**argv){
 az=readnum();el=readnum();V offset=readv();
 D=hypot(offset.x,offset.y);top=offset.z+1.6;earthR=1833000.;
 spire=argc>7 && string(argv[7])=="spire";
 separated=spire || (argc>7 && string(argv[7])=="clear");
 if(separated){
   double drop=5000.-top;
   if(drop<=0)return 5;
   earthR=(D*D+drop*drop)/(2.*drop);
 }
 sun=readv();L=readv();P=readv();Dist=readnum();longW=readnum();peakx=readnum();
 J=direction(az,el);X=direction(az+90,0);Y=direction(az,0);
 S=tolocal(sun);
 int count=readnum();
 for(int i=0;i<count;i++){
  Moon m;m.id=readnum();m.d=readv();m.s=readv();m.r=readnum();m.km=readnum();moons.push_back(m);}
 load("opal.raw",opal.data(),opal.size());load("juno.raw",juno.data(),juno.size());load("profile.raw",prof,146);
 W=atoi(argv[1]);H=atoi(argv[2]);spp=atoi(argv[3]);
 double pitch=atof(argv[4]),fov=atof(argv[5]);seed=253;
 for(int i=0;i<1024*1024;i++)lut[i]=2*rnd(i)-1;
 baseline=plain(0,0,.0112);
 tiles[4].make(separated && argc>8 && string(argv[8])=="preview"?12:13,D*2,D,nullptr,4);
 for(int i=3;i>=0;i--)tiles[i].make(i==1?12:11,25.0*pow(4.9,i),0,&tiles[i+1],i);
 O={0,0,1.6};
 rocks.make([](double x,double y){return tiles[locate(x,y)].get(x,y);},1.85,separated?2.89:4.65);
 fprintf(stderr,"%zu fragments\n",rocks.stones.size());
 fprintf(stderr,"range %.3f top %.4f, eye %.3f, summit ray %.4f\n",D,tiles[4].get(0,D),tiles[0].get(0,0),trace2(O,tolocal(J),0));
 px=2*tan(fov*rad*.5)/W;V F=direction(az,pitch),up=direction(az,pitch+90);
 vector<float> out(W*H*4);
 #pragma omp parallel for schedule(dynamic,2)
 for(int j=0;j<H;j++)for(int i=0;i<W;i++){
  V col{}; double mask=0;
  for(int q=0;q<spp;q++){
   double a=(q+.5)/spp,b=fmod(.5+q*.61803398875,1.);
   if(spp>1){a=fmod(a+rnd(j*W+i),1.);b=fmod(b+rnd((j*W+i)^0xcd12a13),1.);}
   V ray=(F+X*((i+a-.5*W)*px)+up*((.5*H-j-b)*px)).unit();
   V d=tolocal(ray);double t=trace2(O,d,0.);
   auto hit=rocks.trace(O,d,t<0?1e20:t);
   V c;
   if(hit.index>=0){
     t=hit.t;
     c=rocks.shade(hit,O,d,S,{.201,.119,.091},{.573,.361,.201},{.024,.019,.016},
       [](V org){return trace2(org,S,.0001)>=0;});
   }else c=t<0?planet(ray):geology(d,t);
   col=col+c;mask+=t>=0;
  }
  col=col*(1./spp);int k=(j*W+i)*4;
  out[k]=col.x;out[k+1]=col.y;out[k+2]=col.z;out[k+3]=mask/spp;
 }
 FILE*f=fopen(argv[6],"wb");fwrite(out.data(),sizeof(float),out.size(),f);fclose(f);
}
