#include "spray.hpp"
namespace noto {
V skyDay(V d){
 double h=max(0.,d.z);
 V blue=mix(V{.656,.829,1.09},V{.062,.201,.49},1-exp(-9*h));
 if(h<.019)return blue;
 V p=d*(1/(h+.024));
 double hi=fb(p.x*.62,p.y*.82,7);
 double a=fb(p.x*1.52+hi,p.y*1.73,7)+.42*hi+.23*fb(p.x*8,p.y*9,6);
 // Thin high layer above the more defined cloud patches.
 double wisp=fb(p.x*.81+.36*hi,p.y*.24,7)+.39*fb(p.x*3,p.y*.71,7);
 blue=mix(blue,V{1.16,1.21,1.30},.33*range(.02,.59,wisp));
 return mix(blue,mix(V{1.67,1.71,1.75},V{.58,.673,.768},range(.22,.71,a)),range(.11,.59,a)*range(.016,.11,h));
}
double sediment(V p){
 double f=vol(p*.015,4);
 return .96+.53*f+.27*vol(p*.14,5)+.19*vol(p*.83,4);
}
V stone(V p,V n,double t,V albedo,int kind){
 double a=vol(p*.078,5),b=vol(p*.96,5),g=vol(p*11,5),dust=vol(p*187,3);
 double bedding=p.z+.077*p.x+.039*p.y+2.7*a+.13*g;
 double joints=abs(fb(p.x*.033+b*.05,p.y*.042,4));
 double vein=abs(vol(p*2.7+Z*b*.3,4)+.17*vol(p*17,4));
 double warmth=.54+.91*a+.42*b+.33*fb(p.x*.01,p.y*.014);
 V c=mix(V{.199,.181,.157},V{.47,.318,.179},sat(warmth));
 double bedrock=noise(bedding*.33,.61)+.47*noise(.57,bedding*1.4);
 double weather=vol(p*.004,4)+.53*vol(p*.037,4);
 double fine=fb(p.x*3.6+b,p.y*3.6+a,6);
 double f=sediment(p)*(.77+.27*bedrock+.23*b+.35*g+.38*dust+.31*weather+.22*fine);
 f*=.81+.19*range(.09,.34,abs(noise(bedding*.18,.47)+.32*b));
 f*=1-.39*range(.09,0,joints);
 f*=1-.31*range(.075,0,abs(noise(bedding*.86,.31)));
 if(kind==STONE)c=albedo;
 else if(n.z>.34)c=mix(c,V{.45,.338,.228},range(.42,.91,n.z)*.6);
 c=mix(c,V{.671,.609,.502},range(.045,0,vein)*.45);
 double drenched=range(-162,-680,p.z+44*a);
 return c*(clamp(f,.13,2.1)*(1-.68*drenched));
}
V waterColor(V p,V d,V n,double light,int kind){
 double v=-p.y,x=p.x,du=x-lip(v);
 double shear=fb(v*.014,du*.004,5);
 double s=v+17*shear+3*fb(v*.041,du*.039,5);
 double f=fb(s*.08,du*.012,6);
 double grain=fb(s*.43,du*.083,5);
 double churn=vol(p*.14,4)+.67*vol(p*.51,3);
 double lane=fb(v*.009,3.8,5);
 double fall=range(-85,412,du);
 double foam=range(-.25,.48,.54*f+.26*grain+.26*churn+.24*shear+.34*lane+.54*fall-.239);
 V base=mix(V{.023,.053,.041},V{.111,.079,.036},sat(.49+lane));
 double angle=sat(-n.dot(d));
 if(kind==BASIN){
    double di=x-impact(v),mist=range(2320,83,di);
    double whorl=fb(.003*x,.004*v);
    double swirls=fb(p.x*.012+shear+1.4*whorl,p.y*.015+1.67*whorl,7)+.27*churn+.21*whorl;
    swirls+=.27*range(.084,0,abs(swirls+.14*whorl));
    foam=range(-.2,.43,swirls+mist*.63-.487);
    base=V{.094,.068,.035};
    f=swirls;grain=churn;
 }
 V milk=mix(V{.324,.283,.216},V{.932,.937,.915},sat(.58+f*.42+churn*.32));
 V col=mix(base,milk,foam);
 double fres=.02+.98*pow(1-angle,5);
 double diffuse=sat(.75*light+.21+f*.106+.07*grain);
 col=col*(V{.198,.309,.46}*(.74+.11*n.z)+V{1.01,.929,.78}*diffuse)*max(.31,1+.28*f+.17*grain+.17*churn);
 if(kind==FLOOD){
   // Sheared foam along the accelerating nappe.
   double fiber=fb(v*.58+2*f+churn*.32,du*.038+shear*.54,5);
   col=col*(1+fall*.36*fiber);
   // Broken illumination across the inflow, with tiny skylight glints.
   col=col*(.92+.19*fb(v*.0021,p.x*.0018,5));
   col=col+V{.38,.46,.54}*(range(.5,.8,grain+.44*churn)*light*(1-foam));
 }
 return mix(col,V{.46,.635,.815},fres*.29*(1-.82*foam));
}
V tracePixel(V d,unsigned key){
 Hit h{};h.ray=ray(camera,d);h.geom=~0u;rtcIntersect1(sc,&h,nullptr);
 if(h.geom==~0u)return skyDay(d);
 double t=h.ray.far;
 V p=camera+d*t;
 Tri tri=tt[h.prim];Vertex a=vv[tri.a];
 int kind=a.kind;
 V n=(V(a.n)*(1-h.u-h.v)+V(vv[tri.b].n)*h.u+V(vv[tri.c].n)*h.v).unit();
 V flat=V{h.nx,h.ny,h.nz}.unit();
 if(flat.dot(d)>0)flat=flat*(-1);
 if(n.dot(flat)<0)n=n*(-1);
 double eps=.00085+t*.000002;
 V o=p+flat*eps;
 V s=(sun+X*((rnd(key)-.5)*.0093)+Y*((rnd(key+1)-.5)*.0093)).unit();
 double light=blocked(o,s,20000,eps)?0.:1.;
 V col;
 if(kind==FLOOD||kind==BASIN){
    col=waterColor(p,d,n,light*sat(n.dot(s)),kind);
 }else{
    double vis=0;
    int count=t<60?5:1;
    for(int k=0;k<count;k++){
      double a=rnd(key+9+k*2)*2*PI,b=rnd(key+10+k*2);
      V e=(n+xy(a)*sqrt(4*b*(1-b))+Z*(2*b-1)).unit();
      if(e.dot(flat)>0&&!blocked(o,e,t<60?1.24:124,eps))vis++;
    }
    V tint=stone(p,n,t,a.c,kind);
    double freq=t<70?48:.74;
    V bump{vol(p*freq,4),vol(p*freq+X*43,4),vol(p*freq+Y*43,4)};
    n=(n+bump*.44).unit();
    V ambient=V{.171,.24,.347}*((.21+.79*vis/count)*(.63+.37*n.z));
    V beam=V{1.19,1.043,.908}*(light*sat(n.dot(s))*(.84+.24*fb(p.x*.004,p.y*.004)));
    col=tint*(beam+ambient+V{.084,.055,.034}*(.23+.77*vis/count));
    if(t<45)col=col*(.91+.43*vol(p*27,4)+.41*vol(p*124,3));
 }
 double haze=1-exp(-.000033*t);
 col=mix(col,V{.472,.64,.902},haze);
 return integrate(col,d,t,rnd(key+2));
}
int render(const char* out){
 setup();
 vv.reserve(17300000);tt.reserve(28000000);
 landform();noto::clasts();build();audit(true);rtcReleaseScene(sc);
 cascade();build();audit(false);volume();
 vector<F> image(W*H,F({}));
 #pragma omp parallel for schedule(dynamic,2)
 for(int j=0;j<H;j++){
  for(int i=0;i<W;i++){
    V col{};unsigned key=hash32(j*W+i);
    for(int k=0;k<spp;k++){
      double a=spp==1?.5:fmod(rnd(key)+(k+.5)/spp,1.);
      double b=spp==1?.5:fmod(rnd(key+1)+k*.61803398875,1.);
      V d=(forward+right*((i+a-.5*W)*px)+top*((.5*H-j-b)*px)).unit();
      col=col+tracePixel(d,hash32(key+k));
    }
    image[j*W+i]=col*(1./spp);
  }
  if(j%200==0)fprintf(stderr,"row %d\n",j);
 }
 FILE* file=fopen(out,"wb");if(!file)return 1;
 return fwrite(image.data(),sizeof(F),image.size(),file)==image.size()?0:2;
}
}
int main(int argc,char**argv){return argc==2?noto::render(argv[1]):1;}
