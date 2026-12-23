// Light around a rotating black hole. Follows each ray of a camera backward through the Kerr metric,
// through a disk or cloud of gas and on to the sky behind. Units: G = c = M = 1.
// In Mino time u = 1/r and the direction on a sphere follow smooth equations without singular points.
// Settings come as numbers on standard input, see portrait.py.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
struct V{double x=0,y=0,z=0;V operator+(V o)const{return {x+o.x,y+o.y,z+o.z};}V operator-(V o)const{return {x-o.x,y-o.y,z-o.z};}V operator*(double k)const{return {x*k,y*k,z*k};}V operator*(V o)const{return {x*o.x,y*o.y,z*o.z};}
 double dot(V o)const{return x*o.x+y*o.y+z*o.z;}double len()const{return sqrt(dot(*this));}V unit()const{return *this*(1/len());}V cross(V o)const{return {y*o.z-z*o.y,z*o.x-x*o.z,x*o.y-y*o.x};}};
double sq(double x){return x*x;}
uint32_t mixed(uint32_t x){x^=x>>16;x*=0x7feb352d;x^=x>>15;x*=0x846ca68b;x^=x>>16;return x;}
double rnd(uint32_t x){return mixed(x)/4294967296.;}
float lut[1<<18];
double noise(double x,double y,double z){
 int i=floor(x),j=floor(y),k=floor(z);double f=x-i,g=y-j,h=z-k,s=0;f=f*f*(3-2*f);g=g*g*(3-2*g);h=h*h*(3-2*h);
 for(int c=0;c<8;c++)s+=lut[(((i+(c&1))&63)<<12)|(((j+((c>>1)&1))&63)<<6)|((k+(c>>2))&63)]*((c&1)?f:1-f)*((c&2)?g:1-g)*((c&4)?h:1-h);return s;
}
int W,H,spp,kind;double spin,dist,mu0,px,inner,outer,thick,depth,rough,wound,slope;uint32_t seed;
vector<float> heat;double heatLast; // Temperature by radius, even steps of ln r from the inner edge.
vector<float> color;int colors;double coldest,hottest; // Light of a black body, even steps of ln T.
// Two streams along the axis, thrown out at nearly the speed of light. Most of their light comes from a sheath at the edge.
struct Jet{double wide=0,flare,reach,power,slope,speed,edge,spiral;V color;
 double width(double z)const{return wide*pow(z/10,flare);}
 // Light per length at a place, for light that leaves in direction d.
 V at(V x,V d)const{
   double z=abs(x.z),round=hypot(x.x,x.y);if(z<1.2||z>reach)return {};double w=width(z),q=(round/w-1)/edge;if(q>4)return {};
   double sheath=exp(-.5*q*q)+(round<w?.10:0),ls=log(z),turn=spiral*ls,cx=round>1e-9?x.x/round:1,sx=round>1e-9?x.y/round:0,c=cos(turn),s=sin(turn),A=c*cx+s*sx,B=c*sx-s*cx,side=x.z>0?0:31;
   double knots=noise(A*1.6+9,B*1.6+9,ls*2.2+side)*1.1+noise(A*4+20,B*4+20,ls*5+side)*.9+noise(A*9+40,B*9+40,ls*11+side)*.7+noise(A*19+5,B*19+5,ls*20+side)*.5;
   double beta=speed*(1-.8*exp(-z/60.)),up=(x.z>0?1:-1)*d.z,shift=sqrt(1-beta*beta)/(1-beta*up);
   double fade=min(1.,(z-1.2)/2.5)*sat01((reach-z)/(.35*reach));
   return color*(power*sheath*exp(1.15*knots)*pow(z/10,-slope)*pow(shift,2.7)*fade);
 }
 static double sat01(double x){return x<0?0:x>1?1:x;}
} jet;
struct Glow{int w=0,h=0;vector<float> a;V at(V d)const{ // Light of the sky by direction, z up in the frame of the hole.
  double u=(atan2(d.y,d.x)/(2*M_PI)+1)*w-.5,v=clamp((asin(clamp(d.z,-1.,1.))/M_PI+.5)*h-.5,0.,h-1.001);int i=u,j=v;u-=i;v-=j;
  auto g=[&](int p,int q){const float *c=&a[(size_t(q)*w+p%w)*3];return V{c[0],c[1],c[2]};};return (g(i,j)*(1-u)+g(i+1,j)*u)*(1-v)+(g(i,j+1)*(1-u)+g(i+1,j+1)*u)*v;}} glow;
V shine(double T){double y=log(T/coldest)/log(hottest/coldest)*(colors-1);if(y<0)return {};y=min(y,colors-1.001);int i=y;y-=i;const float *c=&color[i*3];return {c[0]*(1-y)+c[3]*y,c[1]*(1-y)+c[4]*y,c[2]*(1-y)+c[5]*y};}
double temperature(double r){double y=log(r/inner)/log(outer/inner)*(heat.size()-1);if(y<0||y>=heat.size()-1.001)return 0;int i=y;y-=i;return heat[i]*(1-y)+heat[i+1]*y;}
struct Ray{V dir;V light;double open=1;bool fell=false;};
// n: direction of view for an observer without angular momentum, r out, theta down, phi with the spin.
Ray trace(V n,uint32_t s){
 double a=spin,r=dist,m=mu0,s2=1-m*m,sn=sqrt(s2),D=r*r-2*r+a*a,S=r*r+a*a*m*m,A=sq(r*r+a*a)-a*a*D*s2;
 double lapse=sqrt(S*D/A),drag=2*a*r/A,ring=sqrt(A/S)*sn;V k=n*-1; // The photon flies against the view.
 double E=lapse+drag*ring*k.z,L=ring*k.z/E,pt=sqrt(S)*k.y/E,Q=pt*pt-m*m*(a*a-L*L/s2),local=1/E; // local: energy here over energy far away.
 double b=a*a-L*L-Q,c=2*(sq(a-L)+Q),d4=a*a*Q;auto U=[&](double u){return 1+u*u*(b+u*(c-u*d4));};
 double u=1/r,du=(k.x>0?1.:-1.)*sqrt(max(0.,U(u))),horizon=1+sqrt(max(0.,1-a*a)); // Backward: all rates change sign.
 // The angles as a point p on a sphere, which has no trouble at the poles, turned by an angle phi that depends on the radius.
 V p{sn,0,m},v{-m*pt,-L/sn,sn*pt};double phi=0;Ray out;V sum{};double open=1;
 auto accU=[&](double u){return u*(b+u*(1.5*c-2*u*d4));};
 auto accP=[&](V p,V v){return V{0,0,a*a*p.z}-p*(v.dot(v)+sq(a*p.z));};
 auto turn=[&](double u){double r=1/u,D=r*r-2*r+a*a;return a-a*(r*r+a*a-a*L)/D;};
 double shake=rnd(s);bool first=true;
 for(int i=0;i<6000;i++){
   r=1/u;m=p.z;double dm=v.z,hm=thick,far=abs(m)/hm;
   double step=min(.05/max({abs(du)/max(u,.02),abs(dm)*.8,1e-6}),.1/max(1.,sqrt(L*L+abs(Q))/6)); // Small turns around the hole.
   bool gas=kind>0&&r<outer*1.05&&r>horizon*1.01&&far<4;
   if(kind==1){
     if(gas)step=min(step,.30*hm*(1+far)/r);
     else if(r<outer*1.3&&dm*m<0)step=min(step,max(.12*hm,(abs(m)-3.8*hm)*.8)/max(1e-9,abs(dm))); // Do not jump over the disk.
   }else if(kind==2&&r<outer)step=min(step,.05/ r*max(1.,r*.25));
   if(jet.wide>0&&r<jet.reach*1.1){ // Fine steps where the ray is close to a stream.
     double z=max(1.,abs(m)*r),w=jet.width(z),away=r*sqrt(max(0.,1-m*m))-w*(1+3*jet.edge),fine=max(w*min(.2,.6*jet.edge),.6*away);step=min(step,fine/(r*r)*(.7+.6*rnd(s+i*7919u)));}
   if(first&&gas)step*=shake;
   first=false;
   double h=step;
   double k1=accU(u),k2=accU(u+.5*h*du),k3=accU(u+.5*h*du+.25*h*h*k1),k4=accU(u+h*du+.5*h*h*k2);
   V q1=accP(p,v),v2=v+q1*(.5*h),q2=accP(p+v*(.5*h),v2),v3=v+q2*(.5*h),q3=accP(p+v2*(.5*h),v3),v4=v+q3*h,q4=accP(p+v3*h,v4);
   double un=u+h*du+h*h*(k1+k2+k3)/6,um=u+.5*h*du+.125*h*h*k1;
   V pm=(p+v*(.5*h)+q1*(.125*h*h)).unit();double mm=pm.z,mid=phi;
   if(un>0&&um>0&&1/un>horizon*1.0005){double t0=turn(u),t1=turn(um);mid+=h*(t0+t1)/4;phi+=h*(t0+4*t1+turn(un))/6;}
   du+=h*(k1+2*k2+2*k3+k4)/6;p=(p+(v+v2*2+v3*2+v4)*(h/6)).unit();v=v+(q1+q2*2+q3*2+q4)*(h/6);u=un;
   if(u>0&&1/u<=horizon*1.002){out.fell=true;break;}
   if(jet.wide>0&&um>0&&1/um<jet.reach*1.1&&1/um>1.05*horizon){
     double R=1/um,way=(R*R+a*a*mm*mm)*h;V x{(cos(mid)*pm.x-sin(mid)*pm.y)*R,(sin(mid)*pm.x+cos(mid)*pm.y)*R,mm*R};
     // Backward along the ray the radius changes by -du/u^2 and the direction by v. The light itself goes the other way.
     V o=pm*(-(du)*R*R)+v*R;double turned=turn(um)*R;o.x+=-pm.y*turned;o.y+=pm.x*turned;V d{cos(mid)*o.x-sin(mid)*o.y,sin(mid)*o.x+cos(mid)*o.y,o.z};d=d.unit()*-1;
     sum=sum+jet.at(x,d)*(way*sq(max(0.,1-2/R))*open);
   }
   if(gas&&um>0){
     double R=1/um,M=mm,way=(R*R+a*a*M*M)*h,z=M/hm; // Length as a slowly moving observer sees it.
     double omega=1/(pow(R,1.5)+a),gtt=-(1-2/R),gtp=-2*a/R,gpp=R*R+a*a+2*a*a/R,norm=-(gtt+2*gtp*omega+gpp*omega*omega);
     if(norm>1e-4&&R>1.02*horizon){
       double shift=sqrt(norm)/(1-omega*L)*local,f=mid-omega*wound,round=max(1e-9,hypot(pm.x,pm.y)),cx=(cos(f)*pm.x-sin(f)*pm.y)/round,sx=(sin(f)*pm.x+cos(f)*pm.y)/round,lr=log(R);
       if(kind==1&&R>inner&&R<outer){
         double n1=noise(cx*2+9,sx*2+9,lr*9+z*.15),n2=noise(cx*5+20,sx*5+20,lr*24+z*.3),n3=noise(cx*11+40,sx*11+40,lr*62+z*.5),n4=noise(cx*24+5,sx*24+50,lr*150+z*.8);
         double e=.9*n1+.8*n2+.65*n3+.5*n4,edge=min(1.,(R/inner-1)*14)*min(1.,(outer/R-1)*.9);
         double rho=exp(-.5*z*z)*exp(rough*1.5*e)*edge;double tau=rho*depth*way/(hm*R*2.5);
         if(tau>1e-6){double T=temperature(R)*shift*exp(.16*rough*(e+.6*n2));double t=exp(-tau);sum=sum+shine(T)*(open*(1-t));open*=t;}
       }else if(kind==2){
         double e=noise(cx*2+9,sx*2+9,lr*4+M)+.6*noise(cx*5+20,sx*5+20,lr*10+M*2);
         double rho=exp(-.5*z*z)*pow(R/5,-slope)*exp(rough*e)*min(1.,sq((R-horizon)/1.2))*(jet.wide>0?clamp(1.6*(outer/R-1),0.,1.):1); // Transparent gas, light per length times the cube of the shift.
         sum=sum+V{1,1,1}*(rho*way*sq(shift)*shift*.01);
       }
     }
   }
   if(open<.003){open=0;break;}
   if(u<1/(dist*4+400)&&du<0)break;
   if(u<=0)break;
 }
 if(!out.fell&&open>0){
   // Far out the path is a straight line. Carry the angles on to infinity.
   p=(p+v*(max(0.,u)/max(1e-9,abs(du)))).unit();out.dir={cos(phi)*p.x-sin(phi)*p.y,sin(phi)*p.x+cos(phi)*p.y,p.z};
 }

 out.light=sum;out.open=out.fell?0:open;return out;
}

struct Star{V d,c;};
int main(int argc,char **argv){
 if(argc!=4)return 2;
 double roll,east,up;int stars,n,gw,gh;
 cin>>W>>H>>spp>>kind>>spin>>dist>>mu0>>px>>roll>>east>>up>>inner>>outer>>thick>>depth>>rough>>wound>>slope>>seed>>n>>colors>>coldest>>hottest>>stars>>gw>>gh>>jet.wide>>jet.flare>>jet.reach>>jet.power>>jet.slope>>jet.speed>>jet.edge>>jet.spiral>>jet.color.x>>jet.color.y>>jet.color.z;
 if(!cin)return 3;
 FILE *f=fopen(argv[1],"rb");if(!f)return 4;
 auto load=[&](vector<float>&v,size_t k){v.resize(k);if(k&&fread(v.data(),4,k,f)!=k){fprintf(stderr,"short input\n");exit(5);}};
 vector<float> rows;load(heat,n);load(color,size_t(colors)*3);load(rows,size_t(stars)*6);glow.w=gw;glow.h=gh;load(glow.a,size_t(gw)*gh*3);fclose(f);
 for(int i=0;i<1<<18;i++)lut[i]=rnd(mixed(i+1)^mixed(seed*7919u+13))*2-1;
 int w=W*spp+1,h=H*spp+1;vector<Ray> net(size_t(w)*h);double co=cos(roll),si=sin(roll);
#pragma omp parallel for schedule(dynamic,2)
 for(int j=0;j<h;j++)for(int i=0;i<w;i++){
  double x=(double(i)/spp-W*.5)*px,y=-(double(j)/spp-H*.5)*px,X=co*x-si*y+east,Y=si*x+co*y+up;
  net[size_t(j)*w+i]=trace(V{-1,-Y,X}.unit(),mixed(seed+j*7349u)^mixed(i*9151u+3));
 }
 vector<float> gas(size_t(W)*H*3),sky(size_t(W)*H*3),mask(size_t(W)*H);
 // Stars, sorted into cells of the sky.
 int cw=720,ch=360;vector<vector<int>> cell(size_t(cw)*ch);vector<Star> list(stars);
 for(int i=0;i<stars;i++){float *r=&rows[size_t(i)*6];list[i]={{r[0],r[1],r[2]},{r[3],r[4],r[5]}};V d=list[i].d;
  int a=int((atan2(d.y,d.x)/(2*M_PI)+1)*cw)%cw,b=clamp(int((asin(clamp(d.z,-1.,1.))/M_PI+.5)*ch),0,ch-1);cell[size_t(b)*cw+a].push_back(i);}
#pragma omp parallel for schedule(dynamic,2)
 for(int J=0;J<H;J++)for(int I=0;I<W;I++){
  V g{},s{};double m=0;
  for(int j=J*spp;j<(J+1)*spp;j++)for(int i=I*spp;i<(I+1)*spp;i++){
   const Ray &r=net[size_t(j)*w+i];g=g+r.light;m+=r.open;if(r.open>0&&gw)s=s+glow.at(r.dir)*r.open;}
  double k=1./(spp*spp);size_t o=(size_t(J)*W+I)*3;
  gas[o]=g.x*k;gas[o+1]=g.y*k;gas[o+2]=g.z*k;sky[o]=s.x*k;sky[o+1]=s.y*k;sky[o+2]=s.z*k;mask[o/3]=m*k;
 }
 if(stars){
  // Each small triangle of the picture shows a triangle of the sky. A star inside is brighter by the ratio of their areas.
  double patch=.5*px*px/spp/spp;
#pragma omp parallel for schedule(dynamic,8)
  for(int j=0;j<h-1;j++)for(int i=0;i<w-1;i++)for(int t=0;t<2;t++){
   const Ray &A=net[size_t(j+t)*w+i+t],&B=net[size_t(j)*w+i+1],&C=net[size_t(j+1)*w+i];
   if(!(A.open>0&&B.open>0&&C.open>0))continue;
   V c=(A.dir+B.dir+C.dir);if(c.len()<2.9)continue;c=c.unit();double cone=min({c.dot(A.dir),c.dot(B.dir),c.dot(C.dir)});
   V e1=B.dir-A.dir,e2=C.dir-A.dir;double area=.5*abs(e1.cross(e2).dot(c));if(area<1e-14)continue;
   double tilt=1+sq((i+.5)/spp*px-W*.5*px)+sq((j+.5)/spp*px-H*.5*px),boost=min(3000.,patch/pow(tilt,1.5)/area);
   double reach=acos(clamp(cone,-1.,1.)),el=asin(clamp(c.z,-1.,1.)),b0=(el-reach)/M_PI+.5,b1=(el+reach)/M_PI+.5;
   int j0=clamp(int(b0*ch),0,ch-1),j1=clamp(int(b1*ch),0,ch-1);double q=cos(min(M_PI/2,abs(el)+reach)),wide=q<=sin(reach)?M_PI:min(M_PI,reach/q*1.1);
   double a=(atan2(c.y,c.x)/(2*M_PI)+1)*cw;int span=min(cw/2,int(wide/(2*M_PI)*cw)+1);double open=(A.open+B.open+C.open)/3;
   for(int v=j0;v<=j1;v++)for(int k=-span;k<=span;k++)for(int id:cell[size_t(v)*cw+(int(a)+k+cw)%cw]){
    V d=list[id].d;if(d.dot(c)<cone-1e-12)continue;V p=d*(1/d.dot(c))-c,o=A.dir*(1/A.dir.dot(c))-c,x=B.dir*(1/B.dir.dot(c))-c-o,y=C.dir*(1/C.dir.dot(c))-c-o;p=p-o;
    double den=x.cross(y).dot(c),l=p.cross(y).dot(c)/den,n=x.cross(p).dot(c)/den;if(!(l>=0&&n>=0&&l+n<1))continue;
    // Position in the picture, then a small round image as lenses make it.
    double Y=(j+t)/double(spp),X=(i+t)/double(spp)+l*((i+1)-(i+t))/double(spp)+n*(i-(i+t))/double(spp);Y+=l*(j-(j+t))/double(spp)+n*((j+1)-(j+t))/double(spp);
    int cx=floor(X),cy=floor(Y);
    for(int z=max(0,cy-2);z<=min(H-1,cy+2);z++)for(int r=max(0,cx-2);r<=min(W-1,cx+2);r++){
     double s=.62,part=(erf((r+1-X)/s/M_SQRT2)-erf((r-X)/s/M_SQRT2))*(erf((z+1-Y)/s/M_SQRT2)-erf((z-Y)/s/M_SQRT2))/4*boost*open/(px*px);
     size_t at=(size_t(z)*W+r)*3;double add[3]={list[id].c.x,list[id].c.y,list[id].c.z};
     for(int ch2=0;ch2<3;ch2++){
#pragma omp atomic
      sky[at+ch2]+=float(add[ch2]*part);}
    }
   }
  }
 }
 auto save=[&](const char *name,initializer_list<vector<float>*> parts){FILE *o=fopen(name,"wb");if(!o)exit(6);for(auto p:parts)fwrite(p->data(),4,p->size(),o);fclose(o);};
 save(argv[2],{&gas,&sky});save(argv[3],{&mask});
}
