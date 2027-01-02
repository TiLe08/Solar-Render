// Light through the mineral haze of a hot giant planet, followed path by path (Monte Carlo).
// Gas and grains come as tables over height from engine/mist.py. The planet is round and the star is a disk of its true size,
// so soft shadows, the glow around the star, light scattered any number of times and the heat of the grains need no extra rules.
// Method: Woodcock tracking with a bound for each shell, next-event estimation toward the star by ratio tracking.
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>
#include <algorithm>
using namespace std;
constexpr double PI=3.14159265358979;
struct V{double x=0,y=0,z=0;V operator+(V o)const{return{x+o.x,y+o.y,z+o.z};}V operator-(V o)const{return{x-o.x,y-o.y,z-o.z};}V operator*(double k)const{return{x*k,y*k,z*k};}
 double dot(V o)const{return x*o.x+y*o.y+z*o.z;}V cross(V o)const{return{y*o.z-z*o.y,z*o.x-x*o.z,x*o.y-y*o.x};}V unit()const{return *this*(1/sqrt(dot(*this)));}};
struct Rng{uint64_t s;double operator()(){s+=0x9e3779b97f4a7c15ull;uint64_t z=s;z=(z^(z>>30))*0xbf58476d1ce4e5b9ull;z=(z^(z>>27))*0x94d049bb133111ebull;return ((z^(z>>31))>>11)*0x1p-53;}};
map<string,vector<double>> C;
double num(const char*k){return C.at(k).at(0);}
constexpr int NB=12;int NZ,NA;double top,R,eye,T0;
int band(double l){return clamp(int(lround((l-390)/30)),0,NB-1);}
constexpr int SH=96;
// Value noise on a lattice, smooth in its second derivative.
double lattice(int i,int j,int k){uint64_t h=uint64_t(uint32_t(i))*0x9E3779B1u^uint64_t(uint32_t(j))*0x85EBCA77C2B2AE63ull^uint64_t(uint32_t(k))*0xC2B2AE3D27D4EB4Full;h=(h^(h>>29))*0xbf58476d1ce4e5b9ull;h^=h>>32;return double(h&0xffffff)/0x7fffff-1;}
double noise(double x,double y,int k){double X=floor(x),Y=floor(y),u=x-X,v=y-Y;u=u*u*u*(u*(u*6-15)+10);v=v*v*v*(v*(v*6-15)+10);int i=int(X),j=int(Y);
 return (lattice(i,j,k)*(1-u)+lattice(i+1,j,k)*u)*(1-v)+(lattice(i,j+1,k)*(1-u)+lattice(i+1,j+1,k)*u)*v;}
struct Wave{double len,amp,wide;};vector<Wave> waves;double windx,windy,lift,patch,cloudTop;
// How far the air has been lifted here, in m, and a factor for the amount of grains.
void weather(V p,double &up,double &more){
 double a=p.x*windx+p.y*windy,b=p.y*windx-p.x*windy;up=0;int k=7;double turn=.35;
 for(auto &w:waves){double c=cos(turn),s=sin(turn),u=(a*c+b*s)/w.len,v=(b*c-a*s)/(w.len*w.wide);up+=w.amp*noise(u+k*3.1,v+k*1.7,k);k++;turn=-turn*.8+.1;}
 // Streaks drawn out along the wind. 1 is all the mineral the gas can give, and less where it has rained out or not formed.
 double b1=b+2.5e5*noise(a/2.1e6+4,b/1.6e6+8,30),n=0,all=0,g=1,len=2.6e6,wide=8.e5;
 for(int i=0;i<7;i++){n+=g*noise(a/len+i*5.3,b1/wide+i*2.9,40+i);all+=g*g;g*=.74;len*=.47;wide*=.48;}
 double u=clamp(.34+1.25*n/sqrt(all),0.,1.);u=u*u*(3-2*u);more=1-patch+patch*u;
}
constexpr int NL=6;                           // Wavelengths that share a path.
using S=array<double,NL>;
struct Mix{S gas,ox,si,lost,all;};           // Scattering by gas, oxides, silicates. Absorption and everything together.
vector<double> *ray,*ox,*si,*w_ox,*w_si,*na,*temp;
double at(const vector<double>&q,double z){double f=clamp(z/top,0.,1.)*(NZ-1);int i=min(int(f),NZ-2);return q[i]+(q[i+1]-q[i])*(f-i);}
double spectral(const vector<double>&q,double l){double f=clamp((l-390)/30,0.,double(NB-1));int i=min(int(f),NB-2);return q[i]+(q[i+1]-q[i])*(f-i);}
double heightOf(V p){return sqrt(p.x*p.x+p.y*p.y+(p.z+R)*(p.z+R))-R;}
struct Light{double l,ray,ext_ox,ext_si,w_ox,w_si;vector<double> gas;int b;};
struct Set{const Light*l[NL];vector<double> bound;}; // Wavelengths of one path, and the largest extinction among them by shell.
Mix matter(V p,double z,const Set &L){
 Mix m;double f=clamp(z/top,0.,1.)*(NZ-1);int i=min(int(f),NZ-2);f-=i;auto at0=[&](const vector<double>&q){return q[i]+(q[i+1]-q[i])*f;};
 double up,more,g=at0(*ray),o=0,s=0;double reach=lift;
 if(z<cloudTop+reach){weather(p,up,more);o=at(*ox,z-up)*more;s=at(*si,z-up)*(.5+.5*more);}
 for(int k=0;k<NL;k++){const Light&q=*L.l[k];double a=o*q.ext_ox,b=s*q.ext_si;m.gas[k]=g*q.ray;m.ox[k]=a*q.w_ox;m.si[k]=b*q.w_si;m.lost[k]=at0(q.gas)+a-m.ox[k]+b-m.si[k];m.all[k]=m.gas[k]+m.ox[k]+m.si[k]+m.lost[k];}
 return m;}
// Distance to the next border between shells.
double border(V p,V d,double z,int k){
 double r=R+z,mu=(p.x*d.x+p.y*d.y+(p.z+R)*d.z)/r,lo=R+k*top/SH,hi=R+(k+1)*top/SH,best=1e30;
 double q=r*r*(mu*mu-1)+hi*hi;if(q>=0)best=max(0.,-r*mu+sqrt(q));
 q=r*r*(mu*mu-1)+lo*lo;if(mu<0&&q>=0)best=min(best,max(0.,-r*mu-sqrt(q)));return best;}
vector<double> shells(const Light&L){vector<double> o(SH);
 double reach=lift,most=1;int pad=int(ceil(reach/top*(NZ-1)))+1;
 for(int k=0;k<SH;k++){double g=0,c=0;int a=k*(NZ-1)/SH,b=(k+1)*(NZ-1)/SH+1;
  for(int i=max(0,a);i<=min(NZ-1,b);i++)g=max(g,(*ray)[i]*L.ray+L.gas[i]);
  for(int i=max(0,a-pad);i<=min(NZ-1,b+pad);i++)c=max(c,(*ox)[i]*L.ext_ox+(*si)[i]*L.ext_si);
  o[k]=g+c*most+1e-16;}
 return o;}
V star;double cosStar;vector<double> cdf[2][NB];
double phase(int kind,int b,double c){const auto&q=C.at(kind?"phase_si":"phase_ox");const auto&A=C.at("angles");double a=acos(clamp(c,-1.,1.))*180/PI;int k=clamp(int(upper_bound(A.begin(),A.end(),a)-A.begin())-1,0,NA-2);double f=(a-A[k])/(A[k+1]-A[k]);return q[b*NA+k]*(1-f)+q[b*NA+k+1]*f;}
double draw(int kind,int b,Rng&r){const auto&q=cdf[kind][b];const auto&A=C.at("angles");double u=r();int k=clamp(int(upper_bound(q.begin(),q.end(),u)-q.begin())-1,0,NA-2);double f=(u-q[k])/max(1e-15,q[k+1]-q[k]);
 double a=cos(A[k]*PI/180),b2=cos(A[k+1]*PI/180);return a+(b2-a)*f;}
V turn(V d,double c,double phi){V a=fabs(d.z)<.9?V{0,0,1}:V{1,0,0},u=d.cross(a).unit(),v=d.cross(u);double s=sqrt(max(0.,1-c*c));return (u*(s*cos(phi))+v*(s*sin(phi))+d*c).unit();}
double planck(double l,double t){return pow(l/550,-5)/(exp(1.4387769e7/(l*t))-1);}
// Brightness across the disk: Kepler's measured limb darkening near 640 nm, carried to other colors with a gray model atmosphere.
double disk(double c,double l){if(c<cosStar)return 0;double s2=(1-c*c)/(1-cosStar*cosStar),mu=sqrt(max(0.,1-s2)),m=1-mu;
 auto t=[&](double u){return T0*pow(.75*(u+2./3),.25);};double k=1-num("limb1")*m-num("limb2")*m*m;
 return planck(l,t(1))*k*(planck(l,t(mu))/planck(l,t(1)))/(planck(640,t(mu))/planck(640,t(1)));}
bool inside(double z){return z>0&&z<top;}
// Walks to the next collision and keeps, for every wavelength, what the path carries (f) and how likely it was (g).
// 0: left the air, 1: collision, 2: reached the deep.
int walk(V &p,V d,const Set&L,int hero,Rng&r,Mix&m,S&f,S&g){
 const auto&B=L.bound;
 for(int guard=0;guard<100000;guard++){
  double z=heightOf(p);if(z<=1)return 2;if(z>=top)return 0;int k=min(SH-1,int(z/top*SH));double s=border(p,d,z,k),t=-log(1-r())/B[k];
  if(t>=s){p=p+d*(s+.5);continue;}
  p=p+d*t;z=heightOf(p);if(z<=1)return 2;if(z>=top)return 0;m=matter(p,z,L);if(r()*B[k]<m.all[hero])return 1;
  double scale=1/max(1e-30,B[k]-m.all[hero]);for(int q=0;q<NL;q++){double x=max(0.,B[k]-m.all[q])*scale;f[q]*=x;g[q]*=x;}}
 return 2;}
S clear(V p,V d,const Set&L,Rng&r){
 const auto&B=L.bound;S T;T.fill(1);for(int guard=0;guard<100000;guard++){
  double z=heightOf(p);if(z<=1)break;if(z>=top)return T;int k=min(SH-1,int(z/top*SH));double s=border(p,d,z,k),t=-log(1-r())/B[k];
  if(t>=s){p=p+d*(s+.5);continue;}
  p=p+d*t;z=heightOf(p);if(z<=1)break;if(z>=top)return T;Mix m=matter(p,z,L);double most=0;
  for(int q=0;q<NL;q++){T[q]*=max(0.,1-m.all[q]/B[k]);most=max(most,T[q]);}
  if(most<.08){if(r()<.5)break;for(double&x:T)x*=2;}}
 T.fill(0);return T;}
int main(){
 string line;while(getline(cin,line)){istringstream s(line);string k;double v;if(!(s>>k))continue;auto&q=C[k];while(s>>v)q.push_back(v);}
 int W=num("width"),H=num("height"),spp=num("spp");top=num("top");R=num("radius");eye=num("eye");T0=num("star_k");NZ=C["rayleigh"].size();NA=C["angles"].size();
 ray=&C["rayleigh"];ox=&C["oxide"];si=&C["silicate"];temp=&C["temperature"];
 for(size_t i=0;i+2<C["waves"].size();i+=3){auto&q=C["waves"];waves.push_back({q[i],q[i+1],q[i+2]});lift+=q[i+1];}patch=num("patchy");
 double from=num("wind_from")*PI/180;windx=-sin(from);windy=-cos(from);
 star=V{C["star"][0],C["star"][1],C["star"][2]}.unit();cosStar=cos(num("star_radius"));
 for(int kind=0;kind<2;kind++)for(int b=0;b<NB;b++){auto&q=cdf[kind][b];q.assign(NA,0);const auto&A=C["angles"];const auto&P=C[kind?"phase_si":"phase_ox"];
  for(int i=1;i<NA;i++)q[i]=q[i-1]+.5*(P[b*NA+i]+P[b*NA+i-1])*(cos(A[i-1]*PI/180)-cos(A[i]*PI/180));for(double&x:q)x/=cdf[kind][b].back();}
 // Wavelengths are spread evenly over the pixel's paths, a fixed fine set of them, so that the tables need no more than one pass.
 const int NW=C["color"].size()/3;vector<Light> light(NW);vector<Set> sets(NW/NL);
 for(int i=0;i<NW;i++){Light&L=light[i];L.l=390+330*(i+.5)/NW;L.b=band(L.l);L.ray=pow(550/L.l,4.08);
  L.ext_ox=spectral(C["ext_ox"],L.l);L.ext_si=spectral(C["ext_si"],L.l);L.w_ox=spectral(C["albedo_ox"],L.l);L.w_si=spectral(C["albedo_si"],L.l);
  L.gas.assign(C["vapor"].begin()+i*NZ,C["vapor"].begin()+(i+1)*NZ);}
 for(int i=0;i<NZ;i++)if((*ox)[i]+(*si)[i]>0)cloudTop=top*(i+1)/(NZ-1);
 for(int i=0;i<NW/NL;i++){auto&b=sets[i].bound;b.assign(SH,0);for(int k=0;k<NL;k++){sets[i].l[k]=&light[i+k*NW/NL];auto q=shells(*sets[i].l[k]);for(int j=0;j<SH;j++)b[j]=max(b[j],q[j]);}}
 auto&xyz=C["color"]; // NW rows of red, green, blue.
 double az=num("az")*PI/180,el=num("el")*PI/180,px=2*tan(num("hfov")*PI/360)/W;V F{sin(az)*cos(el),cos(az)*cos(el),sin(el)},right{cos(az),-sin(az),0},up=right.cross(F);
 vector<float> out(size_t(W)*H*9);uint64_t seed=num("seed");double cone=2*PI*(1-cosStar);
 #pragma omp parallel for schedule(dynamic,1)
 for(int j=0;j<H;j++)for(int i=0;i<W;i++){
  Rng r{(uint64_t(j)*W+i)*0x2545F4914F6CDD1Dull^seed*0x9E3779B97F4A7C15ull};double sum[3]={},sq[3]={},straight[3]={};const int NS=NW/NL;int first=int(r()*NS);
  for(int q=0;q<spp;q++){
   int is=(first+q*7)%NS,hero=q%NL;const Set&L=sets[is];
   V d=(F+right*((i+r()-.5*W)*px)+up*((.5*H-j-r())*px)).unit(),p{0,0,eye};S f,g,got{};f.fill(1);g.fill(1);Mix m;
   // The star itself, apart from the scattered light, so that its edge stays sharp when grain is taken out of the rest.
   if(d.dot(star)>cosStar)for(int again=0;again<3;again++){S T=clear(p,d,L,r);for(int c=0;c<3;c++)for(int k=0;k<NL;k++)straight[c]+=T[k]*disk(d.dot(star),L.l[k]->l)*xyz[(is+k*NS)*3+c]/NL/spp/3;}
   auto add=[&](auto what,const S&f,const S&g){double all=0;for(double x:g)all+=x;if(all>0)for(int k=0;k<NL;k++)got[k]+=f[k]/all*NL*what(k);};
   for(int n=0;n<4000;n++){
    int hit=walk(p,d,L,hero,r,m,f,g);
    if(hit==0)break;
    double z=max(0.,heightOf(p)),warm=at(*temp,hit==2?0:z);
    if(hit==2){add([&](int k){return planck(L.l[k]->l,warm);},f,g);break;}
    double norm=1/m.all[hero];for(int k=0;k<NL;k++)g[k]*=m.all[k]*norm;
    add([&](int k){return m.lost[k]*norm*planck(L.l[k]->l,warm);},f,g);
    auto spread=[&](double c,int k){int b=L.l[k]->b;return m.gas[k]*3/(16*PI)*(1+c*c)+(m.ox[k]>0?m.ox[k]*phase(0,b,c):0)+(m.si[k]>0?m.si[k]*phase(1,b,c):0);};
    {V s=turn(star,1-r()*(1-cosStar),2*PI*r());double c=d.dot(s);if(s.z>-.35){S T=clear(p,s,L,r);if(T[0]+T[NL-1]+T[2]>0)add([&](int k){return T[k]*norm*spread(c,k)*disk(s.dot(star),L.l[k]->l)*cone;},f,g);}}
    double u=r()*(m.all[hero]-m.lost[hero]),c;int b=L.l[hero]->b;
    if(u<m.gas[hero]){double x;do{x=2*r()-1;}while(r()*2>1+x*x);c=x;}else c=draw(u<m.gas[hero]+m.ox[hero]?0:1,b,r);
    double unit=1/max(1e-300,spread(c,hero)),all=0,most=0;
    for(int k=0;k<NL;k++){double x=spread(c,k)*unit;f[k]*=x*norm;g[k]*=x/max(1e-300,m.all[k]-m.lost[k]);}
    // Keep the numbers near 1, and end paths that carry little.
    for(double x:g)all+=x/NL;for(int k=0;k<NL;k++){f[k]/=all;g[k]/=all;most=max(most,f[k]);}
    if(most<.25){if(r()>most/.25)break;for(double&x:f)x*=.25/most;}
    d=turn(d,c,2*PI*r());}
   for(int c=0;c<3;c++){double x=0;for(int k=0;k<NL;k++)x+=got[k]*xyz[(is+k*NS)*3+c]/NL;sum[c]+=x;sq[c]+=x*x;}}
  float*o=&out[(size_t(j)*W+i)*9];for(int c=0;c<3;c++){double a=sum[c]/spp;o[c]=a;o[c+3]=max(0.,sq[c]/spp-a*a)/spp;o[c+6]=straight[c];}}
 fwrite(out.data(),4,out.size(),stdout);
}
