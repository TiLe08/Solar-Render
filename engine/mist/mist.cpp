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
constexpr int SH=200;
// Value noise on a lattice, smooth in its second derivative.
double lattice(int i,int j,int k){uint64_t h=uint64_t(uint32_t(i))*0x9E3779B1u^uint64_t(uint32_t(j))*0x85EBCA77C2B2AE63ull^uint64_t(uint32_t(k))*0xC2B2AE3D27D4EB4Full;h=(h^(h>>29))*0xbf58476d1ce4e5b9ull;h^=h>>32;return double(h&0xffffff)/0x7fffff-1;}
double noise(double x,double y,int k){double X=floor(x),Y=floor(y),u=x-X,v=y-Y;u=u*u*u*(u*(u*6-15)+10);v=v*v*v*(v*(v*6-15)+10);int i=int(X),j=int(Y);
 return (lattice(i,j,k)*(1-u)+lattice(i+1,j,k)*u)*(1-v)+(lattice(i,j+1,k)*(1-u)+lattice(i+1,j+1,k)*u)*v;}
struct Wave{double len,amp,c,s,wide;};vector<Wave> trains,billows;double windx,windy,lift,patch,cloudTop,sheet;
// How far the air has been lifted here, in m. Trains of gravity waves come and go, billows are smaller and have no rows.
double lifted(double a,double b){
 double up=0,bendA=noise(a/1.9e6+3,b/1.9e6+5,20),bendB=noise(a/7e5+1,b/7e5+8,21);int k=7;
 for(auto &w:trains){double u=a*w.c+b*w.s,v=b*w.c-a*w.s,here=noise(u/(4.5*w.len)+k*3.1,v/(6*w.len)+k*1.7,k);here=clamp(.5+1.1*here,0.,1.);
  up+=w.amp*here*sin(2*PI*u/w.len+2.6*bendA+1.1*bendB*(w.len<3e5?2:1)+1.3*noise(u/(2.5*w.len),v/(3.5*w.len),k+40));k++;}
 for(auto &w:billows){double u=a*w.c+b*w.s,v=b*w.c-a*w.s;up+=w.amp*noise(u/w.len+k*2.3,v/(w.len*w.wide)+k*4.1,k);k++;}
 return up;}
// Share of the most haze there can be. Thin flat sheets lie over each other, and each has streaks and gaps of its own: the wind
// changes with height, so what happens in one sheet says little about the next. At one height a gap is long along the wind.
double layered1(double a,double b,int k){double x=.5+.5*lattice(k,3,60),g=noise(a/2.6e6+k*7.3,b/9e5+k*3.9,61)+.6*noise(a/9e5+k*2.7,b/3.1e5+k*5.1,62);return clamp(.62*x+.38+.55*g,0.,1.);}
// Maps of all this, because every light path asks for it some hundred times. They repeat far beyond the horizon.
constexpr int MN=4096,MT=32,ML=1024;constexpr double CELL=6000,WIDE=MN*CELL;
vector<float> mapUp,mapSi,tile;vector<vector<float>> sheets;vector<float> bend;
inline double look(const vector<float>&q,int n,double a,double b){double x=(a/WIDE+.5)*n,y=(b/WIDE+.5)*n,X=floor(x),Y=floor(y),u=x-X,v=y-Y;int i=int(X)&(n-1),j=int(Y)&(n-1),I=(i+1)&(n-1),J=(j+1)&(n-1);
 return (q[size_t(j)*n+i]*(1-u)+q[size_t(j)*n+I]*u)*(1-v)+(q[size_t(J)*n+i]*(1-u)+q[size_t(J)*n+I]*u)*v;}
int tileAt(double x){return int(floor((x/WIDE+.5)*MN/MT))&(MN/MT-1);}
void maps(double top){
 mapUp.resize(size_t(MN)*MN);mapSi.resize(size_t(ML)*ML);bend.resize(size_t(ML)*ML);int T=MN/MT;tile.assign(size_t(T)*T,-1e9f);
 #pragma omp parallel for
 for(int j=0;j<MN;j++)for(int i=0;i<MN;i++)mapUp[size_t(j)*MN+i]=lifted((double(i)/MN-.5)*WIDE,(double(j)/MN-.5)*WIDE);
 for(int j=0;j<MN;j++)for(int i=0;i<MN;i++)for(int y=0;y<2;y++)for(int x=0;x<2;x++){ // The corners of a tile belong to its neighbors too.
  float&t=tile[size_t(((j-y)&(MN-1))/MT)*T+((i-x)&(MN-1))/MT];t=max(t,mapUp[size_t(j)*MN+i]);}
 sheets.resize(int(top/sheet)+4);for(auto&q:sheets)q.resize(size_t(ML)*ML);
 #pragma omp parallel for
 for(int j=0;j<ML;j++)for(int i=0;i<ML;i++){size_t n=size_t(j)*ML+i;double a=(double(i)/ML-.5)*WIDE,b=(double(j)/ML-.5)*WIDE;
  mapSi[n]=.8+.2*clamp(noise(a/1.7e6+9,b/6e5+2,70)+.6*noise(a/6e5,b/2e5,71),-1.,1.);bend[n]=.35*noise(a/3.1e6,b/2.2e6,50);
  for(size_t k=0;k<sheets.size();k++)sheets[k][n]=layered1(a,b,int(k)-1);}
}
double haze(double a,double b,double z){double q=z/sheet+look(bend,ML,a,b),K=floor(q),f=q-K;f=f*f*f*(f*(f*6-15)+10);int k=clamp(int(K)+1,0,int(sheets.size())-2);
 return 1-patch+patch*(look(sheets[k],ML,a,b)*(1-f)+look(sheets[k+1],ML,a,b)*f);}
constexpr int NL=6;                           // Wavelengths that share a path.
using S=array<double,NL>;
struct Mix{S gas,ox,si,lost,all;};           // Scattering by gas, oxides, silicates. Absorption and everything together.
vector<double> *ray,*ox,*si,*w_ox,*w_si,*na,*temp;
double at(const vector<double>&q,double z){double f=clamp(z/top,0.,1.)*(NZ-1);int i=min(int(f),NZ-2);return q[i]+(q[i+1]-q[i])*(f-i);}
double spectral(const vector<double>&q,double l){double f=clamp((l-390)/30,0.,double(NB-1));int i=min(int(f),NB-2);return q[i]+(q[i+1]-q[i])*(f-i);}
double heightOf(V p){return sqrt(p.x*p.x+p.y*p.y+(p.z+R)*(p.z+R))-R;}
struct Light{double l,ray,ext_ox,ext_si,w_ox,w_si;vector<double> gas;int b;};
struct Set{const Light*l[NL];vector<double> even,cloud;}; // Wavelengths of one path, and the largest extinction among them by shell.
Mix matter(V p,double z,const Set &L){
 Mix m;double f=clamp(z/top,0.,1.)*(NZ-1);int i=min(int(f),NZ-2);f-=i;auto at0=[&](const vector<double>&q){return q[i]+(q[i+1]-q[i])*f;};
 double up,g=at0(*ray),o=0,s=0;double reach=lift;
 if(z<cloudTop+reach){double a=p.x*windx+p.y*windy,b=p.y*windx-p.x*windy;up=look(mapUp,MN,a,b);o=at(*ox,z-up);if(o>0)o*=haze(a,b,z-up);s=at(*si,z-up);if(s>0)s*=look(mapSi,ML,a,b);}
 for(int k=0;k<NL;k++){const Light&q=*L.l[k];double a=o*q.ext_ox,b=s*q.ext_si;m.gas[k]=g*q.ray;m.ox[k]=a*q.w_ox;m.si[k]=b*q.w_si;m.lost[k]=at0(q.gas)+a-m.ox[k]+b-m.si[k];m.all[k]=m.gas[k]+m.ox[k]+m.si[k]+m.lost[k];}
 return m;}
// Distance to the next border between shells.
double border(V p,V d,double z,int k){
 double r=R+z,mu=(p.x*d.x+p.y*d.y+(p.z+R)*d.z)/r,lo=R+k*top/SH,hi=R+(k+1)*top/SH,best=1e30;
 double q=r*r*(mu*mu-1)+hi*hi;if(q>=0)best=max(0.,-r*mu+sqrt(q));
 q=r*r*(mu*mu-1)+lo*lo;if(mu<0&&q>=0)best=min(best,max(0.,-r*mu-sqrt(q)));return best;}
// Largest extinction in a shell without the lower clouds, and of the lower clouds at or above each level.
void shells(const Light&L,vector<double>&even,vector<double>&cloud){
 int pad=int(ceil(lift/top*(NZ-1)))+1;even.assign(SH,0);cloud.assign(NZ,0);
 for(int k=0;k<SH;k++){double g=0,c=0;int a=k*(NZ-1)/SH,b=(k+1)*(NZ-1)/SH+1;
  for(int i=max(0,a);i<=min(NZ-1,b);i++)g=max(g,(*ray)[i]*L.ray+L.gas[i]);
  for(int i=max(0,a-pad);i<=min(NZ-1,b+pad);i++)c=max(c,(*ox)[i]*L.ext_ox);
  even[k]=g+c+1e-16;}
 double most=0;for(int i=NZ-1;i>=0;i--){most=max(most,(*si)[i]*L.ext_si);cloud[i]=most;}}
// How far a path can go under one bound, and that bound. Tiles of the map know how high their clouds reach.
struct Set;
double stretch(V p,V d,double z,const Set&L,double&B);
V star;double cosStar;vector<double> cdf[2][NB];
vector<double> *table[2],*angles;double limb1,limb2;
double phase(int kind,int b,double c){const auto&q=*table[kind];const auto&A=*angles;double a=acos(clamp(c,-1.,1.))*180/PI;int k=clamp(int(upper_bound(A.begin(),A.end(),a)-A.begin())-1,0,NA-2);double f=(a-A[k])/(A[k+1]-A[k]);return q[b*NA+k]*(1-f)+q[b*NA+k+1]*f;}
double draw(int kind,int b,Rng&r){const auto&q=cdf[kind][b];const auto&A=*angles;double u=r();int k=clamp(int(upper_bound(q.begin(),q.end(),u)-q.begin())-1,0,NA-2);double f=(u-q[k])/max(1e-15,q[k+1]-q[k]);
 double a=cos(A[k]*PI/180),b2=cos(A[k+1]*PI/180);return a+(b2-a)*f;}
V turn(V d,double c,double phi){V a=fabs(d.z)<.9?V{0,0,1}:V{1,0,0},u=d.cross(a).unit(),v=d.cross(u);double s=sqrt(max(0.,1-c*c));return (u*(s*cos(phi))+v*(s*sin(phi))+d*c).unit();}
double planck(double l,double t){return pow(l/550,-5)/(exp(1.4387769e7/(l*t))-1);}
// Brightness across the disk: Kepler's measured limb darkening near 640 nm, carried to other colors with a gray model atmosphere.
double disk(double c,double l){if(c<cosStar)return 0;double s2=(1-c*c)/(1-cosStar*cosStar),mu=sqrt(max(0.,1-s2)),m=1-mu;
 auto t=[&](double u){return T0*pow(.75*(u+2./3),.25);};double k=1-limb1*m-limb2*m*m;
 return planck(l,t(1))*k*(planck(l,t(mu))/planck(l,t(1)))/(planck(640,t(mu))/planck(640,t(1)));}
bool inside(double z){return z>0&&z<top;}
double stretch(V p,V d,double z,const Set&L,double&B){
 int k=min(SH-1,int(z/top*SH));double s=border(p,d,z,k);B=L.even[k];double low=k*top/SH;
 if(low-lift<cloudTop){
  double a=p.x*windx+p.y*windy,b=p.y*windx-p.x*windy,da=d.x*windx+d.y*windy,db=d.y*windx-d.x*windy;constexpr double side=MT*CELL;
  double x=a/side+1e5,y=b/side+1e5;x-=floor(x);y-=floor(y);
  s=min(s,da>1e-9?(1-x)*side/da:da<-1e-9?-x*side/da:1e30);s=min(s,db>1e-9?(1-y)*side/db:db<-1e-9?-y*side/db:1e30);
  double q=low-tile[size_t(tileAt(b))*(MN/MT)+tileAt(a)];B+=L.cloud[clamp(int(floor(q/top*(NZ-1))),0,NZ-1)];}
 return s;}
// Walks to the next collision and keeps, for every wavelength, what the path carries (f) and how likely it was (g).
// 0: left the air, 1: collision, 2: reached the deep.
int walk(V &p,V d,const Set&L,int hero,Rng&r,Mix&m,S&f,S&g){
 for(int guard=0;guard<100000;guard++){
  double z=heightOf(p);if(z<=1)return 2;if(z>=top)return 0;double B,s=stretch(p,d,z,L,B),t=-log(1-r())/B;
  if(t>=s){p=p+d*(s+.5);continue;}
  p=p+d*t;z=heightOf(p);if(z<=1)return 2;if(z>=top)return 0;m=matter(p,z,L);if(r()*B<m.all[hero])return 1;
  double scale=1/max(1e-30,B-m.all[hero]);for(int q=0;q<NL;q++){double x=max(0.,B-m.all[q])*scale;f[q]*=x;g[q]*=x;}}
 return 2;}
S clear(V p,V d,const Set&L,Rng&r){
 S T;T.fill(1);for(int guard=0;guard<100000;guard++){
  double z=heightOf(p);if(z<=1)break;if(z>=top)return T;double B,s=stretch(p,d,z,L,B),t=-log(1-r())/B;
  if(t>=s){p=p+d*(s+.5);continue;}
  p=p+d*t;z=heightOf(p);if(z<=1)break;if(z>=top)return T;Mix m=matter(p,z,L);double most=0;
  for(int q=0;q<NL;q++){T[q]*=max(0.,1-m.all[q]/B);most=max(most,T[q]);}
  if(most<.08){if(r()<.5)break;for(double&x:T)x*=2;}}
 T.fill(0);return T;}
// A map without grain of what the lower clouds do to the first scattering of starlight, and where they are in view.
// It is never shown. The filter in mist.py uses it to tell crests and shadows from the noise of counted paths.
void guide(V d,double deck,Rng&r,double &light,double &seen){
 V p{0,0,eye};double t=0,most=deck+lift,z=eye;auto over=[&](V q){double a=q.x*windx+q.y*windy,b=q.y*windx-q.x*windy;return heightOf(q)-deck-look(mapUp,MN,a,b);};
 // To the top of the highest crest first, then in steps.
 double A=(R+eye)*d.z,cc=(R+eye)*(R+eye)-(R+most)*(R+most),D=A*A-cc;if(D<0||A>=0)return;t=-A-sqrt(D);double far=-A+sqrt(D);if(far<0)return;t=max(0.,t);
 double step=0;bool hit=false;for(int i=0;i<2500&&t<far;i++){double h=over(p+d*t);if(h<=0){hit=true;break;}step=max(1500.,min(.0012*t+2e3,h*1.5));t+=step;}
 if(!hit)return;double lo=max(0.,t-step),hi=t;for(int i=0;i<12;i++){double m=.5*(lo+hi);(over(p+d*m)<=0?hi:lo)=m;}
 V q=p+d*lo;z=heightOf(q);double e=4000;V up{q.x/(R+z),q.y/(R+z),(q.z+R)/(R+z)};
 auto hill=[&](double x,double y){return look(mapUp,MN,x*windx+y*windy,y*windx-x*windy);};
 double gx=(hill(q.x+e,q.y)-hill(q.x-e,q.y))/(2*e),gy=(hill(q.x,q.y+e)-hill(q.x,q.y-e))/(2*e);V n=(up-V{gx,gy,0}).unit();double mu=max(.02,-d.dot(n));seen+=1;
 constexpr int S=16;double turn0=r();for(int i=0;i<S;i++){double f=(i+.5)/S;V s=turn(star,1-f*(1-cosStar),2*PI*(i*.61803399+turn0));double m0=s.dot(n);if(m0<=0||s.dot(up)<-.02)continue;
  bool dark=false;double w=6000+6000*r();for(int k=0;k<70&&w<2e6;k++){V o=q+s*w;double zo=heightOf(o);if(zo>most)break;if(over(o)<-1500){dark=true;break;}w*=1.09;w+=3000;}
  if(!dark)light+=disk(s.dot(star),550)*phase(1,5,d.dot(s))*m0/(m0+mu)/S;}}
int main(){
 string line;while(getline(cin,line)){istringstream s(line);string k;double v;if(!(s>>k))continue;auto&q=C[k];while(s>>v)q.push_back(v);}
 int W=num("width"),H=num("height"),spp=num("spp");top=num("top");R=num("radius");eye=num("eye");T0=num("star_k");NZ=C["rayleigh"].size();NA=C["angles"].size();
 table[0]=&C["phase_ox"];table[1]=&C["phase_si"];angles=&C["angles"];limb1=num("limb1");limb2=num("limb2");
 ray=&C["rayleigh"];ox=&C["oxide"];si=&C["silicate"];temp=&C["temperature"];
 {auto&q=C["waves"];for(size_t i=0;i+2<q.size();i+=3){trains.push_back({q[i],q[i+1],cos(q[i+2]*PI/180),sin(q[i+2]*PI/180),1});lift+=q[i+1];}}
 {auto&q=C["billows"];double t=.4;for(size_t i=0;i+1<q.size();i+=2){billows.push_back({q[i],q[i+1],cos(t),sin(t),1.6});lift+=q[i+1];t=-t*.9+.05;}}
 sheet=num("sheet_m");patch=num("patchy");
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
 for(int i=0;i<NW/NL;i++){auto&e=sets[i].even;auto&c=sets[i].cloud;e.assign(SH,0);c.assign(NZ,0);vector<double> x,y;for(int k=0;k<NL;k++){sets[i].l[k]=&light[i+k*NW/NL];shells(*sets[i].l[k],x,y);for(int j=0;j<SH;j++)e[j]=max(e[j],x[j]);for(int j=0;j<NZ;j++)c[j]=max(c[j],y[j]);}}
 maps(top);const double deck=num("deck");
 auto&xyz=C["color"]; // NW rows of red, green, blue.
 double az=num("az")*PI/180,el=num("el")*PI/180,px=2*tan(num("hfov")*PI/360)/W;V F{sin(az)*cos(el),cos(az)*cos(el),sin(el)},right{cos(az),-sin(az),0},up=right.cross(F);
 vector<float> out(size_t(W)*H*11);uint64_t seed=num("seed");double cone=2*PI*(1-cosStar);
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
  float*o=&out[(size_t(j)*W+i)*11];for(int c=0;c<3;c++){double a=sum[c]/spp;o[c]=a;o[c+3]=max(0.,sq[c]/spp-a*a)/spp;o[c+6]=straight[c];}
  double a=0,b=0;const int G=6;if(deck>0)for(int q=0;q<G;q++){V d=(F+right*((i+(q+.5)/G-.5*W)*px)+up*((.5*H-j-fmod(q*.61803399+.3,1.))*px)).unit();guide(d,deck,r,a,b);}o[9]=a/G;o[10]=b/G;}
 fwrite(out.data(),4,out.size(),stdout);
}
