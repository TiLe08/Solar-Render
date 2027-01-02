// Clouds in up to three layers. How much sky they cover and how high they float comes from the
// weather data. Where each cloud stands and its shape is modeled.
//
// This header knows nothing about the planet or the renderer. engine/skies.py turns the files in
// library/clouds into the numbers of a Layer.
//
// Heaps (cumulus) and storms were grown by a weather model from warm, moist air, see grow.cpp and
// engine/grown.py. Here they are placed, turned, mirrored and scaled. Sheets (stratus, altocumulus) are
// cells of rising air with thin seams, lenses are stacked smooth plates over a mountain wave.
// All are baked as a distance field on a coarse tiled grid, which finds them and carries the light. The
// ray reads the grown clouds at full detail and adds bumps finer than their cells.
// Ice clouds (cirrus) stay a thin streaky veil.
#pragma once
#include "air.hpp"
#include "ice.hpp"
#include <cstdio>
#include <functional>
#include <string>
namespace clouds{
struct Volume{ // Tiled noise. A volume is 8 cells wide and holds finer octaves too, so that one look brings several.
 static constexpr int T=128,C=8;
 vector<float> bump,soft;         // One octave each: round bumps with sharp creases, and smooth hills.
 vector<uint8_t> puff,wisp;       // Three octaves each, spread evenly from 0 to 1. puff is 0 in the middle of a lobe and 1 in the creases, wisp is 0 along thin combed threads.
 vector<V> flow;                  // Swirls without sources: carries things along as moving air does.
 static size_t place(int i,int j,int k){return (size_t(k&(T-1))*T+(j&(T-1)))*T+(i&(T-1));}
 static float worley(V p,int m,uint32_t seed){ // Squared distance to the nearest of the scattered points, m cells to a tile.
   int a=std::floor(p.x),b=std::floor(p.y),c=std::floor(p.z);float best=9;auto id=[&](int i,int j,int k){return uint32_t((i&(m-1))+m*((j&(m-1))+m*(k&(m-1))));};
   for(int r=-1;r<=1;r++)for(int q=-1;q<=1;q++)for(int o=-1;o<=1;o++){
     uint32_t h=scramble(id(a+o,b+q,c+r),seed);float u=a+o+unit(h)-p.x,v=b+q+unit(scramble(h))-p.y,w=c+r+unit(scramble(h+77))-p.z;best=std::min(best,u*u+v*v+w*w);}
   return best;
 }
 static float hills(V p,int m,uint32_t seed){
   float X=std::floor(p.x),Y=std::floor(p.y),Z=std::floor(p.z);int a=X,b=Y,c=Z;float u=smooth(p.x-X),v=smooth(p.y-Y),w=smooth(p.z-Z);
   auto g=[&](int i,int j,int k){return unit(scramble(uint32_t(((a+i)&(m-1))+m*(((b+j)&(m-1))+m*((c+k)&(m-1)))),seed));};
   return mix(mix(mix(g(0,0,0),g(1,0,0),u),mix(g(0,1,0),g(1,1,0),u),v),mix(mix(g(0,0,1),g(1,0,1),u),mix(g(0,1,1),g(1,1,1),u),v),w);
 }
 static vector<uint8_t> level(const vector<float> &a){ // Every value gets the share of the volume that lies below it.
   vector<float> some;for(size_t i=0;i<a.size();i+=37)some.push_back(a[i]);std::sort(some.begin(),some.end());vector<uint8_t> out(a.size());
   #pragma omp parallel for
   for(size_t i=0;i<a.size();i++)out[i]=255.f*(std::lower_bound(some.begin(),some.end(),a[i])-some.begin())/some.size();
   return out;
 }
 void make(uint32_t seed){
   size_t n=size_t(T)*T*T;bump.resize(n);soft.resize(n);flow.resize(n);vector<float> a(n),b(n),pot[3];for(auto &q:pot)q.resize(n);
   #pragma omp parallel for schedule(dynamic)
   for(int k=0;k<T;k++)for(int j=0;j<T;j++)for(int i=0;i<T;i++){
     V p=V{i+.5f,j+.5f,k+.5f}*(float(C)/T);size_t q=place(i,j,k);float w=worley(p,8,seed);bump[q]=1-std::min(1.2f,w);soft[q]=hills(p,8,seed+9);
     a[q]=.56f*std::sqrt(w)+.28f*std::sqrt(worley(p*2,16,seed+1))+.16f*std::sqrt(worley(p*4,32,seed+2));
     for(int c=0;c<3;c++)pot[c][q]=hills(p,8,seed+20+c)+.42f*hills(p*2,16,seed+30+c);
   }
   #pragma omp parallel for
   for(int k=0;k<T;k++)for(int j=0;j<T;j++)for(int i=0;i<T;i++){ // The curl of a random field has no divergence.
     auto d=[&](int c,int x,int y,int z){return (pot[c][place(i+x,j+y,k+z)]-pot[c][place(i-x,j-y,k-z)])*(.5f*T/C);};
     flow[place(i,j,k)]=V{d(2,0,1,0)-d(1,0,0,1),d(0,0,0,1)-d(2,1,0,0),d(1,1,0,0)-d(0,0,1,0)};
   }
   #pragma omp parallel for schedule(dynamic)
   for(int k=0;k<T;k++)for(int j=0;j<T;j++)for(int i=0;i<T;i++){ // Drawn out by the flow for a while, smooth lumps become threads.
     V p=V{i+.5f,j+.5f,k+.5f}*(float(C)/T);for(int t=0;t<5;t++)p+=swirl(p)*.13f;
     auto ridge=[](float h){return std::abs(2*h-1);};
     b[place(i,j,k)]=.55f*ridge(hills(p,8,seed+40))+.29f*ridge(hills(p*2,16,seed+41))+.16f*ridge(hills(p*4,32,seed+42));
   }
   puff=level(a);wisp=level(b);
 }
 template<class A> static auto look(const vector<A> &a,V p){ // p counts cells.
   p=p*(float(T)/C);float x=std::floor(p.x),y=std::floor(p.y),z=std::floor(p.z);int i=int(x)&(T-1),j=int(y)&(T-1),k=int(z)&(T-1);
   float u=p.x-x,v=p.y-y,w=p.z-z;int I=(i+1)&(T-1),J=(j+1)&(T-1),K=(k+1)&(T-1);
   using B=std::conditional_t<std::is_same_v<A,V>,V,float>;auto g=[&](int p,int q,int r){return B(a[(size_t(r)*T+q)*T+p]);};
   return mix(mix(mix(g(i,j,k),g(I,j,k),u),mix(g(i,J,k),g(I,J,k),u),v),mix(mix(g(i,j,K),g(I,j,K),u),mix(g(i,J,K),g(I,J,K),u),v),w);
 }
 float at(const vector<float> &a,V p)const{return look(a,p);}
 float at(const vector<uint8_t> &a,V p)const{return look(a,p)*(1/255.f);}
 V swirl(V p)const{return look(flow,p);}
};
// ext: extinction inside a heap, or the mean optical depth of a sheet over its thickness.
// cell: widest heap or tower, width of one cell of a sheet, or length of the streaks.
enum Kind{HEAPS,SHEET,ICE,STORM,LENS};
// A cloud from the library: distance to its surface, its water, and the rain under it. One byte each.
struct Grown{
 int kind,nx,ny,nz;float dx;vector<uint8_t> dist,water,rain;
 float wide()const{return .5f*(nx+ny-18)*dx;}float tall()const{return (nz-9)*dx;}
 // p in m from the middle of the base. Returns the distance in m, positive inside, and the water in g/m3.
 float at(V p,float *q=nullptr)const{
   float x=p.x/dx+.5f*nx-.5f,y=p.y/dx+.5f*ny-.5f,z=std::max(0.f,p.z/dx-.5f),out=0; // Beyond the box the distance goes on growing.
   float X=std::clamp(x,0.f,nx-1.001f),Y=std::clamp(y,0.f,ny-1.001f),Z=std::min(z,nz-1.001f);out=std::abs(x-X)+std::abs(y-Y)+(z-Z);
   int i=X,j=Y,k=Z;float u=X-i,v=Y-j,w=Z-k;size_t a=(size_t(k)*ny+j)*nx+i,up=size_t(nx)*ny;
   auto s=[&](const vector<uint8_t> &f){const uint8_t *g=&f[a],*h=g+up;return mix(mix(mix(float(g[0]),float(g[1]),u),mix(float(g[nx]),float(g[nx+1]),u),v),mix(mix(float(h[0]),float(h[1]),u),mix(float(h[nx]),float(h[nx+1]),u),v),w);};
   if(q)*q=out>0?0:8*sq(s(water)/255);return ((s(dist)-128)/8-out)*dx;
 }
};
struct Place{int what;float x,y,c,s,size,flip,high;}; // Where one stands on the grid. high stretches it upright.
struct Layer{float base,thick,cover,ext,cell;int kind;
 float low=.3f,high=.72f; // Height of a heap over its width.
 int shape=0;             // Which grown storm, counted from 1. 0 lets the seed choose.
 float lumpy=1;           // How much the noise eats away. 0 is smooth.
 float fluff=1,skin=100;  // Width in m over which a cloud thins out toward its rim, and a factor for it.
 float swirl=0;           // Sheets: how long eddies have folded it. 1 gives the curls between the belts of Jupiter.
 float shear=0;           // Sheets: how far the wind has slid the north over the south, 1 for a slant of 45 degrees. Whole numbers, so the tiles fit.
 float wave=0,crest=0;    // Sheets: length in m and strength of waves that run along the wind.
 float wispy=0;           // Above 0 more combed threads, below 0 more round billows.
 V tint{1,1,1};           // Color left after one scattering. White for water and clean ice. Light that is scattered often takes more of it.
 float rain=0;            // Extinction per m of what falls out of it.
 float snow=0,virga=0;    // 1 if it falls as snow. Share that dries up on the way down.
 float x=0,y=0;           // Where the first storm or lens stands, in m from the camera. 0 0 leaves it to chance.
 float halo=0;            // Ice: share of clear crystals, which make rings and sundogs.
 float cut=0,span=.45f;
 int n=0,nz=0;float found=-1,dx=50,dz=40,grain=100;vector<Place> stand;vector<vector<uint16_t>> near;vector<float> water,feed;static constexpr int TILES=48;
 vector<float> dist,up,down,wet,matter,open;vector<vector<float>> sun;};
using Glow=std::function<V(V)>; // Light of lightning around a place.
struct Result{V light;float through=1,far=0;};
struct Sky{
 vector<Grown> library;
 void open(const std::string &name){ // Written by engine/grown.py.
   FILE *f=std::fopen(name.c_str(),"rb");if(!f)return;int h[4];Grown g;
   while(std::fread(h,4,4,f)==4&&std::fread(&g.dx,4,1,f)==1){g.kind=h[0];g.nx=h[1];g.ny=h[2];g.nz=h[3];size_t n=size_t(g.nx)*g.ny;g.dist.resize(n*g.nz);g.water.resize(n*g.nz);g.rain.resize(n);
     if(std::fread(g.dist.data(),1,n*g.nz,f)!=n*g.nz||std::fread(g.water.data(),1,n*g.nz,f)!=n*g.nz||std::fread(g.rain.data(),1,n,f)!=n)break;library.push_back(g);}
   std::fclose(f);
 }
 // Distance and water of the grown clouds at a place on the grid.
 float grown(const Layer &l,V q,float *water)const{
   float size=l.n*l.dx;auto fold=[&](float x){x=std::fmod(x,size);return x<0?x+size:x;};float x=fold(q.x),y=fold(q.y),best=-6*l.dx;if(water)*water=0;
   int t=std::min(l.TILES-1,int(y/size*l.TILES))*l.TILES+std::min(l.TILES-1,int(x/size*l.TILES));
   for(int k:l.near[t]){const Place &p=l.stand[k];float a=x-p.x,b=y-p.y;a-=size*std::round(a/size);b-=size*std::round(b/size);
     float w=0,d=library[p.what].at(V{(a*p.c+b*p.s)/p.size,(b*p.c-a*p.s)*p.flip/p.size,q.z/(p.size*p.high)},water?&w:nullptr)*p.size*std::min(1.f,p.high);if(d>best){best=d;if(water)*water=w;}}
   return best;
 }
 vector<Layer> layers;Volume noise;const Noise *flat=nullptr;double R=6371000;V wind{1,0,0};float ox=0,oy=0,pixel=.0005f;
 // Optional hot condensate model, in metres above the bottom of the atmosphere.
 struct Fall {float depth=0,drift=0,tau=0;};
 Fall fall;
 vector<V> emission;
 float topOfAir=1;
 V thermal(float h) const {
   if(emission.empty())return {};
   float z=sat(h/topOfAir)*(emission.size()-1);
   size_t i=std::min(size_t(z),emission.size()-2);
   return mix(emission[i],emission[i+1],z-i);
 }
 vector<air::Source> src;V ambient,floor;vector<ice::Halo> halos;float speed=5;const air::Air *a=nullptr;Glow flash;
 // Place on the grid. The slow bend keeps the tiles from repeating visibly toward the horizon.
 V place(V p)const{return {p.x+5000*flat->fractal(p.x/70000+5,p.y/70000,2),p.y+5000*flat->fractal(p.x/70000,p.y/70000+9,2),p.z};}
 static float grid(const Layer &l,const vector<float> &a,V q){ // q.z counts from the base.
   float x=q.x/l.dx,y=q.y/l.dx,z=std::clamp(q.z/l.dz-.5f,0.f,l.nz-1.001f),X=std::floor(x),Y=std::floor(y);int k=z;float u=x-X,v=y-Y,w=z-k;
   auto fold=[&](float X){int i=int(X)%l.n;return i<0?i+l.n:i;};
   int i=fold(X),j=fold(Y),I=i+1==l.n?0:i+1,J=j+1==l.n?0:j+1;const float *lo=&a[size_t(k)*l.n*l.n],*hi=lo+size_t(l.n)*l.n;
   auto s=[&](const float *f){return mix(mix(f[size_t(j)*l.n+i],f[size_t(j)*l.n+I],u),mix(f[size_t(J)*l.n+i],f[size_t(J)*l.n+I],u),v);};
   return mix(s(lo),s(hi),w);
 }
 // A storm with a given place stands alone. The tiles of its grid do not repeat.
 static bool absent(const Layer &l,V p){float reach=.48f*l.n*l.dx;return l.kind==STORM&&(l.x!=0||l.y!=0)&&(std::abs(p.x-l.x)>reach||std::abs(p.y-l.y)>reach);}
 // Rough distance in m to the edge of the plan of a cloud, positive inside. p is the true place, q the place on the grid.
 float inside(const Layer &l,V p,V q,float foot,float *water=nullptr)const{
   float d=grid(l,l.dist,q);if(l.kind==HEAPS||l.kind==STORM)return carried(l,p,q,foot,d,water);
   float big=l.kind==LENS?300:l.cell*.30f,reach=std::min(.9f*l.lumpy*big,4*l.dx);if(d<-reach)return d+.6f*reach;
   float sum=0,w=big,slid=l.shear;V o{p.x,p.y,q.z};
   for(int i=0;i<9&&w>foot*1.6f;i++,w*=.52f,slid*=.55f){V c=V{o.x-slid*o.y,o.y,o.z}*(1/w)+V{i*1.7f,i*2.9f,i*.7f};sum+=w*(.55f*(noise.at(noise.soft,c)-.5f)+.30f*(noise.at(noise.bump,c)-.68f));}
   d+=sum*l.lumpy;
   if(l.kind==LENS){ // Moist and dry air lie in thin sheets, so the rim is stepped, and the wind frays it a little.
     float wide=flat->fractal(p.x/2600,p.y/2600,3),level=q.z/(.055f*l.thick)+1.2f*wide;
     d+=l.thick*(.035f*(*flat)(level,3.7f)+.02f*(*flat)(level*2.7f,9.1f)+.06f*wide);
   }
   return d;
 }
 // Grown clouds. Eddies smaller than their cells of 15 to 100 m push the air about like smoke.
 float carried(const Layer &l,V p,V q,float foot,float d,float *water)const{
   float grain=l.grain,far=1.8f*l.dx+grain+l.skin;if(d<-far)return d+.5f*far;
   if(foot>.12f*l.dx){if(water)*water=grid(l,l.water,q);return d;} // Seen from far away, the coarse copy will do.
   V o{p.x,p.y,q.z},shift{};float w=9*grain;
   for(int i=0;i<2&&w>foot*2;i++,w*=.33f)shift+=noise.swirl(o*(1/w)+V{i*2.3f,i*5.1f,i*1.7f})*(.10f*w*l.lumpy);
   return grown(l,{q.x+shift.x,q.y+shift.y,std::max(0.f,q.z+shift.z*std::min(1.f,q.z/(2*grain)))},water);
 }
 struct Bit{float ext=0,core=0,away=0;}; // Extinction per m, how deep inside the plan of the cloud (0 to 1), and a distance that is surely clear.
 // The matter itself. The plan thins out toward its rim over the width of the skin. Noise eats into it from there: where the cloud
 // is thick and wet it leaves round billows, where it is mixed with dry air only combed threads are left. After the up-res step of
 // Nubis (Schneider, SIGGRAPH 2017 and 2023, "Advances in Real-Time Rendering"), fed with the water of the grown clouds.
 Bit matter(const Layer &l,V p,V q,float foot)const{
   Bit b;float wet=.5f,d=inside(l,p,q,foot,&wet),skin=l.skin;if(d<-.25f*skin){b.away=(-d-.23f*skin)*.7f;return b;}
   V o{p.x,p.y,q.z};bool heap=l.kind==HEAPS||l.kind==STORM;float h=q.z/l.thick;
   float loose=noise.at(noise.soft,o*(1/(7*skin))+V{.3f,.8f,.1f}),plan=sat((d+.25f*skin)/(skin*(.55f+1.1f*loose)));if(plan<=0){b.away=.1f*skin;return b;}
   float ice=l.kind==STORM?step(.62f,.85f,h):0,round=heap?sat(.10f+1.5f*wet)*mix(1.f,.25f,ice):.5f;round=sat(round+1.2f*(loose-.5f)-l.wispy);
   // Three looks bring nine octaves. The threads are drawn out along the wind and lean with it.
   float w=l.kind==SHEET?std::min(1.5f*skin,.5f*l.cell):2.4f*skin,sum=0,all=0,gain=1;V along{wind.x,wind.y,0};float reach=o.dot(along);V s=o+along*(-.55f*reach*(.4f+.6f*ice)+.5f*q.z);
   for(int i=0;i<3;i++,w*=.19f,gain*=.36f){
     float seen=sat(w/(2.2f*foot)-.5f);all+=gain;if(seen<=0){sum+=.5f*gain;continue;}
     V c{i*1.7f,i*2.9f,i*.7f};float n=0;
     if(round>.02f)n+=round*noise.at(noise.puff,o*(1/w)+c);
     if(round<.98f)n+=(1-round)*noise.at(noise.wisp,s*(1/(1.25f*w))+c);
     sum+=gain*mix(.5f,n,seen);
   }
   float eat=sat(1.25f*(sum/all)-.125f)*l.lumpy*.93f;eat=std::min(eat,.96f);
   float left=sat((plan-eat)/(1-eat)),mist=.03f*plan*plan*(1-eat); // Between the shreds hangs a little mist.
   float full=heap?std::min(2.6f,.16f+3.2f*wet)*mix(1.f,.35f,ice):1;
   if(heap){float low=(.02f+.05f*loose)*std::min(l.thick,2500.f);full*=step(-.2f*low,low,q.z-low*(.6f*eat));} // One level where the vapor condenses, but not cut with a knife.
   b.ext=l.ext*full*(std::pow(left,mix(1.7f,1.15f,round))+mist);b.core=plan;return b;
 }
 float streaks(const Layer &l,V p)const{
   float u=(p.x*wind.x+p.y*wind.y)/l.cell,v=(p.y*wind.x-p.x*wind.y)/l.cell,w=flat->fractal(u*.6f+3,v*.6f+ox,3);
   return .5f+.5f*(.65f*flat->fractal(u*.35f+.8f*w,v*1.9f+1.3f*w+oy,6,.58f)+.35f*flat->fractal(u*.25f+9,v*.25f+4,3));
 }
 float veil(const Layer &l,V p)const{
   float tau=sat((streaks(l,p)-l.cut)/l.span*.8f)*l.ext*l.thick,u=p.x*wind.x+p.y*wind.y,v=p.y*wind.x-p.x*wind.y; // Even a full veil has threads and folds.
   return tau*std::max(.15f,1+.55f*flat->fractal(u/21000+ox,v/2600+.9f*flat->fractal(u/9000,v/9000+4,3),6,.62f)+.5f*flat->fractal(u/40000+3,v/26000,3));
 }
 // Share of the sky with cloud straight overhead.
 float covered(const Layer &l)const{
   constexpr int m=96;int hit=0;
   #pragma omp parallel for reduction(+:hit)
   for(int k=0;k<m*m;k++){V p{(k%m+.5f)*l.n*l.dx/m,(k/m+.5f)*l.n*l.dx/m,0};float tau=0;
     for(int z=0;z<l.nz&&tau<.3f;z++){p.z=(z+.5f)*l.dz;tau+=matter(l,p,p,.5f*l.dx).ext*l.dz;}hit+=tau>=.3f;}
   return float(hit)/(m*m);
 }
 // Heaps and storms: choose grown clouds and stand them on the grid.
 void heaps(Layer &l,Rng r,float share){
   bool storm=l.kind==STORM;l.dx=storm?std::max(200.f,l.thick/55):std::max(50.f,l.cell/60);l.dz=storm?std::max(150.f,l.thick/80):std::max(40.f,l.thick/90);l.n=storm?448:640;l.nz=std::ceil(l.thick/l.dz)+1;int n=l.n;float size=n*l.dx;
   l.stand.clear();l.near.assign(l.TILES*l.TILES,{});vector<char> mask(size_t(n)*n);size_t covered=0,want=share*mask.size();vector<int> fit;double grains=0;
   bool towers=!storm&&.5f*(l.low+l.high)>.85f;for(size_t i=0;i<library.size();i++)if(library[i].kind==(storm?2:towers?1:0))fit.push_back(i);
   if(storm&&l.shape>0&&l.shape<=int(fit.size()))fit={fit[l.shape-1]};
   if(fit.empty()){l.dist.assign(size_t(n)*n*l.nz,-l.dx*6);l.water.assign(l.dist.size(),0);return;}
   // Many small clouds, few large ones. New ones prefer the neighborhood of old ones.
   float small=std::max(.20f*l.cell,std::min(450.f,.7f*l.cell)),large=std::max(400.f,l.cell),blown=std::atan2(wind.y,wind.x);vector<int> deck;
   for(int tries=0;covered<want&&tries<20000&&l.stand.size()<60000;tries++){
     float D=small*std::pow(large/small,std::pow(r(),1.25f));
     V c{r()*size,r()*size,0};if(!l.stand.empty()&&r()<.55f){const Place &o=l.stand[size_t(r()*l.stand.size())%l.stand.size()];float g=6.2832f*r(),e=(.9f+1.6f*r())*(D+900);c={o.x+e*std::cos(g),o.y+e*std::sin(g),0};}
     if(l.stand.empty()&&(l.x!=0||l.y!=0))c=place({l.x,l.y,0});
     // Take one whose own size is near, so that eddies keep their natural size. No cloud twice before all had their turn.
     if(deck.empty()){deck=fit;for(size_t i=deck.size()-1;i>0;i--)std::swap(deck[i],deck[size_t(r()*(i+1))]);}
     size_t best=0;if(!storm)for(size_t i=1;i<deck.size()&&i<4;i++)if(std::abs(std::log(library[deck[i]].wide()/D))<std::abs(std::log(library[deck[best]].wide()/D)))best=i;
     int what=deck[best];deck.erase(deck.begin()+best);const Grown &g=library[what];
     float s=storm?.97f*l.thick/g.tall():D/g.wide(),high=storm?1:mix(.85f,1.15f,r());high*=std::min(1.f,.96f*l.thick/(g.tall()*s*high));
     float a=blown+(storm?0:(r()-.5f)*1.3f);Place p{what,c.x-size*std::floor(c.x/size),c.y-size*std::floor(c.y/size),std::cos(a),std::sin(a),s,r()<.5f?-1.f:1.f,high};
     int id=l.stand.size();l.stand.push_back(p);grains+=g.dx*s;float reach=.5f*std::hypot(float(g.nx),float(g.ny))*g.dx*s+2*l.dx,tile=size/l.TILES;
     int X=reach/tile+1;for(int j=-X;j<=X;j++)for(int i=-X;i<=X;i++){int u=int(p.x/tile)+i,v=int(p.y/tile)+j;auto &t=l.near[(((v%l.TILES)+l.TILES)%l.TILES)*l.TILES+((u%l.TILES)+l.TILES)%l.TILES];if(t.empty()||t.back()!=id)t.push_back(id);}
     int span=reach/l.dx+1,x0=p.x/l.dx,y0=p.y/l.dx;size_t more=0; // Count the sky it hides.
     #pragma omp parallel for reduction(+:more)
     for(int j=y0-span;j<=y0+span;j++)for(int i=x0-span;i<=x0+span;i++){size_t at=size_t(((j%n)+n)%n)*n+((i%n)+n)%n;if(mask[at])continue;float x=i*l.dx-p.x,y=j*l.dx-p.y;
       for(float z=.5f*l.dz;z<l.thick;z+=l.dz)if(g.at({(x*p.c+y*p.s)/s,(y*p.c-x*p.s)*p.flip/s,z/(s*p.high)})>0){mask[at]=1;more++;break;}}
     covered+=more;if(storm&&(l.x!=0||l.y!=0))break;
   }
   l.grain=grains/std::max<size_t>(1,l.stand.size());l.skin=l.fluff*(storm?4.5f:towers?4.5f:5.f)*l.grain;l.dist.resize(size_t(n)*n*l.nz);l.water.resize(l.dist.size());
   #pragma omp parallel for schedule(dynamic,4)
   for(int j=0;j<n;j++)for(int i=0;i<n;i++)for(int k=0;k<l.nz;k++){size_t at=(size_t(k)*n+j)*n+i;l.dist[at]=std::max(-l.dx*6,grown(l,{i*l.dx,j*l.dx,(k+.5f)*l.dz},&l.water[at]));}
 }
 static float plateau(V p,V q){ // Rough distance to the surface of an ellipsoid, positive inside.
   V a{p.x/q.x,p.y/q.y,p.z/q.z},b{a.x/q.x,a.y/q.y,a.z/q.z};float k=a.len();return k<1e-4f?std::min({q.x,q.y,q.z}):k*(1-k)/std::max(1e-9f,b.len());
 }
 // Stacked lens clouds in the lee of a mountain.
 void lenses(Layer &l,Rng r,float share){
   l.n=640;l.dx=std::max(50.f,l.cell/60);l.dz=l.thick/40;l.nz=42;int n=l.n;float size=n*l.dx;l.dist.assign(size_t(n)*n*l.nz,-l.dx*6);
   int count=std::max(1,int(share*size*size/(.55f*l.cell*l.cell)+.5f));float a=std::atan2(wind.x,wind.y);
   for(int c=0;c<count;c++){
     V o{r()*size,r()*size,0};if(!c&&(l.x!=0||l.y!=0))o=place({l.x,l.y,0});
     int plates=1+int(r()*3.6f);float room=l.thick*.9f/plates;
     for(int k=0;k<plates;k++){
       float w=l.cell*(.18f+.24f*r());V q{w*(.55f+.25f*r()),w*(1.2f+.7f*r()),room*(.32f+.30f*r())},m{o.x+l.cell*.22f*(r()-.5f),o.y+l.cell*.22f*(r()-.5f),l.thick*.05f+room*(k+.5f)};
       int X=2.1f*w/l.dx+8,x0=std::floor(m.x/l.dx),y0=std::floor(m.y/l.dx);
       #pragma omp parallel for
       for(int z=0;z<l.nz;z++)for(int j=y0-X;j<=y0+X;j++)for(int i=x0-X;i<=x0+X;i++){
         float x=i*l.dx-m.x,y=j*l.dx-m.y,h=(z+.5f)*l.dz-m.z;h+=.18f*q.z*(sq(x/q.x)+sq(y/q.y))*2; // The edges droop.
         V p{x*std::sin(a)+y*std::cos(a),y*std::sin(a)-x*std::cos(a),h};float &d=l.dist[(size_t(z)*n+((j%n)+n)%n)*n+((i%n)+n)%n];d=std::max(d,std::max(-l.dx*6,plateau(p,q)));}
     }
   }
 }
 void sheet(Layer &l,uint32_t seed,float share){
   int cells=std::max(8,int(640/14));l.n=640;l.dx=l.cell*cells/l.n;l.dz=l.thick/12;l.nz=14;int n=l.n;vector<float> v(size_t(n)*n);
   #pragma omp parallel for
   for(int j=0;j<n;j++)for(int i=0;i<n;i++){
     float fx=i/float(n),fy=j/float(n),sx=fx,sy=fy;fx-=l.shear*fy;
     auto low=[&](float f,float z){return noise.at(noise.soft,V{fx*8*f,fy*8*f,z});}; // Whole tiles, so it wraps.
     float x=fx*cells+3.5f*(low(1,.3f)-.5f)+1.6f*(low(3,2.3f)-.5f),y=fy*cells+3.5f*(low(1,4.3f)-.5f)+1.6f*(low(3,6.3f)-.5f);
     if(l.swirl>0)for(int t=0;t<24;t++){V at{x*8/cells,y*8/cells,.7f},v=noise.swirl(at)+noise.swirl(V{at.x*3,at.y*3,3.1f})*.35f;x+=v.x*.02f*cells/8*l.swirl;y+=v.y*.02f*cells/8*l.swirl;} // Whole tiles again.
     int a=std::floor(x),b=std::floor(y);float best=9,next=9;
     for(int q=-1;q<=1;q++)for(int p=-1;p<=1;p++){uint32_t h=scramble(uint32_t(((a+p)%cells+cells)%cells+cells*(((b+q)%cells+cells)%cells)),seed);
       float e=sq(a+p+.15f+.7f*unit(h)-x)+sq(b+q+.15f+.7f*unit(scramble(h))-y);if(e<best){next=best;best=e;}else next=std::min(next,e);}
     float seam=std::sqrt(next)-std::sqrt(best);
     if(l.swirl>0){fx=x/cells;fy=y/cells;}
     v[size_t(j)*n+i]=.30f*std::min(1.f,seam*1.5f)+.75f*low(1,1.4f)+.5f*low(2,5.6f)+.30f*low(5,3.7f)+.2f*low(9,.7f);
     if(l.crest>0){ // Packets of waves with crooked crests. Whole waves per tile.
       float many=n*l.dx/l.wave,a=std::round(many*wind.x),b=std::round(many*wind.y);if(a==0&&b==0)a=1;
       auto soft=[&](float f,float z){return noise.at(noise.soft,V{sx*8*f,sy*8*f,z});};
       float phase=a*sx+b*sy+1.6f*(soft(1,2.2f)-.5f)+.7f*(soft(3,6.1f)-.5f),s=std::sin(6.2832f*phase),packet=step(.36f,.60f,soft(2,3.3f));
       v[size_t(j)*n+i]+=l.crest*(.25f+.75f*packet)*.34f*(s+.35f*s*s);}
   }
   vector<float> order=v;std::sort(order.begin(),order.end());
   l.cut=l.cover>.97f?order[0]-.25f:order[std::clamp(size_t((1-share)*order.size()),size_t(0),order.size()-1)]-.03f;
   l.dist.assign(size_t(n)*n*l.nz,-l.dx*6);
   #pragma omp parallel for
   for(int k=0;k<l.nz;k++)for(size_t q=0;q<v.size();q++){
     float e=v[q]-l.cut,half=.5f*l.thick*std::pow(sat(e/.65f),.7f),z=(k+.5f)*l.dz-.4f*l.thick;
     l.dist[size_t(k)*n*n+q]=std::max(-l.dx*6,std::min(e*l.cell*.55f,(z>0?half*1.1f-z:half*.85f+z)*.8f));
   }
 }
 // Distance to the nearest column with cloud, for long steps through clear air.
 static void clearing(Layer &l,const vector<float> &ext){
   int n=l.n;size_t floor=size_t(n)*n;l.matter=ext;l.open.assign(floor,1e9f);for(size_t i=0;i<ext.size();i++)if(ext[i]>0||l.dist[i]>-.5f*l.skin)l.open[i%floor]=0;
   auto pass=[&](int i,int j,int s){float &o=l.open[size_t(j)*n+i];auto g=[&](int a,int b){return l.open[size_t((j+s*b+n)%n)*n+(i+s*a+n)%n];};
     o=std::min({o,g(-1,0)+l.dx,g(0,-1)+l.dx,g(-1,-1)+1.41f*l.dx,g(1,-1)+1.41f*l.dx});};
   for(int turn=0;turn<2;turn++){for(int j=0;j<n;j++)for(int i=0;i<n;i++)pass(i,j,1);for(int j=n-1;j>=0;j--)for(int i=n-1;i>=0;i--)pass(i,j,-1);}
 }
 // Optical depth from every grid point out of the layer along one direction.
 vector<float> sweep(const Layer &l,const vector<float> &ext,V s)const{
   if(std::abs(s.z)<.03f)s.z=s.z<0?-.03f:.03f;
   vector<float> out(ext.size());int n=l.n,dir=s.z>0?1:-1;float run=l.dz/std::abs(s.z);V move=s*run;
   int parts=std::clamp(int(std::ceil(std::max(std::abs(move.x),std::abs(move.y))/l.dx)),1,40);
   for(int c=1;c<=l.nz;c++){
     int k=dir>0?l.nz-c:c-1;bool edge=k+dir<0||k+dir>=l.nz;
     #pragma omp parallel for
     for(int j=0;j<n;j++)for(int i=0;i<n;i++){
       V p{i*l.dx,j*l.dx,(k+.5f)*l.dz};float tau=0;
       if(edge)tau=ext[(size_t(k)*n+j)*n+i]*run*.5f;
       else{for(int q=0;q<parts;q++)tau+=grid(l,ext,p+move*((q+.5f)/parts))*run/parts;tau+=grid(l,out,p+move);}
       out[(size_t(k)*n+j)*n+i]=tau;
     }
   }
   return out;
 }
 // 25 numbers per layer, in the order of the struct.
 void read(const vector<double> &q){
   for(size_t i=0;i+24<q.size();i+=25){Layer l;l.base=q[i];l.thick=q[i+1];l.cover=q[i+2];l.ext=q[i+3];l.cell=q[i+4];l.kind=q[i+5];l.low=q[i+6];l.high=q[i+7];l.lumpy=q[i+8];
     l.rain=q[i+9];l.snow=q[i+10];l.virga=q[i+11];l.x=q[i+12];l.y=q[i+13];l.halo=q[i+14];l.shape=q[i+15];l.wispy=q[i+16];l.fluff=q[i+17];l.tint={float(q[i+18]),float(q[i+19]),float(q[i+20])};l.swirl=q[i+21];l.shear=std::round(q[i+22]);l.wave=q[i+23];l.crest=q[i+24];l.skin=l.fluff*(l.kind==LENS?.15f:.55f)*l.thick;layers.push_back(std::move(l));}
 }
 void init(const Noise &f,uint32_t seed){
   flat=&f;noise.make(seed);float clear=0;for(auto &l:layers)if(l.kind==ICE)clear=std::max(clear,l.halo);
   if(clear>0)for(size_t s=0;s<src.size()&&s<2;s++){halos.emplace_back();if(src[s].dir.z>-.05f&&src[s].power>1e-9f)halos.back().make(src[s].dir,.30f,.20f,seed+s);}
  ox=unit(scramble(seed+5))*7;oy=unit(scramble(seed+6))*7;
   for(auto &l:layers){
     if(l.kind==ICE){ // The threshold that covers the requested share of the sky.
       constexpr int m=110;vector<float> top(m*m);
       #pragma omp parallel for
       for(int j=0;j<m;j++)for(int i=0;i<m;i++)top[j*m+i]=streaks(l,{(i-m/2)*l.cell*.21f,(j-m/2)*l.cell*.21f,0});
       std::sort(top.begin(),top.end());l.cut=top[std::clamp(int((1-l.cover)*m*m),0,m*m-1)]-(l.cover>.97f?.6f*l.span:0)-.02f;continue;
     }
     // Fine bumps add and take away cloud at the edges. Aim again until the count is right.
     float share=l.cover;Rng dice{scramble(seed+21+uint32_t(&l-&layers[0]))};
     for(int turn=0;turn<(l.kind==HEAPS?3:5);turn++){
       if(l.kind==SHEET)sheet(l,seed+31,share);else if(l.kind==LENS)lenses(l,dice,share);else heaps(l,dice,share);
       l.found=covered(l);if(l.cover>.97f||l.kind>=STORM)break; // Storms and lenses come in whole numbers.
       float miss=l.cover-l.found;if(std::abs(miss)<(l.kind==SHEET?.02f:.02f+.1f*l.cover)||turn==4||(l.kind==HEAPS&&turn==2))break;
       share=std::clamp(share+miss,.005f,.995f);
     }
     vector<float> ext(l.dist.size());size_t floor=size_t(l.n)*l.n;
     #pragma omp parallel for schedule(dynamic,4)
     for(int j=0;j<l.n;j++)for(int k=0;k<l.nz;k++)for(int i=0;i<l.n;i++){V q{i*l.dx,j*l.dx,(k+.5f)*l.dz};ext[(size_t(k)*l.n+j)*l.n+i]=matter(l,q,q,.5f*l.dx).ext;}
     if(l.kind==SHEET){ // Bring the mean optical depth under the cloudy part to the value from the record.
       double sum=0,open=0;
       #pragma omp parallel for reduction(+:sum,open)
       for(size_t q=0;q<floor;q++){float tau=0;for(int k=0;k<l.nz;k++)tau+=ext[k*floor+q]*l.dz;sum+=tau;open+=tau>.05f;}
       float gain=l.ext*l.thick*open/std::max(1e-6,sum);l.ext*=gain;for(float &x:ext)x*=gain;
     }
     if(fall.depth>0&&l.kind==STORM){
       // Use the cloud's own optical depth below the anvil as a
       // proxy for the local supply of precipitating particles.
       l.feed.assign(floor,0);
       for(int k=0;k<l.nz/2;k++)for(size_t q=0;q<floor;q++)
         l.feed[q]+=ext[k*floor+q]*l.dz;
       float peak=*std::max_element(l.feed.begin(),l.feed.end());
       for(float &v:l.feed)v=std::sqrt(v/std::max(peak,1.e-6f));
     }
     if(l.rain>0){ // It rains where the cloud is deep.
       l.wet.assign(floor,0);bool map=l.kind==STORM||(l.kind==HEAPS&&!l.stand.empty()&&library[l.stand[0].what].kind==1); // Grown towers know where they rain.
       for(size_t q=0;q<floor;q++){
         if(map){for(auto &t:l.stand){const Grown &g=library[t.what];float x=(q%l.n)*l.dx-t.x,y=(q/l.n)*l.dx-t.y,size=l.n*l.dx;x-=size*std::round(x/size);y-=size*std::round(y/size);
           int i=std::floor((x*t.c+y*t.s)/(t.size*g.dx)+.5f*g.nx),j=std::floor((y*t.c-x*t.s)*t.flip/(t.size*g.dx)+.5f*g.ny);if(i>=0&&j>=0&&i<g.nx&&j<g.ny)l.wet[q]=std::max(l.wet[q],std::pow(g.rain[size_t(j)*g.nx+i]/255.f,.63f));}continue;}
         int deep=0;for(int k=0;k<l.nz;k++)deep+=l.dist[k*floor+q]>0;l.wet[q]=l.kind==SHEET?sat(deep*.7f):step(.20f,.48f,deep/float(l.nz));}
       if(map)for(int turn=0;turn<4;turn++){int n=l.n,w=std::max(1,int((l.kind==STORM?900.f:450.f)/l.dx+.5f));vector<float> soft(floor); // Curtains of rain thin out sideways.
         #pragma omp parallel for
         for(int j=0;j<n;j++)for(int i=0;i<n;i++){float sum=0;for(int k=-w;k<=w;k++)sum+=turn&1?l.wet[size_t((j+k+n)%n)*n+i]:l.wet[size_t(j)*n+(i+k+n)%n];soft[size_t(j)*n+i]=sum/(2*w+1);}
         l.wet.swap(soft);}
     }
     clearing(l,ext);l.up=sweep(l,ext,{0,0,1});l.down=sweep(l,ext,{0,0,-1});
     for(size_t s=0;s<src.size()&&s<4;s++)l.sun.push_back(sweep(l,ext,src[s].dir));
   }
 }
 float heightOf(V p)const{return p.z+(p.x*p.x+p.y*p.y)/(2*R);}
 // Optical depth of the layers between this place and light source s. Leaves out one layer.
 float shade(V p,size_t s,const Layer *skip=nullptr)const{
   float tau=0,z=heightOf(p);V d=src[s].dir;if(s>3)return 0;
   for(auto &l:layers){
     if(&l==skip||z>l.base+l.thick||d.z<.005f)continue;
     float rise=std::max(.03f,d.z);
     if(l.kind==ICE){tau+=veil(l,p+d*((l.base-z)/rise))/std::max(.1f,d.z);continue;}
     V q=p+d*(std::max(0.f,l.base+.5f*l.dz-z)/rise);if(absent(l,q))continue;q=place(q);q.z=std::max(.5f*l.dz,z-l.base);tau+=grid(l,l.sun[s],q);
   }
   return tau;
 }
 // Scattering by cloud drops, fitted to Mie theory for drops of 5 to 50 micrometers: Jendersie and d'Eon,
 // "An Approximate Mie Scattering Function for Fog and Cloud Rendering", SIGGRAPH 2023 Talks. size is the diameter.
 static float drops(float size,float c){
   float g=std::exp(-.0990567f/(size-1.67154f)),h=std::exp(-2.20679f/(size+3.91029f)-.428934f),a=std::exp(3.62489f-8.29288f/(size+5.52825f)),w=std::exp(-.599085f/(size-.641583f)-.665888f);
   return (1-w)*lobe(std::min(g,.97f),c)+w*lobe(h,c)*(1+a*c*c)/(1+a*(1+2*h*h)/3); // The narrow peak is widened, the sky around the Sun has the rest.
 }
 static float lobe(float g,float c){return (1-g*g)/(4*PI*std::pow(1+g*g-2*g*c,1.5f));}
 bool ring(float z0,V d,float h,float &t)const{ // First distance at which the ray reaches this height.
   double A=(d.x*d.x+d.y*d.y)/(2*R),B=d.z,C=z0-h;
   if(A<1e-12){if(std::abs(B)<1e-9)return false;t=-C/B;return t>0;}
   double q=B*B-4*A*C;if(q<0)return false;q=std::sqrt(q);double a=(-B-q)/(2*A),b=(-B+q)/(2*A);t=a>0?a:b;return t>0;
 }
 // Extinction of all layers together at a place, their mean color, and how far it is to the next cloud at least.
 struct Mix{float ext=0,core=0,away=1e9f,fine=1e9f;V tint{1,1,1};};
 Mix all(V p,float slope,float foot)const{
   Mix m;float z=heightOf(p);V color{};
   for(auto &l:layers){
     if(l.kind==ICE)continue;float gap=z<l.base?l.base-z:z>l.base+l.thick?z-l.base-l.thick:-1;
     // Advect settling grains from a finite storm footprint. Drift is relative
     // to the moving cloud. Granular density tapers to zero at evaporation.
     if(fall.depth>0&&l.kind==STORM&&z<l.base+.21f*l.thick&&z>=l.base-fall.depth){
       float u=std::max(0.f,(l.base-z)/fall.depth);
       float scale=l.thick*.39f;
       V src=p-wind*(fall.drift*u);
       float a=(src.x-l.x)/scale,b=(src.y-l.y)/scale,r=std::hypot(a,b);
       m.away=std::min(m.away,std::max(scale*.025f,(r-3.f)*scale*.4f));
       if(r<3.f&&!absent(l,src)){
         float eddy=flat->fractal(a*3+u*.44f,b*3,3);
         src=src-wind*(fall.drift*u*(.5f*eddy-.2f*(1-u)));
         V q=place(src);
         float x=q.x/l.dx,y=q.y/l.dx,X=std::floor(x),Y=std::floor(y);
         int i=(int(X)%l.n+l.n)%l.n,j=(int(Y)%l.n+l.n)%l.n,I=(i+1)%l.n,J=(j+1)%l.n;
         auto supply=[&](int row){return mix(l.feed[row*l.n+i],l.feed[row*l.n+I],x-X);};
         float feed=mix(supply(j),supply(J),y-Y);
         if(feed>0){
           float fine=flat->fractal(a*20+eddy*1.6f,b*20-u*.25f,3);
           float column=feed*std::exp(std::clamp(2.f*eddy+2.f*fine,-4.f,2.f));
           float onset=step(.21f,.01f,(z-l.base)/l.thick);
           float ext=fall.tau/fall.depth*column*onset*step(1.f,.23f,u+.20f*eddy);
           m.ext+=ext;color+=l.tint*ext;
           m.fine=std::min(m.fine,scale*.022f);
         }
       }
     }
     if(gap>=0){if((z<l.base)==(slope>0)||gap<200)m.away=std::min(m.away,std::max(5.f,gap)/std::max(.02f,std::abs(slope)));else m.away=std::min(m.away,std::max(gap,3000.f));continue;}
     if(absent(l,p)){m.away=std::min(m.away,l.dx*2);continue;}
     V q=place(p);q.z=z-l.base;
     int i=int(std::floor(q.x/l.dx))%l.n,j=int(std::floor(q.y/l.dx))%l.n;if(i<0)i+=l.n;if(j<0)j+=l.n;float free=l.open[size_t(j)*l.n+i]-2*l.dx;
     if(free>0){m.away=std::min(m.away,.8f*free+l.dx*.5f);continue;}
     Bit b=matter(l,p,q,foot);if(b.ext<=0){m.away=std::min(m.away,b.away);continue;}
     m.ext+=b.ext;m.core=std::max(m.core,b.core);if(b.ext>.02f*l.ext)m.fine=std::min(m.fine,.05f*l.skin);color+=l.tint*b.ext;
   }
   if(m.fine>1e8f)m.fine=0;if(m.ext>0)m.tint=color*(1/m.ext);return m;
 }
 // Extinction from the coarse grids, good enough for shadows from farther away.
 float coarse(V p)const{
   float e=0,z=heightOf(p);for(auto &l:layers){if(l.kind==ICE||z<l.base||z>l.base+l.thick||absent(l,p))continue;V q=place(p);q.z=z-l.base;e+=grid(l,l.matter,q);}
   return e;
 }
 // Optical depth straight up and down through the layers around a place.
 // stain: what layers of colored matter overhead leave of each color. Light wanders through them and is swallowed on the way (two-stream diffusion).
 void lids(V p,float &above,float &under,V &stain)const{
   above=under=0;stain={1,1,1};float z=heightOf(p);auto left=[](float w,float t){return w>=1?1.f:std::exp(-t*std::sqrt(3*(1-w)*(1-.8f*w)));};
   for(auto &l:layers){if(l.kind==ICE||absent(l,p))continue;V q=place(p);
     if(z<l.base+l.thick){q.z=std::max(.5f*l.dz,z-l.base);float t=grid(l,l.up,q);above+=t;stain=stain*V{left(l.tint.x,t),left(l.tint.y,t),left(l.tint.z,t)};}
     if(z>l.base){q.z=std::min(l.thick,z-l.base);under+=grid(l,l.down,q);}}
 }
 // detail: 2 for the picture, 1 behind scenery, 0 for the sky dome. All layers are walked through together, so they may cut into each other.
 Result march(V o,V d,float limit,float jitter,int detail)const{
   Result out;V sum{};float T=1,far=0,weight=0,bottom=1e9f,top=-1e9f,thin=1e9f;int lights=std::min<size_t>(4,src.size());
   struct Sheet{float t;const Layer *l;};vector<Sheet> veils;
   for(auto &l:layers){
     if(l.kind!=ICE){bottom=std::min(bottom,l.base-(l.kind==STORM?fall.depth:0.f));top=std::max(top,l.base+l.thick);thin=std::min(thin,l.thick);continue;}
     float a=0;if((o.z<l.base||d.z<0)&&ring(o.z,d,l.base+.5f*l.thick,a)&&a<600000&&a<limit)veils.push_back({a,&l}); // A veil goes on to the horizon.
   }
   std::sort(veils.begin(),veils.end(),[](const Sheet &a,const Sheet &b){return a.t<b.t;});size_t next=0;
   float turn[4],one[4],two[4],three[4];for(int s=0;s<lights;s++){float c=turn[s]=d.dot(src[s].dir);one[s]=drops(18,c);two[s]=.75f*lobe(.55f,c)+.25f*lobe(-.25f,c);three[s]=.8f*lobe(.25f,c)+.2f*lobe(-.2f,c);}
   auto veiled=[&](const Sheet &v){
     const Layer &l=*v.l;V p=o+d*v.t;float tau=veil(l,p)/std::max(.08f,std::abs(d.z)+.0002f*std::sqrt(v.t));if(tau<1e-5f)return;
     V J=ambient*.6f+floor*.3f;
     for(int s=0;s<lights;s++){float w=.75f*lobe(.80f,turn[s])+.25f*lobe(-.1f,turn[s]);V k=V{1,1,1}*w;if(l.halo>0&&s<int(halos.size())&&!halos[s].map.empty())k=mix(k,halos[s].at(d)*.55f+V{1,1,1}*(.45f*w),l.halo);
       J+=a->beam(l.base,src[s].dir,src[s].power,p.x,p.y)*(k*PI+V{.08f,.08f,.08f});}
     float e=std::exp(-tau);sum+=J*l.tint*(T*(1-e));far+=v.t*T*(1-e);weight+=T*(1-e);T*=e;
   };
   float t=0,end=0;
   if(top>bottom){
     float reach=std::max(260000.f,float(2.2*std::sqrt(2*R*(top-bottom)))),lo=0,hi=0; // Where the ray is between the lowest base and the highest top.
     if(o.z<bottom){if(ring(o.z,d,bottom,lo)&&lo<reach){t=lo;end=ring(o.z,d,top,hi)?hi:reach;}}
     else if(o.z>top){if(d.z<0&&ring(o.z,d,top,lo)&&lo<reach){t=lo;end=ring(o.z,d,bottom,hi)&&hi>lo?hi:reach;}}
     else{end=reach;if(ring(o.z,d,top,hi)&&hi>0)end=std::min(end,hi);if(d.z<0&&ring(o.z,d,bottom,hi)&&hi>0)end=std::min(end,hi);}
     end=std::min({end,limit,t+reach});
   }
   float down=0;if(d.z<0&&ring(o.z,d,0,down))end=std::min(end,down); // Nothing is seen through the ground.
   if(end>t){
     constexpr int F=6;V beam[4][F],mid=o+d*(t+.3f*std::min(end-t,60000.f)); // A low Sun is red at the foot of a tower and white at its top.
     for(int s=0;s<lights;s++)for(int k=0;k<F;k++)beam[s][k]=a->beam(bottom+(top-bottom)*k/(F-1),src[s].dir,src[s].power,mid.x,mid.y);
     float wide=detail==2?1.f:detail?2.f:6.f,grit=std::clamp(thin/300,2.f,400.f);int most=detail==2?1400:detail?600:160;
     uint32_t dice=scramble(uint32_t(jitter*16777216.f)+7919u);auto roll=[&]{dice=scramble(dice+0x9e3779b9u);return unit(dice);};
     float first=t,lidA=0,lidB=0,again=-1;V stain{1,1,1};t+=jitter*grit;
     for(int i=0;i<most&&t<end&&T>.006f;i++){
       while(next<veils.size()&&veils[next].t<t)veiled(veils[next++]);
       float foot=std::max(.4f,t*pixel)*wide,least=std::max({detail?grit:grit*6,foot*1.1f,.0012f*(t-first)+.006f*std::max(0.f,t-first-std::max(150000.f,2*(top-bottom)))});V p=o+d*t;Mix m=all(p,d.z+t/float(R),foot);
       if(m.ext<=0){ // Never farther than is surely clear, or the ray wakes up deep inside a cloud.
         t+=m.away>least?std::max(least,m.away*(.75f+.25f*roll())):least*(.75f+.5f*roll());continue;}
       float dt=std::clamp(.30f/m.ext,least,std::max({least,10*grit,m.fine}))*(.9f+.2f*roll()),tau=m.ext*dt,now=t+.5f*dt;t+=dt;if(tau<1e-5f)continue;
       float z=heightOf(p);if(now>again){lids(p,lidA,lidB,stain);again=now+std::max(grit*3,.004f*now);}
       // Light that was scattered many times: sky from above, ground from below, and both from the side near a rim.
       float rim=1-.75f*m.core;V J=ambient*stain*(.60f*mix(1/(1+.12f*lidA),1.f,.26f*rim))+floor*stain*(.40f*mix(1/(1+.12f*lidB),1.f,.26f*rim));
       if(flash)J+=flash(p)*(.25f*(.35f+.65f*m.core));
       float where=std::clamp((z-bottom)/(top-bottom),0.f,.9999f)*(F-1);int k=where;V color=m.tint,deep=color*color*color;
       for(int s=0;s<lights;s++){
         V light=mix(beam[s][k],beam[s][k+1],where-k);if(light.top()<=0)continue;
         V dir=src[s].dir;float gone=0,from=0;
         if(detail)for(float step:{5.f,20.f,62.f,170.f}){float to=step*grit*1.4f,at=.5f*(from+to);gone+=(step>30?coarse(p+dir*at):all(p+dir*at,1,std::max(foot*1.2f,at*.10f)).ext)*(to-from);from=to;if(gone>30||(detail<2&&step>14))break;}
         // Soft light takes the short way down through a thick layer, not the long way along the Sun.
         float own=gone;gone+=shade(p+dir*from,s);float soft=std::min(gone,own+2.4f*lidA);
         // Orders of scattering: each generation sees the cloud thinner and forgets more of the direction (Wrenninge et al. 2013). The last term is diffusion.
         float many=.66f*std::pow(1+.16f*soft,-1.30f)*(1-.55f*std::exp(-.9f*soft-.10f*std::min(lidA,lidB)))*(.55f+.45f*sat(m.core*1.6f));
         J+=light*(color*(PI*(one[s]*std::exp(-gone)+.70f*two[s]*std::exp(-.36f*gone)))+deep*stain*(PI*.45f*three[s]*std::exp(-.12f*gone)+many));
       }
       // Absorbing fraction in local thermal equilibrium. Scattering
       // remains in J. Thin cells emit in proportion to their optical depth.
       if(!emission.empty())J+=thermal(z)*(V{1,1,1}-color);
       float f=std::exp(-tau);sum+=J*(T*(1-f));far+=now*T*(1-f);weight+=T*(1-f);T*=f;
     }
   }
   while(next<veils.size()&&T>.006f)veiled(veils[next++]);
   out.light=sum;out.through=T<.008f?0:T;out.far=weight>0?far/weight:1e6f;return out;
 }
};
}
