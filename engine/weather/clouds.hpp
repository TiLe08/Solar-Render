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
struct Volume{ // Tiled noise, 8 cells wide. Bumps are round with sharp creases between them, like cauliflower.
 static constexpr int T=128,C=8;vector<float> bump,soft;
 void make(uint32_t seed){
   bump.resize(size_t(T)*T*T);soft.resize(bump.size());auto id=[](int i,int j,int k){return uint32_t((i&7)+8*((j&7)+8*(k&7)));};
   #pragma omp parallel for schedule(dynamic)
   for(int k=0;k<T;k++)for(int j=0;j<T;j++)for(int i=0;i<T;i++){
     float x=(i+.5f)*C/T,y=(j+.5f)*C/T,z=(k+.5f)*C/T;int a=x,b=y,c=z;float best=9;
     for(int r=-1;r<=1;r++)for(int q=-1;q<=1;q++)for(int p=-1;p<=1;p++){
       uint32_t h=scramble(id(a+p,b+q,c+r),seed);float u=a+p+unit(h)-x,v=b+q+unit(scramble(h))-y,w=c+r+unit(scramble(h+77))-z;best=std::min(best,u*u+v*v+w*w);}
     float u=smooth(x-a),v=smooth(y-b),w=smooth(z-c);auto g=[&](int p,int q,int r){return unit(scramble(id(a+p,b+q,c+r),seed+9));};
     size_t n=(size_t(k)*T+j)*T+i;bump[n]=1-std::min(1.2f,best);
     soft[n]=mix(mix(mix(g(0,0,0),g(1,0,0),u),mix(g(0,1,0),g(1,1,0),u),v),mix(mix(g(0,0,1),g(1,0,1),u),mix(g(0,1,1),g(1,1,1),u),v),w);
   }
 }
 float at(const vector<float> &a,V p)const{ // p counts cells.
   p=p*(float(T)/C);float x=std::floor(p.x),y=std::floor(p.y),z=std::floor(p.z);int i=int(x)&(T-1),j=int(y)&(T-1),k=int(z)&(T-1);
   float u=p.x-x,v=p.y-y,w=p.z-z;int I=(i+1)&(T-1),J=(j+1)&(T-1),K=(k+1)&(T-1);auto g=[&](int p,int q,int r){return a[(size_t(r)*T+q)*T+p];};
   return mix(mix(mix(g(i,j,k),g(I,j,k),u),mix(g(i,J,k),g(I,J,k),u),v),mix(mix(g(i,j,K),g(I,j,K),u),mix(g(i,J,K),g(I,J,K),u),v),w);
 }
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
 float lobe=2.2f;         // Largest bump that is added, in cells of the grown cloud.
 float lumpy=1;           // Size of the bumps. 0 is smooth.
 float rain=0;            // Extinction per m of what falls out of it.
 float snow=0,virga=0;    // 1 if it falls as snow. Share that dries up on the way down.
 float x=0,y=0;           // Where the first storm or lens stands, in m from the camera. 0 0 leaves it to chance.
 float halo=0;            // Ice: share of clear crystals, which make rings and sundogs.
 float cut=0,span=.45f;
 int n=0,nz=0;float found=-1,dx=50,dz=40,grain=100;vector<Place> stand;vector<vector<uint16_t>> near;vector<float> water;static constexpr int TILES=48;
 vector<float> dist,up,down,wet;vector<vector<float>> sun;};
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
 // Rough distance in m to the edge, positive inside. p is the true place, q the place on the grid.
 float inside(const Layer &l,V p,V q,float foot,float *water=nullptr)const{
   if(absent(l,p))return -600;
   float d=grid(l,l.dist,q);if(l.kind==HEAPS||l.kind==STORM)return billow(l,p,q,foot,d,water);
   float big=l.kind==LENS?300:l.cell*.30f,reach=std::min(.9f*l.lumpy*big,4*l.dx);if(d<-reach)return d+.6f*reach;
   float sum=0,w=big;V o{p.x,p.y,q.z};
   for(int i=0;i<9&&w>foot*1.6f;i++,w*=.52f){V c=o*(1/w)+V{i*1.7f,i*2.9f,i*.7f};sum+=w*(.55f*(noise.at(noise.soft,c)-.5f)+.30f*(noise.at(noise.bump,c)-.68f));}
   d+=sum*l.lumpy;
   if(l.kind==LENS){ // Moist and dry air lie in thin sheets, so the rim is stepped, and the wind frays it a little.
     float wide=flat->fractal(p.x/2600,p.y/2600,3),level=q.z/(.055f*l.thick)+1.2f*wide;
     d+=l.thick*(.035f*(*flat)(level,3.7f)+.02f*(*flat)(level*2.7f,9.1f)+.06f*wide);
   }
   return d;
 }
 static float join(float a,float b,float k){float h=std::max(0.f,k-std::abs(a-b))/k;return std::max(a,b)+h*h*k*.25f;} // The larger one, with a soft seam.
 // Grown clouds. Their cells are 15 to 100 m wide. Eddies below that are noise: the place is pushed about like smoke, and round bumps swell where the cloud is young and thick.
 float billow(const Layer &l,V p,V q,float foot,float d,float *water)const{
   float grain=l.grain,lobe=l.lobe*grain,far=1.8f*l.dx+grain+.7f*lobe*l.lumpy;if(d<-far)return d+.5f*far;
   V o{p.x,p.y,q.z},shift{};float w=3.2f*grain;
   for(int i=0;i<3&&w>foot*1.5f;i++,w*=.45f){V c=o*(1/w)+V{i*2.3f,i*5.1f,i*1.7f};shift+=V{noise.at(noise.soft,c)-.5f,noise.at(noise.soft,c+V{3.3f,1.7f,5.2f})-.5f,.7f*(noise.at(noise.soft,c+V{6.1f,4.9f,2.4f})-.5f)}*(.55f*w*l.lumpy);}
   float wet=0;d=grown(l,{q.x+shift.x,q.y+shift.y,std::max(0.f,q.z+shift.z*std::min(1.f,q.z/(2*grain)))},&wet);if(water)*water=wet;
   if(d<-1.5f*grain-(l.lobe>3?.6f*lobe*l.lumpy:0))return d+(l.lobe>3?.6f*lobe*l.lumpy:0);
   float ice=l.kind==STORM?step(.60f,.80f,q.z/l.thick):0,firm=mix(.35f,1.f,sat(wet/.5f))*(1-.75f*ice),sum=0;w=lobe;
   if(l.lobe>3){ // Towers boil: round lobes sit on lobes, each generation about half as large, with sharp creases where they meet.
     float k=1-firm,fade=1;{float knob=smooth(1.7f*noise.at(noise.soft,o*(1/(4.5f*lobe)))-.35f);firm*=.35f+.80f*knob;d-=(.03f+.09f*knob)*lobe*l.lumpy;} // Knobbly here, smooth there.
     for(int i=0;i<8&&w>foot*2.5f;i++,w*=.52f){
       float seen=sat(w/(3*foot)-.8f);V c=o*(1/w)+shift*(.35f/w)+V{i*1.7f,i*2.9f,i*.7f};
       float ball=(.66f-std::sqrt(std::max(0.f,1-noise.at(noise.bump,c))))*w,rise=(.34f*firm*l.lumpy*seen*fade)*w;fade*=.70f; // Distance into the nearest ball, and how far balls may stand out.
       d=join(d,-join(-ball,-(d+rise),.42f*w),.05f*w);
       if(k>.02f)sum+=k*w*seen*.32f*(noise.at(noise.soft,c)-.5f);
     }
   }else
   for(int i=0;i<10&&w>foot*2.f;i++,w*=.47f){V c=o*(1/w)+shift*(.6f/w)+V{i*1.7f,i*2.9f,i*.7f};sum+=w*sat(w/(3*foot)-.6f)*std::pow(l.lobe>3?.84f:.95f,float(i))*(firm*.62f*(noise.at(noise.bump,c)-.68f)+(1-firm)*.9f*(noise.at(noise.soft,c)-.5f));}
   d+=sum*l.lumpy;
   if(ice>0){float u=p.x*wind.x+p.y*wind.y,v=p.y*wind.x-p.x*wind.y;d+=ice*(150*flat->fractal(u/7000,v/1500+q.z/2500,5,.55f)-40);} // Falling ice crystals are combed out by the wind.
   float low=8+14*flat->fractal(p.x/700+3,p.y/700,2)+(foot<40?16*(noise.at(noise.soft,o*(1/85.f))-.5f)+10*(noise.at(noise.soft,o*(1/33.f))-.5f):0);
   return std::min(d,(q.z-low)*.8f); // One level where the vapor condenses, not cut with a knife.
 }
 // Extinction per m. In grown clouds it follows their water, and the anvil is thin ice.
 float thickness(const Layer &l,float z,float d,float water)const{
   if(d<=0)return 0;
   if(l.kind==LENS)return l.ext*sat(d/(.10f*l.thick));
   if(l.kind==SHEET){float e=sat(d/(.50f*l.thick));return l.ext*1.7f*e*std::sqrt(e);}
   float ice=l.kind==STORM?step(.60f,.80f,z/l.thick):0,soft=mix(.45f*l.grain,.12f*l.grain,sat(water/.6f));
   return l.ext*std::min(2.f,.12f+1.5f*water)*mix(1.f,.45f,ice)*sat(d/std::max(3.f,mix(soft,140.f,ice)));
 }
 float streaks(const Layer &l,V p)const{
   float u=(p.x*wind.x+p.y*wind.y)/l.cell,v=(p.y*wind.x-p.x*wind.y)/l.cell,w=flat->fractal(u*.6f+3,v*.6f+ox,3);
   return .5f+.5f*(.65f*flat->fractal(u*.35f+.8f*w,v*1.9f+1.3f*w+oy,6,.58f)+.35f*flat->fractal(u*.25f+9,v*.25f+4,3));
 }
 float veil(const Layer &l,V p)const{
   float tau=sat((streaks(l,p)-l.cut)/l.span*.8f)*l.ext*l.thick,u=p.x*wind.x+p.y*wind.y,v=p.y*wind.x-p.x*wind.y; // Even a full veil has threads and folds.
   return tau*std::max(.15f,1+.55f*flat->fractal(u/21000+ox,v/2600+.9f*flat->fractal(u/9000,v/9000+4,3),6,.62f)+.5f*flat->fractal(u/40000+3,v/26000,3));
 }
 // Share of the sky with cloud straight overhead, fine edges included.
 float covered(const Layer &l)const{
   constexpr int m=96;int hit=0;
   #pragma omp parallel for reduction(+:hit)
   for(int k=0;k<m*m;k++){V p{(k%m+.5f)*l.n*l.dx/m,(k/m+.5f)*l.n*l.dx/m,0};float tau=0;
     for(int z=0;z<l.nz&&tau<.3f;z++){p.z=(z+.5f)*l.dz;float w=0,d=inside(l,p,p,15,&w);tau+=thickness(l,p.z,d,w)*l.dz*.05f/l.ext;}hit+=tau>=.3f;}
   return float(hit)/(m*m);
 }
 // Heaps and storms: choose grown clouds and stand them on the grid.
 void heaps(Layer &l,Rng r,float share){
   bool storm=l.kind==STORM;l.dx=storm?200:50;l.dz=storm?150:40;l.n=storm?448:640;l.nz=std::ceil(l.thick/l.dz)+1;int n=l.n;float size=n*l.dx;
   l.stand.clear();l.near.assign(l.TILES*l.TILES,{});vector<char> mask(size_t(n)*n);size_t covered=0,want=share*mask.size();vector<int> fit;double grains=0;
   bool towers=!storm&&.5f*(l.low+l.high)>.85f;for(size_t i=0;i<library.size();i++)if(library[i].kind==(storm?2:towers?1:0))fit.push_back(i);
   if(storm&&l.shape>0&&l.shape<=int(fit.size()))fit={fit[l.shape-1]};
   if(fit.empty()){l.dist.assign(size_t(n)*n*l.nz,-l.dx*6);l.water.assign(l.dist.size(),0);return;}
   // Many small clouds, few large ones. New ones prefer the neighborhood of old ones.
   float small=std::min(350.f,.7f*l.cell),large=std::max(400.f,l.cell),blown=std::atan2(wind.y,wind.x);vector<int> deck;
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
   l.lobe=storm?8.f:towers?5.f:2.2f;l.grain=grains/std::max<size_t>(1,l.stand.size());l.dist.resize(size_t(n)*n*l.nz);l.water.resize(l.dist.size());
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
     float fx=i/float(n),fy=j/float(n);
     auto low=[&](float f,float z){return noise.at(noise.soft,V{fx*8*f,fy*8*f,z});}; // Whole tiles, so it wraps.
     float x=fx*cells+3.5f*(low(1,.3f)-.5f)+1.6f*(low(3,2.3f)-.5f),y=fy*cells+3.5f*(low(1,4.3f)-.5f)+1.6f*(low(3,6.3f)-.5f);
     int a=std::floor(x),b=std::floor(y);float best=9,next=9;
     for(int q=-1;q<=1;q++)for(int p=-1;p<=1;p++){uint32_t h=scramble(uint32_t(((a+p)%cells+cells)%cells+cells*(((b+q)%cells+cells)%cells)),seed);
       float e=sq(a+p+.15f+.7f*unit(h)-x)+sq(b+q+.15f+.7f*unit(scramble(h))-y);if(e<best){next=best;best=e;}else next=std::min(next,e);}
     float seam=std::sqrt(next)-std::sqrt(best);
     v[size_t(j)*n+i]=.30f*std::min(1.f,seam*1.5f)+.75f*low(1,1.4f)+.5f*low(2,5.6f)+.30f*low(5,3.7f)+.2f*low(9,.7f);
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
 // Fifteen numbers per layer, in the order of the struct.
 void read(const vector<double> &q){
   for(size_t i=0;i+15<q.size();i+=16){Layer l;l.base=q[i];l.thick=q[i+1];l.cover=q[i+2];l.ext=q[i+3];l.cell=q[i+4];l.kind=q[i+5];l.low=q[i+6];l.high=q[i+7];l.lumpy=q[i+8];
     l.rain=q[i+9];l.snow=q[i+10];l.virga=q[i+11];l.x=q[i+12];l.y=q[i+13];l.halo=q[i+14];l.shape=q[i+15];layers.push_back(std::move(l));}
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
     for(int turn=0;turn<5;turn++){
       if(l.kind==SHEET)sheet(l,seed+31,share);else if(l.kind==LENS)lenses(l,dice,share);else heaps(l,dice,share);
       l.found=covered(l);if(l.cover>.97f||l.kind>=STORM)break; // Storms and lenses come in whole numbers.
       float miss=l.cover-l.found;if(std::abs(miss)<.015f||turn==4)break;
       share=std::clamp(share+miss,.005f,.995f);
     }
     vector<float> ext(l.dist.size());size_t floor=size_t(l.n)*l.n;
     #pragma omp parallel for
     for(size_t i=0;i<ext.size();i++){float z=(i/floor+.5f)*l.dz;ext[i]=thickness(l,z,l.dist[i],l.water.empty()?0:l.water[i]);}
     if(l.kind==SHEET){ // Bring the mean optical depth under the cloudy part to the value from the record.
       double sum=0,open=0;
       #pragma omp parallel for reduction(+:sum,open)
       for(size_t q=0;q<floor;q++){float tau=0;for(int k=0;k<l.nz;k++)tau+=ext[k*floor+q]*l.dz;sum+=tau;open+=tau>.05f;}
       float gain=l.ext*l.thick*open/std::max(1e-6,sum);l.ext*=gain;for(float &x:ext)x*=gain;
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
     l.up=sweep(l,ext,{0,0,1});l.down=sweep(l,ext,{0,0,-1});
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
 // detail: 2 for the picture, 1 behind scenery, 0 for the sky dome.
 Result march(V o,V d,float limit,float jitter,int detail)const{
   Result out;V sum{};float T=1,far=0,weight=0;
   vector<int> order(layers.size());for(size_t i=0;i<order.size();i++)order[i]=i;
   std::sort(order.begin(),order.end(),[&](int a,int b){return std::abs(layers[a].base-o.z)<std::abs(layers[b].base-o.z);});
   for(int k:order){
     const Layer &l=layers[k];float a=0,b=0;bool in=o.z>l.base&&o.z<l.base+l.thick;
     if(o.z<=l.base){if(!ring(o.z,d,l.base,a)||!ring(o.z,d,l.base+l.thick,b))continue;}
     else if(in){float p=1e9,q=1e9;ring(o.z,d,l.base,p);ring(o.z,d,l.base+l.thick,q);if(p<=0)p=1e9;if(q<=0)q=1e9;b=std::min(p,q);}
     else{if(d.z>=0||!ring(o.z,d,l.base+l.thick,a))continue;if(!ring(o.z,d,l.base,b))b=a+60000;}
     if(a>(l.kind==ICE?600000:260000))continue; // A veil goes on to the horizon.
     b=std::min({b,a+(l.kind==STORM?200000:90000),limit});if(b<=a)continue;
     V m=o+d*(.5f*(a+b)),beam[4],low[4],mid[4],high[4];float turn[4],one[4],two[4];int lights=std::min<size_t>(4,src.size());
     for(int s=0;s<lights;s++){
       beam[s]=this->a->beam(l.base+.6*l.thick,src[s].dir,src[s].power,m.x,m.y);mid[s]=beam[s];if(l.kind==STORM){low[s]=this->a->beam(l.base+100,src[s].dir,src[s].power,m.x,m.y);high[s]=this->a->beam(l.base+l.thick,src[s].dir,src[s].power,m.x,m.y);} // A low Sun is red at the foot of a tower and white at its top.
       float c=turn[s]=d.dot(src[s].dir);
       one[s]=l.kind==ICE?.75f*lobe(.80f,c)+.25f*lobe(-.1f,c):drops(18,c);two[s]=.7f*lobe(.55f,c)+.3f*lobe(-.2f,c);
     }
     if(l.kind==ICE){
       float t=.5f*(a+b);V p=o+d*t;float tau=veil(l,p)/std::max(.08f,std::abs(d.z)+.0002f*std::sqrt(t));if(tau<1e-5f)continue;
       V J=ambient*.6f+floor*.3f;for(int s=0;s<lights;s++){V p=V{1,1,1}*one[s];if(l.halo>0&&s<int(halos.size())&&!halos[s].map.empty())p=mix(p,halos[s].at(d)*.55f+V{1,1,1}*(.45f*one[s]),l.halo);J+=beam[s]*(p*PI+V{.08f,.08f,.08f});}
       float e=std::exp(-tau);sum+=J*(T*(1-e));far+=t*T*(1-e);weight+=T*(1-e);T*=e;continue;
     }
     float reachUp=l.lobe>3?std::clamp(l.lobe*l.grain/160,1.f,3.5f):1; // Light has to find its way out between larger lumps there.
     float wide=detail==2?1.f:detail?2.f:8.f,t=a;int most=detail==2?900:detail?500:160;
     uint32_t dice=scramble(uint32_t(jitter*16777216.f)+k*7919u);auto roll=[&]{dice=scramble(dice+0x9e3779b9u);return unit(dice);};
     float wet=0;auto look=[&](float t,V &p,V &q,float foot){p=o+d*t;q=place(p);q.z=heightOf(p)-l.base;return inside(l,p,q,foot,&wet);};
     bool clear=true;float last=a;
     for(int i=0;i<most&&t<b&&T>.006f;i++){
       float foot=std::max(3.f,t*pixel)*wide,least=std::max((detail?7.f:35.f)*(l.kind==STORM?3.f:1.f),foot*1.2f);V p,q;
       if(!i)t+=jitter*least;
       float e=look(t,p,q,foot);
       if(e<=0){clear=true;last=t;t+=std::max(least,-e*.6f)*(.7f+.6f*roll());continue;}
       if(clear&&detail){ // Find the edge itself, so that no steps show along it.
         float lo=last,hi=t;for(int c=0;c<5;c++){float m=.5f*(lo+hi);if(look(m,p,q,foot)>0)hi=m;else lo=m;}
         t=hi+least*.5f*roll();e=std::max(.5f,look(t,p,q,foot));
       }
       clear=false;
       float ext=thickness(l,q.z,e,wet),dt=std::clamp(.45f/std::max(ext,1e-5f),least,std::max(least,l.kind==SHEET?.08f*l.thick/std::max(.1f,std::abs(d.z)):l.kind==STORM?120.f:28.f));
       dt*=.75f+.5f*roll();t+=dt;float tau=ext*dt,now=t-.5f*dt;if(tau<=1e-5f)continue;
       // Light that was scattered many times: sky from above, ground from below. A wall also gets light from the side.
       float deep=e*l.ext,above=grid(l,l.up,q),under=grid(l,l.down,q);
       above=std::min(above,2.5f*deep+.45f*above);under=std::min(under,2.5f*deep+.45f*under);
       // Hollows between nearby lumps see less of the sky and of the ground. This is what gives a shaded base its shape.
       float lidA=1,lidB=1;
       if(detail==2&&l.kind!=LENS){float r=std::max(45.f*reachUp,foot*4);V tilt=d*(-.8f*r);
         auto lid=[&](float z){V h=q+tilt+V{0,0,z};if(h.z<=0||h.z>=l.thick)return 1.f;V g=p+tilt+V{0,0,z};return .45f+.55f*std::exp(-.045f*std::max(0.f,inside(l,g,h,foot*2)));};lidA=lid(r);lidB=lid(-r);}
       V J=ambient*(.55f*lidA/(1+.11f*above))+floor*(.45f*lidB/(1+.11f*under));
       if(flash)J+=flash(p)*(.25f*(.35f+.65f*sat(deep*.5f))*(.4f+.3f*(lidA+lidB)));
       float full=1-.5f*std::exp(-1.2f*deep-.25f*std::min(above,under)); // Thin edges have less light bouncing around in them.
       for(int s=0;s<lights;s++){
         if(l.kind==STORM){float h=sat(q.z/l.thick)/.6f;beam[s]=h<1?mix(low[s],mid[s],h):mix(mid[s],high[s],(h-1)*1.5f);}
         if(beam[s].top()<=0)continue;
         V dir=src[s].dir;float gone=0,reach=0;
         if(detail){float from=0;for(float step:{12.f,34.f,78.f,170.f}){float next=step*reachUp; // The nearest lumps one by one, the rest from the grid.
           float at=.5f*(from+next);V g=p+dir*at,h=q+dir*at;if(h.z<0||h.z>l.thick)break;float w=0,e=inside(l,g,h,std::max(foot*1.2f,at*.12f),&w);gone+=thickness(l,h.z,e,w)*(next-from);from=reach=next;}}
         V h=q+dir*reach;if(h.z>0&&h.z<l.thick)gone+=grid(l,l.sun[s],h);
         float other=layers.size()>1?shade(p,s,&l):0,pass=other>0?std::exp(-other)+.45f*(1-std::exp(-other))/(1+.11f*other):1;
         float many=.80f*std::pow(1+.13f*gone,-1.35f);
         J+=beam[s]*(pass*(PI*one[s]*std::exp(-gone)+PI*.8f*two[s]*std::exp(-.32f*gone)+many*mix(1.f,full,std::exp(-.12f*gone))*(.5f+.25f*(lidA+lidB))));
       }
       float f=std::exp(-tau);sum+=J*(T*(1-f));far+=now*T*(1-f);weight+=T*(1-f);T*=f;
     }
   }
   out.light=sum;out.through=T<.008f?0:T;out.far=weight>0?far/weight:1e6f;return out;
 }
};
}
