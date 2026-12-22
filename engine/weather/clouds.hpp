// Clouds in up to three layers. How much sky they cover and how high they float comes from the
// weather data. Where each cloud stands and its shape is modeled.
//
// This header knows nothing about the planet or the renderer. engine/skies.py turns the files in
// library/clouds into the numbers of a Layer.
//
// Heaps (cumulus) grow from rising plumes: stacks of spheres on one level base, with smaller spheres
// budding from the upper ones. Sheets (stratus, altocumulus) are cells of rising air with thin seams.
// Storms are towers with a flat icy anvil, lenses are stacked smooth plates over a mountain wave.
// All are baked once as a distance field on a tiled grid. Finer and finer bumps are added on the ray.
// Ice clouds (cirrus) stay a thin streaky veil.
#pragma once
#include "air.hpp"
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
struct Layer{float base,thick,cover,ext,cell;int kind;
 float low=.3f,high=.72f; // Height of a heap over its width.
 float lumpy=1;           // Size of the bumps. 0 is smooth.
 float rain=0;            // Extinction per m of what falls out of it.
 float snow=0,virga=0;    // 1 if it falls as snow. Share that dries up on the way down.
 float x=0,y=0;           // Where the first storm or lens stands, in m from the camera. 0 0 leaves it to chance.
 float cut=0,span=.45f;
 int n=0,nz=0;float found=-1,dx=50,dz=40;vector<float> dist,up,down,wet;vector<vector<float>> sun;};
struct Result{V light;float through=1,far=0;};
struct Sky{
 vector<Layer> layers;Volume noise;const Noise *flat=nullptr;double R=6371000;V wind{1,0,0};float ox=0,oy=0,pixel=.0005f;
 vector<air::Source> src;V ambient,floor;float speed=5;const air::Air *a=nullptr;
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
 float inside(const Layer &l,V p,V q,float foot)const{
   if(absent(l,p))return -600;
   float d=grid(l,l.dist,q);bool heap=l.kind==HEAPS||l.kind==STORM;float grow=l.dx/50,big=heap?270*grow:l.kind==LENS?300:l.cell*.30f,reach=std::min(.9f*l.lumpy*big,4*l.dx);
   if(d<-reach)return d+.6f*reach;
   float sum=0,w=big;V o{p.x,p.y,q.z};
   if(heap)o+=V{35*noise.at(noise.soft,o*(1/310.f)),35*noise.at(noise.soft,o*(1/310.f)+V{3,1,5}),0};
   float worn=heap&&l.kind==HEAPS?frayed(o):0; // Rising towers are lumpy. Where the air sinks again, the wind tears them to shreds.
   if(heap){float a=noise.at(noise.soft,o*(1/760.f)+V{2,6,1})-.5f,b=noise.at(noise.soft,o*(1/260.f)+V{5,1,4})-.5f;sum+=grow*(l.kind==STORM?.5f:1.f)*(260*a+110*b)-30*worn;}
   float k=1;for(int i=0;i<9&&w>foot*1.6f;i++,w*=heap?.46f:.52f,k*=l.kind==HEAPS?1.17f:l.kind==STORM?1.05f:1.f){
     V c=o*(1/w)+V{i*1.7f,i*2.9f,i*.7f};
     if(worn>0){V t{c.x*.8f,c.y*.8f,c.z*1.3f};t+=V{noise.at(noise.soft,t*.5f+V{3,7,1}),noise.at(noise.soft,t*.5f+V{1,4,6}),noise.at(noise.soft,t*.5f+V{6,2,3})}*1.3f;sum+=w*k*worn*1.9f*(noise.at(noise.soft,t)-.5f);}
     sum+=w*k*(1-.6f*worn)*(!heap?.55f*(noise.at(noise.soft,c)-.5f)+.30f*(noise.at(noise.bump,c)-.68f):.80f*(noise.at(noise.bump,c)-.70f));
   }
   if(l.kind==STORM){float ice=step(.66f,.84f,q.z/l.thick); // Ice has no hard lumps. Its edge is combed out by the wind.
     float u=p.x*wind.x+p.y*wind.y,v=p.y*wind.x-p.x*wind.y,bend=flat->fractal(u/7000,v/7000,2),torn=.35f+1.3f*sat(.5f+1.2f*flat->fractal(u/16000+5,v/9000,2));
     sum=mix(sum,torn*(330*flat->fractal(u/9000+.3f*bend,v/2300+.9f*bend+q.z/1500,6,.56f)+90*flat->fractal(u/2600,v/420+2*bend,3))-70,ice);}
   d+=sum*l.lumpy;
   if(l.kind==LENS){ // Moist and dry air lie in thin sheets, so the rim is stepped, and the wind frays it a little.
     float wide=flat->fractal(p.x/2600,p.y/2600,3),level=q.z/(.055f*l.thick)+1.2f*wide;
     d+=l.thick*(.035f*(*flat)(level,3.7f)+.02f*(*flat)(level*2.7f,9.1f)+.06f*wide);
   }
   if(heap){ // One level where the vapor condenses, not cut with a knife. Under a storm, rain-cooled air lowers it in places.
     float low=26+(l.kind==STORM?420*sat(1.6f*noise.at(noise.soft,V{o.x,o.y,0}*(1/2300.f)+V{4,2,1})-.35f):0.f)+20*flat->fractal(p.x/900+3,p.y/900,2)-60*(noise.at(noise.bump,V{o.x,o.y,0}*(1/330.f))-.62f)-26*(noise.at(noise.bump,V{o.x,o.y,90}*(1/140.f))-.62f)+(foot<40?18*(noise.at(noise.soft,o*(1/85.f))-.5f)+13*(noise.at(noise.soft,o*(1/33.f))-.5f):0);
     d=std::min(d,(q.z-low)*.8f);
   }
   return d;
 }
 float frayed(V o)const{return smooth(sat((noise.at(noise.soft,o*(1/980.f)+V{1,3,7})-.44f)*5));}
 // Extinction per m. Water content grows with height above the base. Old edges fray, young ones are crisp.
 float thickness(const Layer &l,V p,float z,float d,bool fine)const{
   if(d<=0)return 0;
   if(l.kind==LENS)return l.ext*sat(d/(.10f*l.thick));
   if(l.kind==SHEET){float e=sat(d/(.50f*l.thick));return l.ext*1.7f*e*std::sqrt(e);}
   float worn=l.kind==HEAPS?(fine?frayed({p.x,p.y,z}):.4f):0,old=fine?smooth(sat((noise.at(noise.soft,p*(1/420.f))-.42f)*4)):.3f;
   float uneven=fine?.35f+.75f*noise.at(noise.soft,p*(1/95.f))+.55f*noise.at(noise.bump,p*(1/38.f)):1.f;
   float ice=l.kind==STORM?step(.74f,.86f,z/l.thick):0; // The anvil is thin ice with a soft, fibrous edge.
   return l.ext*(.35f+.65f*std::sqrt(sat(z/600)))*sat(d/mix(mix(mix(9.f,45.f,old),190.f,worn),750.f,ice))*(1-.45f*worn)*mix(1.f,.16f,ice)*uneven;
 }
 float streaks(const Layer &l,V p)const{
   float u=(p.x*wind.x+p.y*wind.y)/l.cell,v=(p.y*wind.x-p.x*wind.y)/l.cell,w=flat->fractal(u*.6f+3,v*.6f+ox,3);
   return .5f+.5f*(.65f*flat->fractal(u*.35f+.8f*w,v*1.9f+1.3f*w+oy,6,.58f)+.35f*flat->fractal(u*.25f+9,v*.25f+4,3));
 }
 float veil(const Layer &l,V p)const{return sat((streaks(l,p)-l.cut)/l.span*.8f)*l.ext*l.thick;}
 // Share of the sky with cloud straight overhead, fine edges included.
 float covered(const Layer &l)const{
   constexpr int m=96;int hit=0;
   #pragma omp parallel for reduction(+:hit)
   for(int k=0;k<m*m;k++){V p{(k%m+.5f)*l.n*l.dx/m,(k/m+.5f)*l.n*l.dx/m,0};float tau=0;
     for(int z=0;z<l.nz&&tau<.3f;z++){p.z=(z+.5f)*l.dz;tau+=thickness(l,p,p.z,inside(l,p,p,15),false)*l.dz*.05f/l.ext;}hit+=tau>=.3f;}
   return float(hit)/(m*m);
 }
 // Heaps and storms.
 void heaps(Layer &l,Rng r,float share){
   bool storm=l.kind==STORM;l.dx=storm?200:50;l.dz=storm?150:40;l.n=storm?448:640;l.nz=std::ceil(l.thick/l.dz)+1;int n=l.n;l.dist.assign(size_t(n)*n*l.nz,-l.dx*6);
   float size=n*l.dx;vector<char> mask(size_t(n)*n);size_t covered=0,want=share*mask.size();
   auto ball=[&](V c,float q){
     if(c.z+q>l.thick-1.1f*l.dz)c.z=l.thick-1.1f*l.dz-q;
     float m=q+l.dx*6;int k0=std::max(0,int((c.z-m)/l.dz)),k1=std::min(l.nz-1,int((c.z+m)/l.dz)+1),span=m/l.dx+1,x0=std::floor(c.x/l.dx),y0=std::floor(c.y/l.dx);
     for(int j=y0-span;j<=y0+span;j++)for(int i=x0-span;i<=x0+span;i++){
       size_t at=size_t(((j%n)+n)%n)*n+((i%n)+n)%n;float e=sq(i*l.dx-c.x)+sq(j*l.dx-c.y);if(e>m*m)continue;
       if(e<q*q&&!mask[at]){mask[at]=1;covered++;}
       for(int k=k0;k<=k1;k++){float &d=l.dist[size_t(k)*n*n+at];d=std::max(d,q-std::sqrt(e+sq((k+.5f)*l.dz-c.z)));}
     }};
   // The anvil: rising air spreads under the top of the weather layer, far downwind and a little upwind. Flat above, a funnel below.
   auto anvil=[&](V c,float a,uint32_t h){
     size_t hidden=0;float R=a*3.1f,top=.90f*l.thick;int X=R*2.4f/l.dx+4,x0=std::floor(c.x/l.dx),y0=std::floor(c.y/l.dx);
     #pragma omp parallel for reduction(+:hidden)
     for(int j=y0-X;j<=y0+X;j++)for(int i=x0-X;i<=x0+X;i++){
       float x=i*l.dx-c.x,y=j*l.dx-c.y,u=x*wind.x+y*wind.y-1.35f*a,v=y*wind.x-x*wind.y,g=std::atan2(v,u),r=std::hypot(u*(u>0?.56f:1.f),v*1.22f);
       float ragged=1+.16f*flat->fractal(std::cos(g)*1.3f+h%97,std::sin(g)*1.3f,3)+.05f*flat->fractal(std::cos(g)*7+h%89,std::sin(g)*7,3),edge=R*ragged-r;if(edge<-6*l.dx)continue;
       float s=sat(r/(R*ragged)),low=top-l.thick*(.03f+.10f*(1-s)*(1-s)+.24f*std::exp(-std::max(0.f,std::hypot(x,y)-.8f*a)/(.30f*a)))+l.thick*.012f*flat->fractal((c.x+x)/2600,(c.y+y)/2600,3);
       size_t at=size_t(((j%n)+n)%n)*n+((i%n)+n)%n;
       for(int k=0;k<l.nz;k++){float z=(k+.5f)*l.dz,q=std::min({top-z,z-low,edge*.35f});float &d=l.dist[size_t(k)*n*n+at];d=std::max(d,q);}
if(edge>0&&!mask[at]){mask[at]=1;hidden++;}
     }
     covered+=hidden;};
   // Many small clouds, few large ones. New ones prefer the neighborhood of old ones.
   vector<V> seat;float small=storm?.75f*l.cell:std::min(350.f,.7f*l.cell),large=std::max(storm?0.f:400.f,l.cell);
   for(int tries=0;covered<want&&tries<20000;tries++){
     float D=small*std::pow(large/small,std::pow(r(),1.25f));
     V c{r()*size,r()*size,0};if(!seat.empty()&&r()<.55f){V o=seat[size_t(r()*seat.size())%seat.size()];float g=6.2832f*r(),e=(.9f+1.6f*r())*(D+900);c={o.x+e*std::cos(g),o.y+e*std::sin(g),0};}
     bool first=seat.empty();if(first&&(l.x!=0||l.y!=0))c=place({l.x,l.y,0});
     seat.push_back(c);
     float tall=std::min(l.thick-50,std::max(170.f,D*mix(l.low,l.high,r()))),turn=6.2832f*r(),slim=.55f+.4f*r();int plumes=storm?52:std::min(14,2+int(D/260));
     if(storm){
       tall=.86f*l.thick;anvil(c,.62f*D,uint32_t(r()*1e6f));
       ball({c.x,c.y,.93f*l.thick},.16f*D); // The updraft shoots past the anvil.
     }
     for(int k=0;k<plumes;k++){
       float e=.36f*std::sqrt((k+r())/(storm?14:plumes)),g=k*2.4f+r(),x=e*std::cos(g),y=e*std::sin(g)*slim,q=D*(.14f+.10f*r())*(D<900?1.35f:1.f);
       bool flank=storm&&k>=14;float f=(k-14)/38.f; // Younger towers stand in a line on the windward side, lower and lower with distance.
       if(flank){x=-.22f-1.5f*f;y=(r()-.5f)*(.85f-.3f*f);q*=1.f-.5f*f;turn=std::atan2(wind.y,wind.x);}
       V at{c.x+D*(x*std::cos(turn)-y*std::sin(turn)),c.y+D*(x*std::sin(turn)+y*std::cos(turn)),q*.18f};
       float high=flank?l.thick*(.07f+(.72f*(1-f)*(1-f)+.10f)*(.35f+.65f*r())):storm?tall*(1-3.f*e*e)*(.72f+.28f*r()):tall*(1-3.2f*e*e/.36f)*(.55f+.45f*r());high=std::max(high,.9f*q);
       for(int step=0;step<24;step++){
         float h=sat(at.z/std::max(1.f,high)),s=q*mix(1.12f,.68f,h);ball(at,s);
         int buds=h>.25f||step==0?5:2;
         for(int b=0;b<buds;b++){float z=mix(-.1f,1.f,r()),w=6.2832f*r(),o=std::sqrt(1-z*z),t=s*(.34f+.24f*r());ball(at+V{o*std::cos(w),o*std::sin(w),z}*(s*.82f),t);}
         if(at.z+s>=high)break;
         at+=V{(r()-.5f)*.6f*s+wind.x*.12f*s,(r()-.5f)*.6f*s+wind.y*.12f*s,.62f*s};
       }
     }
   }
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
 // Fourteen numbers per layer, in the order of the struct.
 void read(const vector<double> &q){
   for(size_t i=0;i+13<q.size();i+=14){Layer l;l.base=q[i];l.thick=q[i+1];l.cover=q[i+2];l.ext=q[i+3];l.cell=q[i+4];l.kind=q[i+5];l.low=q[i+6];l.high=q[i+7];l.lumpy=q[i+8];
     l.rain=q[i+9];l.snow=q[i+10];l.virga=q[i+11];l.x=q[i+12];l.y=q[i+13];layers.push_back(std::move(l));}
 }
 void init(const Noise &f,uint32_t seed){
   flat=&f;noise.make(seed);ox=unit(scramble(seed+5))*7;oy=unit(scramble(seed+6))*7;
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
     for(size_t i=0;i<ext.size();i++){float z=(i/floor+.5f)*l.dz;ext[i]=thickness(l,{},z,std::min(l.dist[i],l.kind==HEAPS||l.kind==STORM?z-10:1e9f),false);}
     if(l.kind==SHEET){ // Bring the mean optical depth under the cloudy part to the value from the record.
       double sum=0,open=0;
       #pragma omp parallel for reduction(+:sum,open)
       for(size_t q=0;q<floor;q++){float tau=0;for(int k=0;k<l.nz;k++)tau+=ext[k*floor+q]*l.dz;sum+=tau;open+=tau>.05f;}
       float gain=l.ext*l.thick*open/std::max(1e-6,sum);l.ext*=gain;for(float &x:ext)x*=gain;
     }
     if(l.rain>0){ // It rains where the cloud is deep.
       l.wet.assign(floor,0);
       for(size_t q=0;q<floor;q++){int deep=0,most=l.kind==STORM?l.nz/2:l.nz;for(int k=0;k<most;k++)deep+=l.dist[k*floor+q]>0;l.wet[q]=l.kind==SHEET?sat(deep*.7f):l.kind==STORM?step(.5f,.9f,deep/float(most)):step(.42f,.70f,deep/float(l.nz));}
       if(l.kind==STORM)for(int turn=0;turn<4;turn++){int n=l.n,w=3;vector<float> soft(floor); // Curtains of rain thin out sideways.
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
     if(a>260000)continue;
     b=std::min({b,a+(l.kind==STORM?200000:90000),limit});if(b<=a)continue;
     V m=o+d*(.5f*(a+b)),beam[4],low[4],mid[4],high[4];float turn[4],one[4],two[4];int lights=std::min<size_t>(4,src.size());
     for(int s=0;s<lights;s++){
       beam[s]=this->a->beam(l.base+.6*l.thick,src[s].dir,src[s].power,m.x,m.y);mid[s]=beam[s];if(l.kind==STORM){low[s]=this->a->beam(l.base+100,src[s].dir,src[s].power,m.x,m.y);high[s]=this->a->beam(l.base+l.thick,src[s].dir,src[s].power,m.x,m.y);} // A low Sun is red at the foot of a tower and white at its top.
       float c=turn[s]=d.dot(src[s].dir);
       one[s]=l.kind==ICE?.75f*lobe(.80f,c)+.25f*lobe(-.1f,c):drops(18,c);two[s]=.7f*lobe(.55f,c)+.3f*lobe(-.2f,c);
     }
     if(l.kind==ICE){
       float t=.5f*(a+b);V p=o+d*t;float tau=veil(l,p)/std::max(.08f,std::abs(d.z)+.0002f*std::sqrt(t));if(tau<1e-5f)continue;
       V J=ambient*.6f+floor*.3f;for(int s=0;s<lights;s++)J+=beam[s]*(PI*one[s]+.08f);
       float e=std::exp(-tau);sum+=J*(T*(1-e));far+=t*T*(1-e);weight+=T*(1-e);T*=e;continue;
     }
     float wide=detail==2?1.f:detail?2.f:8.f,t=a;int most=detail==2?900:detail?500:160;
     uint32_t dice=scramble(uint32_t(jitter*16777216.f)+k*7919u);auto roll=[&]{dice=scramble(dice+0x9e3779b9u);return unit(dice);};
     auto look=[&](float t,V &p,V &q,float foot){p=o+d*t;q=place(p);q.z=heightOf(p)-l.base;return inside(l,p,q,foot);};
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
       float ext=thickness(l,p,q.z,e,true),dt=std::clamp(.45f/std::max(ext,1e-5f),least,std::max(least,l.kind==SHEET?.08f*l.thick/std::max(.1f,std::abs(d.z)):l.kind==STORM?120.f:28.f));
       dt*=.75f+.5f*roll();t+=dt;float tau=ext*dt,now=t-.5f*dt;if(tau<=1e-5f)continue;
       // Light that was scattered many times: sky from above, ground from below. A wall also gets light from the side.
       float deep=e*l.ext,above=grid(l,l.up,q),under=grid(l,l.down,q);
       above=std::min(above,2.5f*deep+.45f*above);under=std::min(under,2.5f*deep+.45f*under);
       // Hollows between nearby lumps see less of the sky and of the ground. This is what gives a shaded base its shape.
       float lidA=1,lidB=1;
       if(detail==2&&l.kind!=LENS){float r=std::max(45.f,foot*4);V tilt=d*(-.8f*r);
         auto lid=[&](float z){V h=q+tilt+V{0,0,z};if(h.z<=0||h.z>=l.thick)return 1.f;V g=p+tilt+V{0,0,z};return .45f+.55f*std::exp(-.045f*std::max(0.f,inside(l,g,h,foot*2)));};lidA=lid(r);lidB=lid(-r);}
       V J=ambient*(.55f*lidA/(1+.11f*above))+floor*(.45f*lidB/(1+.11f*under));
       float full=1-.5f*std::exp(-1.2f*deep-.25f*std::min(above,under)); // Thin edges have less light bouncing around in them.
       for(int s=0;s<lights;s++){
         if(l.kind==STORM){float h=sat(q.z/l.thick)/.6f;beam[s]=h<1?mix(low[s],mid[s],h):mix(mid[s],high[s],(h-1)*1.5f);}
         if(beam[s].top()<=0)continue;
         V dir=src[s].dir;float gone=0,reach=0;
         if(detail){float from=0;for(float next:{12.f,34.f,78.f,170.f}){ // The nearest lumps one by one, the rest from the grid.
           float at=.5f*(from+next);V g=p+dir*at,h=q+dir*at;if(h.z<0||h.z>l.thick)break;gone+=thickness(l,g,h.z,inside(l,g,h,std::max(foot*1.2f,at*.12f)),at<60)*(next-from);from=reach=next;}}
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
