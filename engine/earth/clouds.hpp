// Clouds in up to three layers. How much sky they cover and how high they float comes from the
// weather data. Where each cloud stands and its shape is modeled.
//
// Heaps (cumulus) grow from rising plumes: stacks of spheres on one level base, with smaller spheres
// budding from the upper ones. Sheets (stratus, altocumulus) are cells of rising air with thin seams.
// Both are baked once as a distance field on a tiled grid. Finer and finer bumps are added on the ray.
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
// kind 0 heaps, 1 sheet, 2 ice. cell: widest heap, width of one cell, or length of the streaks.
struct Layer{float base,thick,cover,ext,cell;int kind;float cut=0,span=.45f;
 int n=0,nz=0;float found=-1,dx=50,dz=40;vector<float> dist,up,down;vector<vector<float>> sun;};
struct Result{V light;float through=1,far=0;};
struct Sky{
 static constexpr float OUT=300; // Distances beyond this are not stored.
 vector<Layer> layers;Volume noise;const Noise *flat=nullptr;double R=6371000;V wind{1,0,0};float ox=0,oy=0,pixel=.0005f;
 vector<air::Source> src;V ambient,floor;const air::Air *a=nullptr;
 // Place on the grid. The slow bend keeps the tiles from repeating visibly toward the horizon.
 V place(V p)const{return {p.x+5000*flat->fractal(p.x/70000+5,p.y/70000,2),p.y+5000*flat->fractal(p.x/70000,p.y/70000+9,2),p.z};}
 static float grid(const Layer &l,const vector<float> &a,V q){ // q.z counts from the base.
   float x=q.x/l.dx,y=q.y/l.dx,z=std::clamp(q.z/l.dz-.5f,0.f,l.nz-1.001f),X=std::floor(x),Y=std::floor(y);int k=z;float u=x-X,v=y-Y,w=z-k;
   auto fold=[&](float X){int i=int(X)%l.n;return i<0?i+l.n:i;};
   int i=fold(X),j=fold(Y),I=i+1==l.n?0:i+1,J=j+1==l.n?0:j+1;const float *lo=&a[size_t(k)*l.n*l.n],*hi=lo+size_t(l.n)*l.n;
   auto s=[&](const float *f){return mix(mix(f[size_t(j)*l.n+i],f[size_t(j)*l.n+I],u),mix(f[size_t(J)*l.n+i],f[size_t(J)*l.n+I],u),v);};
   return mix(s(lo),s(hi),w);
 }
 // Rough distance in m to the edge, positive inside. p is the true place, q the place on the grid.
 float inside(const Layer &l,V p,V q,float foot)const{
   float d=grid(l,l.dist,q);float reach=l.kind?.30f*l.cell:210;
   if(d<-reach)return d+.6f*reach;
   float big=l.kind?l.cell*.30f:270,sum=0,w=big;V o{p.x,p.y,q.z};
   if(!l.kind)o+=V{35*noise.at(noise.soft,o*(1/310.f)),35*noise.at(noise.soft,o*(1/310.f)+V{3,1,5}),0};
   for(int i=0;i<6&&w>foot*2;i++,w*=l.kind?.52f:.46f){
     V c=o*(1/w)+V{i*1.7f,i*2.9f,i*.7f};
     sum+=w*(l.kind?.55f*(noise.at(noise.soft,c)-.5f)+.30f*(noise.at(noise.bump,c)-.68f):.80f*(noise.at(noise.bump,c)-.70f));
   }
   d+=sum;
   if(!l.kind){ // One level where the vapor condenses, not cut with a knife.
     float low=26+20*flat->fractal(p.x/900+3,p.y/900,2)-60*(noise.at(noise.bump,V{o.x,o.y,0}*(1/330.f))-.62f)-26*(noise.at(noise.bump,V{o.x,o.y,90}*(1/140.f))-.62f)+(foot<40?18*(noise.at(noise.soft,o*(1/85.f))-.5f)+13*(noise.at(noise.soft,o*(1/33.f))-.5f):0);
     d=std::min(d,(q.z-low)*.8f);
   }
   return d;
 }
 // Extinction per m. Water content grows with height above the base. Old edges fray, young ones are crisp.
 float thickness(const Layer &l,V p,float z,float d,bool fine)const{
   if(d<=0)return 0;
   if(l.kind){float e=sat(d/(.50f*l.thick));return l.ext*1.7f*e*std::sqrt(e);}
   float old=fine?smooth((noise.at(noise.soft,p*(1/420.f))-.42f)*4):.3f;
   float uneven=fine?.35f+.75f*noise.at(noise.soft,p*(1/95.f))+.55f*noise.at(noise.bump,p*(1/38.f)):1.f;
   return l.ext*(.35f+.65f*std::sqrt(sat(z/600)))*sat(d/mix(8.f,38.f,old))*uneven;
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
 void heaps(Layer &l,Rng r,float share){
   l.dx=50;l.dz=40;l.n=640;l.nz=std::ceil(l.thick/l.dz)+1;int n=l.n;l.dist.assign(size_t(n)*n*l.nz,-OUT);
   float size=n*l.dx;vector<char> mask(size_t(n)*n);size_t covered=0,want=share*mask.size();
   auto ball=[&](V c,float q){
     if(c.z+q>l.thick-45)c.z=l.thick-45-q;
     float m=q+OUT;int k0=std::max(0,int((c.z-m)/l.dz)),k1=std::min(l.nz-1,int((c.z+m)/l.dz)+1),span=m/l.dx+1,x0=std::floor(c.x/l.dx),y0=std::floor(c.y/l.dx);
     for(int j=y0-span;j<=y0+span;j++)for(int i=x0-span;i<=x0+span;i++){
       size_t at=size_t(((j%n)+n)%n)*n+((i%n)+n)%n;float e=sq(i*l.dx-c.x)+sq(j*l.dx-c.y);if(e>m*m)continue;
       if(e<q*q&&!mask[at]){mask[at]=1;covered++;}
       for(int k=k0;k<=k1;k++){float &d=l.dist[size_t(k)*n*n+at];d=std::max(d,q-std::sqrt(e+sq((k+.5f)*l.dz-c.z)));}
     }};
   // Many small clouds, few large ones. New ones prefer the neighborhood of old ones.
   vector<V> seat;float small=350,large=std::max(700.f,l.cell);
   for(int tries=0;covered<want&&tries<20000;tries++){
     float D=small*std::pow(large/small,std::pow(r(),1.25f));
     V c{r()*size,r()*size,0};if(!seat.empty()&&r()<.55f){V o=seat[size_t(r()*seat.size())%seat.size()];float g=6.2832f*r(),e=(.9f+1.6f*r())*(D+900);c={o.x+e*std::cos(g),o.y+e*std::sin(g),0};}
     seat.push_back(c);
     float tall=std::min(l.thick-50,std::max(170.f,D*(.30f+.42f*r()))),turn=6.2832f*r(),slim=.55f+.4f*r();int plumes=std::min(14,2+int(D/260));
     for(int k=0;k<plumes;k++){
       float e=.36f*std::sqrt((k+r())/plumes),g=k*2.4f+r(),x=e*std::cos(g),y=e*std::sin(g)*slim,q=D*(.14f+.10f*r())*(D<900?1.35f:1.f);
       V at{c.x+D*(x*std::cos(turn)-y*std::sin(turn)),c.y+D*(x*std::sin(turn)+y*std::cos(turn)),q*.18f};
       float high=tall*(1-3.2f*e*e/.36f)*(.55f+.45f*r());high=std::max(high,.9f*q);
       for(int step=0;step<14;step++){
         float h=sat(at.z/std::max(1.f,high)),s=q*mix(1.12f,.68f,h);ball(at,s);
         int buds=h>.25f||step==0?5:2;
         for(int b=0;b<buds;b++){float z=mix(-.1f,1.f,r()),w=6.2832f*r(),o=std::sqrt(1-z*z),t=s*(.34f+.24f*r());ball(at+V{o*std::cos(w),o*std::sin(w),z}*(s*.82f),t);}
         if(at.z+s>=high)break;
         at+=V{(r()-.5f)*.6f*s+wind.x*.12f*s,(r()-.5f)*.6f*s+wind.y*.12f*s,.62f*s};
       }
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
   l.dist.assign(size_t(n)*n*l.nz,-OUT);
   #pragma omp parallel for
   for(int k=0;k<l.nz;k++)for(size_t q=0;q<v.size();q++){
     float e=v[q]-l.cut,half=.5f*l.thick*std::pow(sat(e/.65f),.7f),z=(k+.5f)*l.dz-.4f*l.thick;
     l.dist[size_t(k)*n*n+q]=std::max(-OUT,std::min(e*l.cell*.55f,(z>0?half*1.1f-z:half*.85f+z)*.8f));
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
 void init(const Noise &f,uint32_t seed){
   flat=&f;noise.make(seed);ox=unit(scramble(seed+5))*7;oy=unit(scramble(seed+6))*7;
   for(auto &l:layers){
     if(l.kind==2){ // The threshold that covers the requested share of the sky.
       constexpr int m=110;vector<float> top(m*m);
       #pragma omp parallel for
       for(int j=0;j<m;j++)for(int i=0;i<m;i++)top[j*m+i]=streaks(l,{(i-m/2)*l.cell*.21f,(j-m/2)*l.cell*.21f,0});
       std::sort(top.begin(),top.end());l.cut=top[std::clamp(int((1-l.cover)*m*m),0,m*m-1)]-(l.cover>.97f?.6f*l.span:0)-.02f;continue;
     }
     // Fine bumps add and take away cloud at the edges. Aim again until the count is right.
     float share=l.cover;Rng dice{scramble(seed+21+uint32_t(&l-&layers[0]))};
     for(int turn=0;turn<5;turn++){
       if(l.kind)sheet(l,seed+31,share);else heaps(l,dice,share);
       l.found=covered(l);if(l.cover>.97f)break;
       float miss=l.cover-l.found;if(std::abs(miss)<.015f||turn==4)break;
       share=std::clamp(share+miss,.005f,.995f);
     }
     vector<float> ext(l.dist.size());size_t floor=size_t(l.n)*l.n;
     #pragma omp parallel for
     for(size_t i=0;i<ext.size();i++){float z=(i/floor+.5f)*l.dz;ext[i]=thickness(l,{},z,std::min(l.dist[i],l.kind?1e9f:z-10),false);}
     if(l.kind){ // Bring the mean optical depth under the cloudy part to the value from the record.
       double sum=0,open=0;
       #pragma omp parallel for reduction(+:sum,open)
       for(size_t q=0;q<floor;q++){float tau=0;for(int k=0;k<l.nz;k++)tau+=ext[k*floor+q]*l.dz;sum+=tau;open+=tau>.05f;}
       float gain=l.ext*l.thick*open/std::max(1e-6,sum);l.ext*=gain;for(float &x:ext)x*=gain;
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
     if(l.kind==2){tau+=veil(l,p+d*((l.base-z)/rise))/std::max(.1f,d.z);continue;}
     V q=p+d*(std::max(0.f,l.base+.5f*l.dz-z)/rise);q=place(q);q.z=std::max(.5f*l.dz,z-l.base);tau+=grid(l,l.sun[s],q);
   }
   return tau;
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
     b=std::min({b,a+90000,limit});if(b<=a)continue;
     V m=o+d*(.5f*(a+b)),beam[4];float turn[4],one[4],two[4];int lights=std::min<size_t>(4,src.size());
     for(int s=0;s<lights;s++){
       beam[s]=this->a->beam(l.base+.6*l.thick,src[s].dir,src[s].power,m.x,m.y);float c=turn[s]=d.dot(src[s].dir);
       one[s]=l.kind==2?.75f*lobe(.80f,c)+.25f*lobe(-.1f,c):.86f*lobe(.86f,c)+.14f*lobe(-.25f,c);two[s]=.7f*lobe(.55f,c)+.3f*lobe(-.2f,c);
     }
     if(l.kind==2){
       float t=.5f*(a+b);V p=o+d*t;float tau=veil(l,p)/std::max(.08f,std::abs(d.z)+.0002f*std::sqrt(t));if(tau<1e-5f)continue;
       V J=ambient*.6f+floor*.3f;for(int s=0;s<lights;s++)J+=beam[s]*(PI*one[s]+.08f);
       float e=std::exp(-tau);sum+=J*(T*(1-e));far+=t*T*(1-e);weight+=T*(1-e);T*=e;continue;
     }
     float wide=detail==2?1.f:detail?2.f:8.f,t=a;int most=detail==2?900:detail?500:160;
     uint32_t dice=scramble(uint32_t(jitter*16777216.f)+k*7919u);auto roll=[&]{dice=scramble(dice+0x9e3779b9u);return unit(dice);};
     auto look=[&](float t,V &p,V &q,float foot){p=o+d*t;q=place(p);q.z=heightOf(p)-l.base;return inside(l,p,q,foot);};
     bool clear=true;float last=a;
     for(int i=0;i<most&&t<b&&T>.006f;i++){
       float foot=std::max(3.f,t*pixel)*wide,least=std::max(detail?7.f:35.f,foot*1.2f);V p,q;
       if(!i)t+=jitter*least;
       float e=look(t,p,q,foot);
       if(e<=0){clear=true;last=t;t+=std::max(least,-e*.6f)*(.7f+.6f*roll());continue;}
       if(clear&&detail){ // Find the edge itself, so that no steps show along it.
         float lo=last,hi=t;for(int c=0;c<5;c++){float m=.5f*(lo+hi);if(look(m,p,q,foot)>0)hi=m;else lo=m;}
         t=hi+least*.5f*roll();e=std::max(.5f,look(t,p,q,foot));
       }
       clear=false;
       float ext=thickness(l,p,q.z,e,true),dt=std::clamp(.45f/std::max(ext,1e-5f),least,std::max(least,l.kind?.08f*l.thick/std::max(.1f,std::abs(d.z)):28.f));
       dt*=.75f+.5f*roll();t+=dt;float tau=ext*dt,now=t-.5f*dt;if(tau<=1e-5f)continue;
       // Light that was scattered many times: sky from above, ground from below. A wall also gets light from the side.
       float deep=e*l.ext,above=grid(l,l.up,q),under=grid(l,l.down,q);
       above=std::min(above,2.5f*deep+.45f*above);under=std::min(under,2.5f*deep+.45f*under);
       V J=ambient*(.55f/(1+.11f*above))+floor*(.45f/(1+.11f*under));
       float full=1-.5f*std::exp(-1.2f*deep-.25f*std::min(above,under)); // Thin edges have less light bouncing around in them.
       for(int s=0;s<lights;s++){
         if(beam[s].top()<=0)continue;
         V dir=src[s].dir;float gone=0,reach=0;
         if(detail){float from=0;for(float next:{12.f,34.f,78.f,170.f}){ // The nearest lumps one by one, the rest from the grid.
           float at=.5f*(from+next);V g=p+dir*at,h=q+dir*at;if(h.z<0||h.z>l.thick)break;gone+=thickness(l,g,h.z,inside(l,g,h,std::max(foot*1.2f,at*.12f)),at<60)*(next-from);from=reach=next;}}
         V h=q+dir*reach;if(h.z>0&&h.z<l.thick)gone+=grid(l,l.sun[s],h);
         float other=layers.size()>1?shade(p,s,&l):0,pass=other>0?std::exp(-other)+.45f*(1-std::exp(-other))/(1+.11f*other):1;
         float many=.80f*std::pow(1+.13f*gone,-1.35f)*full;
         J+=beam[s]*(pass*(PI*one[s]*std::exp(-gone)+PI*.8f*two[s]*std::exp(-.32f*gone)+many));
       }
       float f=std::exp(-tau);sum+=J*(T*(1-f));far+=now*T*(1-f);weight+=T*(1-f);T*=f;
     }
   }
   out.light=sum;out.through=T<.008f?0:T;out.far=weight>0?far/weight:1e6f;return out;
 }
};
}
