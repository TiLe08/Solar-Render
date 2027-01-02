// Ground: measured grids, modeled relief below their resolution, and a fast ray search.
#pragma once
#include "../rock/relief.hpp"
#include "../weather/core.hpp"
#include "snow.hpp"
#include "surf.hpp"
#include <functional>
namespace land{
enum{TREES=10,SHRUB=20,GRASS=30,CROP=40,BUILT=50,BARE=60,SNOW=70,WATER=80,WETLAND=90,MANGROVE=95,MOSS=100};
struct Data{int n;float step;vector<float> z,rgb;vector<uint8_t> cover,trees;vector<float> low,high,room,rise;float half()const{return step*(n/2);}};
struct Mix{float water=0,forest=0,grass=0,bare=0,built=0,shrub=0,crop=0,wet=0,moss=0;}; // Shares of the cover classes.
struct Level{int n;float step,half;vector<float> z;vector<vector<float>> top;vector<int> size;};
struct Ground{
 vector<Data> data;vector<Level> levels;const Noise *noise=nullptr;
 double R=7400000;float rough=1,reach=0,snowfall=0,fine=30,crumble=0; // crumble: more relief below half a meter, for loose soil.
 bool alignedCover=false; // Synthetic cover and terrain already share a shoreline.
 bool frozen=false; // Lakes carry ice and snow.
 float winter=0;snow::Field drifts; // winter: how much of the land lies under snow, from 0 to 1.
 surf::Shore shore;bool wild(float x,float y,float &s)const{if(!shore.on())return false;s=shore.away(x,y);return s<1200&&s>-surf::Shore::WIDE*1.5f;} // Where waves and beach replace the map.
 std::function<float(float,float,float)> waveHeight;
 std::function<float(float,float,float,float,float)> cut; // Gullies by place, slope and grid step.
 // Coarser data take over near the edge of each grid.
 template<class F> auto pick(float x,float y,F f)const{
   float r=std::max(std::abs(x),std::abs(y));
   for(size_t k=0;k<data.size();k++){
     float h=data[k].half()*.97f;if(r>=h&&k+1<data.size())continue;
     auto v=f(data[k]);float t=(r/h-.85f)/.15f;
     if(t>0&&k+1<data.size())return mix(v,f(data[k+1]),smooth(t));
     return v;
   }
   return f(data.back());
 }
 // Quadratic B-spline: smooth slopes without overshoot.
 template<class G> static auto spline(const Data &d,float x,float y,G get){
   float u=std::clamp(x/d.step+d.n/2,1.f,d.n-2.01f),v=std::clamp(y/d.step+d.n/2,1.f,d.n-2.01f);
   int i=int(u+.5f),j=int(v+.5f);float f=u-i,g=v-j;
   float a[3]={.5f*sq(.5f-f),.75f-f*f,.5f*sq(.5f+f)},b[3]={.5f*sq(.5f-g),.75f-g*g,.5f*sq(.5f+g)};
   decltype(get(0)) s{};
   for(int q=0;q<3;q++)for(int p=0;p<3;p++)s=s+get(size_t(j+q-1)*d.n+i+p-1)*(a[p]*b[q]);
   return s;
 }
 float raw(float x,float y)const{return pick(x,y,[&](const Data &d){return spline(d,x,y,[&](size_t i){return d.z[i];});});}
 V color(float x,float y)const{V c=dry(x,y);if(float s;wild(x,y,s)&&s<=0)c=mix(c,shore.beach*(1+.10f*(*noise)(x*.3,y*.3)),shore.dune(x,y,s));return c;}
 V dry(float x,float y)const{return pick(x,y,[&](const Data &d){return spline(d,x,y,[&](size_t i){return V{d.rgb[i*3],d.rgb[i*3+1],d.rgb[i*3+2]};});});}
 float canopy(float x,float y)const{return pick(x,y,[&](const Data &d){return spline(d,x,y,[&](size_t i){return float(d.trees[i]);});});}
 Mix cover(float x,float y)const{
   // Ten meter squares get irregular outlines.
   float wx=x+4.5f*(*noise)(x*.11,y*.11)+1.2f*(*noise)(x*.53+9,y*.53),wy=y+4.5f*(*noise)(x*.11+50,y*.11)+1.2f*(*noise)(x*.53,y*.53+30);
   if(alignedCover){wx=x;wy=y;}
   float r=std::max(std::abs(wx),std::abs(wy));size_t k=0;while(k+1<data.size()&&r>=data[k].half()*.95f)k++;
   const Data &d=data[k];Mix m;
   float u=std::clamp(wx/d.step+d.n/2,0.f,d.n-1.01f),v=std::clamp(wy/d.step+d.n/2,0.f,d.n-1.01f);int i=u,j=v;float f=u-i,g=v-j;
   for(int q=0;q<4;q++){
     float w=(q&1?f:1-f)*(q&2?g:1-g);
     switch(d.cover[size_t(j+(q>>1))*d.n+i+(q&1)]){
       case WATER:m.water+=w;break;case TREES:case MANGROVE:m.forest+=w;break;case GRASS:m.grass+=w;break;case CROP:m.crop+=w;break;
       case SHRUB:m.shrub+=w;break;case WETLAND:m.wet+=w;break;case MOSS:m.moss+=w;break;case BUILT:m.built+=w;break;default:m.bare+=w;}
   }
   if(float s;wild(x,y,s)){float w=shore.sea(x,y,s),b=w?0:shore.dune(x,y,s),k=1-std::max(w,b);if(!w&&s>-40){m.bare+=m.water;m.water=0;}for(float *v:{&m.water,&m.forest,&m.grass,&m.bare,&m.built,&m.shrub,&m.crop,&m.wet,&m.moss})*v*=k;m.water+=w;m.bare+=b;}
   return m;
 }
 static float snowy(V c){float hi=c.top(),lo=std::min({c.x,c.y,c.z});return step(.34f,.52f,luma(c))*step(.62f,.80f,lo/std::max(.01f,hi));}
 // Fractal relief finer than the measured grid. Amplitude follows ground type and slope.
 float relief(float x,float y,float z,float slope,const Mix &m,float snow,float cell)const{
   if(rough<=0)return 0;
   float rock=m.bare+.6f*m.moss+.4f*m.shrub;
   float k=.010f*(m.grass+m.wet)+.006f*m.crop+.016f*m.forest+.003f*m.built+rock*(.012f+.034f*std::min(1.2f,slope))+step(.55f,1.1f,slope)*.028f;
   k=mix(k,.006f+.02f*step(.8f,1.4f,slope),snow);
   float h=0,l=fine*1.1f;int i=0;float steep=step(.45f,.9f,slope);
   for(;l>cell*2.4f&&i<14;l*=.52f,i++){
     float a=k*l*(l<.4f?1.25f:1.f)*(1+crumble*step(.7f,.25f,l)*(1-steep));if(a<.00004f)break;
     float c=std::cos(1.3f*i+.4f),s=std::sin(1.3f*i+.4f);double u=(x*c+y*s)/l+13.7*i,v=(y*c-x*s)/l+5.1*i;
     float n=(*noise)(u,v);
     if(steep>0){V p{float(u),float(v),z/l*1.7f};float q=1-2*std::abs(noise->at(p));n=mix(n,.9f*q,steep);}
     h+=a*n;
   }
   return h*rough;
 }
 // Lowest and highest ground within a few steps of each height, for finding smeared cliffs.
 static constexpr float REACH=38;rock::Style stone;
 void bounds(Data &d)const{
   int r=std::lround(REACH/d.step);if(r<1)return;
   {vector<float> z=d.z;auto g=[&](int j,int i){return z[size_t(std::clamp(j,0,d.n-1))*d.n+std::clamp(i,0,d.n-1)];}; // The spline rounds edges off. Undo that beforehand.
    #pragma omp parallel for
    for(int j=0;j<d.n;j++)for(int i=0;i<d.n;i++){float m=0;for(int q=-1;q<=1;q++)for(int p=-1;p<=1;p++)m+=g(j+q,i+p)*(q?1:6)*(p?1:6)/64.f;d.z[size_t(j)*d.n+i]+=g(j,i)-m;}}
   d.rise.resize(d.z.size());
   for(int j=0;j<d.n;j++)for(int i=0;i<d.n;i++){auto g=[&](int j,int i){return d.z[size_t(std::clamp(j,0,d.n-1))*d.n+std::clamp(i,0,d.n-1)];};d.rise[size_t(j)*d.n+i]=std::hypot(g(j,i+1)-g(j,i-1),g(j+1,i)-g(j-1,i))/(2*d.step);}
   d.low=d.z;d.high=d.z;vector<float> a(d.z.size()),b(d.z.size());
   for(int turn=0;turn<2;turn++){
     #pragma omp parallel for
     for(int j=0;j<d.n;j++)for(int i=0;i<d.n;i++){
       float lo=1e9f,hi=-1e9f;for(int k=-r;k<=r;k++){int p=turn?i:std::clamp(i+k,0,d.n-1),q=turn?std::clamp(j+k,0,d.n-1):j;size_t at=size_t(q)*d.n+p;lo=std::min(lo,d.low[at]);hi=std::max(hi,d.high[at]);}
       a[size_t(j)*d.n+i]=lo;b[size_t(j)*d.n+i]=hi;}
     d.low.swap(a);d.high.swap(b);
   }
   // Half the width of the rock that stands above the middle of its walls. A thin tower must not break through.
   vector<float> &w=d.room;w.assign(d.z.size(),0);
   for(size_t i=0;i<w.size();i++)w[i]=d.high[i]-d.low[i]<25||d.z[i]>.6f*d.low[i]+.4f*d.high[i]?1e4f:0;
   auto pass=[&](int j,int i,int a,int b){size_t at=size_t(j)*d.n+i;auto g=[&](int q,int p){return q<0||p<0||q>=d.n||p>=d.n?1e4f:w[size_t(q)*d.n+p];};
     w[at]=std::min({w[at],g(j,i+b)+d.step,g(j+a,i)+d.step,g(j+a,i-1)+1.414f*d.step,g(j+a,i+1)+1.414f*d.step});};
   for(int j=0;j<d.n;j++)for(int i=0;i<d.n;i++)pass(j,i,-1,-1);
   for(int j=d.n-1;j>=0;j--)for(int i=d.n-1;i>=0;i--)pass(j,i,1,1);
   for(float &v:w)v=std::min(v,60.f);
   for(int turn=0;turn<2;turn++){
     #pragma omp parallel for
     for(int j=0;j<d.n;j++)for(int i=0;i<d.n;i++){float hi=0;for(int k=-r;k<=r;k++){int p=turn?i:std::clamp(i+k,0,d.n-1),q=turn?std::clamp(j+k,0,d.n-1):j;hi=std::max(hi,w[size_t(q)*d.n+p]);}a[size_t(j)*d.n+i]=hi;}
     w.swap(a);
   }
 }
 float crisp(float x,float y)const{
   return pick(x,y,[&](const Data &d){
     float z=spline(d,x,y,[&](size_t i){return d.z[i];});if(d.low.empty())return z;
     float lo=spline(d,x,y,[&](size_t i){return d.low[i];}),hi=spline(d,x,y,[&](size_t i){return d.high[i];});
     float half=spline(d,x,y,[&](size_t i){return d.room[i];});float steep=rock::ease(1.1f,2.3f,spline(d,x,y,[&](size_t i){return d.rise[i];}))*(d.step<15?1.f:0.f)+(d.step<15?0.f:1.f); // Gentle ground above and below a wall is real where the data are fine enough.
     return mix(z,rock::unsmear(z,lo,hi,2*REACH,mix(.27f,.5f,rock::ease(14,40,half))),steep);});
 }
 // Rock faces with joints, ledges and fallen blocks, see engine/rock. stony is 0 where soil covers the rock.
 float cliff(float x,float y,float z,float stony,float cell)const{
   auto at=[&](double a,double b){return crisp(float(a),float(b));};
   float e=std::max(5.f,2*cell),sx=(at(x+e,y)-at(x-e,y))/(2*e),sy=(at(x,y+e)-at(x,y-e))/(2*e),slope=std::hypot(sx,sy);
   float w=16,wx=at(x+w,y)-at(x-w,y),wy=at(x,y+w)-at(x,y-w),wide=std::max(1e-4f,std::hypot(wx,wy)),out=rock::ease(.7f,1.6f,wide/(2*w))*rock::buttress(x,y,cell,stone);
   if(out!=0)out*=pick(x,y,[&](const Data &d){return d.room.empty()?1.f:(d.step<15?.22f:1.f)*sq(std::min(1.f,spline(d,x,y,[&](size_t i){return d.room[i];})/55));});
   float h=rock::beds(at(x+wx/wide*out,y+wy/wide*out),x,y,std::min(slope,.95f)*rock::ease(1.5f,1.f,slope),cell,stone);
   return mix(z,h,stony);
 }
 bool isWater(float x,float y,const Mix &m,V c)const{if(float s;wild(x,y,s))return shore.sea(x,y,s);return !(frozen&&raw(x,y)>2)&&m.water>.5f&&snowy(c)<.5f&&luma(c)<.3f;}
 void bake(float first,int n){
   for(auto &d:data)if(d.step<=REACH)bounds(d);
   double far=data.back().half()*.96;
   int count=1;for(double h=first*(n/2);h<far;h*=2)count++;
   levels.resize(count);
   for(int k=count-1;k>=0;k--){
     Level &l=levels[k];l.n=n;l.step=first*std::pow(2.f,k);l.half=l.step*(n/2-1);l.z.resize(size_t(n)*n);
     #pragma omp parallel for schedule(dynamic,8)
     for(int j=0;j<n;j++)for(int i=0;i<n;i++){
       float x=(i-n/2)*l.step,y=(j-n/2)*l.step,r=std::max(std::abs(x),std::abs(y))/l.half,z;
       bool outer=k+1<count;
       if(outer&&r>=1)z=sample(levels[k+1],x,y);
       else{
         z=raw(x,y);
         float e=std::max(fine*.5f,l.step*2);
         float sx=(raw(x+e,y)-raw(x-e,y))/(2*e),sy=(raw(x,y+e)-raw(x,y-e))/(2*e),slope=std::hypot(sx,sy);
         if(l.step<20&&slope>.18f&&rough>0){
           Mix m=cover(x,y);V c=color(x,y);float stony=std::max(sat(m.bare+.6f*m.moss+.4f*m.shrub+.3f*m.grass),step(.9f,1.4f,slope))*step(.18f,.38f,slope)*std::min(1.f,rough);
           if(stony>0&&!isWater(x,y,m,c))z=cliff(x,y,z,stony*(1-.5f*std::max(snowy(c),snowfall)),l.step);
         }
         if(cut&&l.step<9&&slope>.1f){
           float w=14,ax=(raw(x+w,y)-raw(x-w,y))/(2*w),ay=(raw(x,y+w)-raw(x,y-w))/(2*w),near=step(35,140,std::hypot(x,y));
           if(near>0&&!isWater(x,y,cover(x,y),color(x,y)))z+=near*cut(x,y,ax,ay,l.step);
         }
         if(l.step*2.4f<fine*1.1f){
           Mix m=cover(x,y);V c=color(x,y);float dry=isWater(x,y,m,c)?0:step(.5f,.12f,m.water);if(float s;wild(x,y,s))dry*=1-.93f*shore.dune(x,y,s);
           if(dry>0)z+=dry*relief(x,y,z,slope,m,std::max(snowy(c),snowfall),l.step);
         }
         if(winter>0&&l.step<1.5f){
           Mix m=cover(x,y);V c=color(x,y);float lies=isWater(x,y,m,c)?0:std::max({step(.28f,.52f,luma(c)),m.forest,snowfall})*step(1.f,.6f,slope);
           if(lies>0)z+=lies*drifts.height(x,y,sat(1.4f*m.forest),l.step);
         }
         if(float s;wild(x,y,s))z=shore.level(x,y,z,l.step);
         if(waveHeight&&l.step<.7f&&std::abs(x)<100&&std::abs(y)<175)
           z+=waveHeight(x,y,l.step)*step(.3f,.95f,cover(x,y).water);
         z-=float((double(x)*x+double(y)*y)/(2*R));
         if(outer&&r>.9f)z=mix(z,sample(levels[k+1],x,y),smooth((r-.9f)*10));
       }
       l.z[size_t(j)*n+i]=z;
     }
     // Highest point of ever larger squares, so that rays can skip empty air.
     int m=n-1;const vector<float> *below=nullptr;
     while(m>=1){
       vector<float> t(size_t(m)*m);
       for(int j=0;j<m;j++)for(int i=0;i<m;i++){
         float v;
         if(!below){const float *p=&l.z[size_t(j)*n+i];v=std::max({p[0],p[1],p[n],p[n+1]});}
         else{int w=l.size.back(),a=std::min(2*i+1,w-1),b=std::min(2*j+1,w-1);const auto &q=*below;v=std::max({q[size_t(2*j)*w+2*i],q[size_t(2*j)*w+a],q[size_t(b)*w+2*i],q[size_t(b)*w+a]});}
         t[size_t(j)*m+i]=v;
       }
       l.top.push_back(std::move(t));l.size.push_back(m);below=&l.top.back();if(m==1)break;m=(m+1)/2;
     }
   }
   reach=levels.back().half*.999f;
 }
 static float sample(const Level &l,float x,float y){
   float u=std::clamp(x/l.step+l.n/2,0.f,l.n-1.001f),v=std::clamp(y/l.step+l.n/2,0.f,l.n-1.001f);int i=u,j=v;float f=u-i,g=v-j;
   const float *p=&l.z[size_t(j)*l.n+i];return mix(mix(p[0],p[1],f),mix(p[l.n],p[l.n+1],f),g);
 }
 const Level &around(float x,float y)const{float r=std::max(std::abs(x),std::abs(y));for(auto &l:levels)if(r<l.half)return l;return levels.back();}
 float height(float x,float y)const{return sample(around(x,y),x,y);}
 V normal(float x,float y,float foot)const{
   const Level &l=around(x,y);float e=std::max(l.step,foot);
   return V{height(x-e,y)-height(x+e,y),height(x,y-e)-height(x,y+e),2*e}.unit();
 }
 // The broken face of a wall, see rock::carve. steep is 0 where the smooth ground is the surface.
 struct Wall{V out;float steep=0,lean=1,apron=0,most=1e9f,rim=1e9f;bool plain()const{return steep<=0&&apron<=0;}};
 static constexpr float BURIED=2.4f; // Fallen blocks stand in a bed that lies this much below the measured slope.
 Wall wall(float x,float y)const{
   V n=normal(x,y,std::max(5.f,2*around(x,y).step));float slope=std::sqrt(1-n.z*n.z)/std::max(.02f,n.z);Wall w;
   w.lean=slope;w.out=V{n.x,n.y,0}.unit();if(rough<=0||slope<.2f)return w;
   Mix m=cover(x,y);float soil=sat(m.forest+.8f*m.grass+m.crop); // Soil and roots hold together what bare rock would not.
   w.steep=rock::ease(.6f+.5f*soil,1.2f+.6f*soil,slope);w.apron=rock::ease(.20f,.42f,slope)*rock::ease(1.1f,.7f,slope)*step(.35f,.8f,m.bare+m.shrub+.5f*m.grass);
   if(w.apron>0){V b=normal(x,y,22);w.apron*=rock::ease(.20f,.36f,std::sqrt(1-b.z*b.z)/std::max(.02f,b.z));} // Debris lies on long slopes, not on every knoll.
   if(w.steep>0)pick(x,y,[&](const Data &d){if(d.room.empty())return 0.f;w.most=.38f*spline(d,x,y,[&](size_t i){return d.room[i];});w.rim=spline(d,x,y,[&](size_t i){return d.high[i];});
     if(d.step<15)w.steep*=rock::ease(.45f,.95f,spline(d,x,y,[&](size_t i){return d.rise[i];}));return 0.f;}); // Where fine data show no steep rock, there is no wall.
   return w;
 }
 float carve(V p,float foot,const Wall &w)const{double z=p.z+(double(p.x)*p.x+double(p.y)*p.y)/(2*R);float c=rock::carve(p.x,p.y,z,foot,stone,std::max(0.f,w.rim-float(z)),w.out.x,w.out.y);
   return w.steep*std::min(1.f,rough)*std::min(c*std::min(1.f,w.most/(.36f*stone.block)),w.most*1.4f);}
 float sink(V p,float foot,const Wall &w)const{return w.apron<=0?0:w.apron*(BURIED-std::min(BURIED,std::max(rock::rubble(p.x,p.y,foot,stone.rubble,stone),rock::ledge(p.x,p.y,p.z+(double(p.x)*p.x+double(p.y)*p.y)/(2*R),foot,stone))));}
 V wallNormal(V p,float foot,const Wall &w)const{
   V n=normal(p.x,p.y,std::max(4.f,3*around(p.x,p.y).step));float e=std::max(.004f,.7f*foot);
   if(w.apron>0){float c=sink(p,foot,w);n=(n+V{sink(p+V{e,0,0},foot,w)-c,sink(p+V{0,e,0},foot,w)-c,0}*(n.z/e)).unit();}
   if(w.steep<=0)return n;
   float c=carve(p,foot,w);
   return (n+V{carve(p+V{e,0,0},foot,w)-c,carve(p+V{0,e,0},foot,w)-c,carve(p+V{0,0,e},foot,w)-c}*(held(p,c,w)/e)).unit();
 }
 // A thin crest has nothing behind it that could hold the pieces of a broken top, so there the rock stays whole.
 float held(V p,float cut,const Wall &w)const{if(cut<=0)return 1;float in=cut+3;return step(-8,0,height(p.x-w.out.x*in,p.y-w.out.y*in)-p.z);}
 // True inside the rock. cut is how far it has broken back here.
 bool solid(V p,float foot,const Wall &w,float &cut)const{
   cut=w.steep>0?carve(p,foot,w):0;
   cut*=held(p,cut,w);
   float low=sink(p,foot,w);bool in=p.z<height(p.x+w.out.x*cut,p.y+w.out.y*cut)-low;cut+=low;return in;
 }
 // Where something would lie or grow: broken ground is lower than the smooth slope. False on a wall.
 bool rest(float x,float y,float &z)const{
   z=height(x,y);Wall w=wall(x,y);if(w.plain())return true;if(w.steep>.25f)return false;
   float cut;for(int k=0;k<60;k++,z-=.06f)if(solid({x,y,z},.03f,w,cut))return true;return false;
 }
 // Like trace, with broken walls. foot is the size of the smallest shape that matters, growing by spread per meter.
 float find(V o,V d,float far,float foot,float spread=0,float t=0)const{
   for(int turn=0;turn<24;turn++){
     t=trace(o,d,far,t);if(t<0)return t;
     V p=o+d*t;Wall w=wall(p.x,p.y);if(w.plain())return t;
     float f=foot+spread*t;if(f>4)return t;
     float before=t;bool left=false;
     for(int i=0;i<160;i++){
       p=o+d*t;w=wall(p.x,p.y);float over=p.z-height(p.x,p.y);if(over>0&&i){left=true;break;}
       float cut;bool rock=solid(p,f,w,cut);
       if(rock){ // Close in on its surface.
         float a=before,b=t;if(i)for(int s=0;s<5;s++){float m=.5f*(a+b);V q=o+d*m;float c;if(solid(q,f,wall(q.x,q.y),c))b=m;else a=m;}
         return i?a:t;
       }
       before=t;float go=.4f*(cut+over/std::max(.5f,w.lean));if(w.most<12||w.rim-p.z-(double(p.x)*p.x+double(p.y)*p.y)/(2*R)<30)go=std::min(go,1.2f); // A crest is thin. Do not step across it.
         t+=std::max(f*(1+.04f*i),go);if(t>far)return -1;
     }
     if(!left)return t;
   }
   return t;
 }
 // Distance to the ground, or a negative number.
 float trace(V o,V d,float far,float t=0)const{
   auto K=[](float a){return std::abs(a)<1e-9f?(a<0?-1e-9f:1e-9f):a;};
   V q{K(d.x),K(d.y),K(d.z)};
   float begin=std::max(std::abs(o.x+q.x*t),std::abs(o.y+q.y*t));
   for(const Level &l:levels){
     if(begin>l.half)continue; // Starts outside this square. A coarser one has the same ground.
     float ex=((q.x>0?l.half:-l.half)-o.x)/q.x,ey=((q.y>0?l.half:-l.half)-o.y)/q.y,end=std::min({ex,ey,far});
     if(end<=t)continue;
     int k=std::min<int>(l.size.size()-1,3);int guard=0;
     while(t<end&&guard++<6000){
       float x=o.x+q.x*t,y=o.y+q.y*t,cell=l.step*(1<<k);
       float u=(x+l.step*(l.n/2))/cell,v=(y+l.step*(l.n/2))/cell;
       // Step a hair inside the next square.
       int i=std::floor(u+(q.x>0?1e-4f:-1e-4f)),j=std::floor(v+(q.y>0?1e-4f:-1e-4f)),m=l.size[k];
       i=std::clamp(i,0,m-1);j=std::clamp(j,0,m-1);
       float tx=((i+(q.x>0))*cell-l.step*(l.n/2)-o.x)/q.x,ty=((j+(q.y>0))*cell-l.step*(l.n/2)-o.y)/q.y;
       float next=std::min({std::max(tx,t),std::max(ty,t),end});if(next<=t)next=t+std::max(1e-5f,t*2e-7f+cell*1e-3f);
       float low=o.z+std::min(d.z*t,d.z*next);
       if(low>l.top[k][size_t(j)*m+i]){t=next;if(k+1<int(l.size.size())&&((q.x>0?i&1:!(i&1))||(q.y>0?j&1:!(j&1))))k++;continue;}
       if(k>0){k--;continue;}
       // One square of the grid: solve the bilinear patch by bisection of a sign change.
       auto gap=[&](float s){return o.z+d.z*s-sample(l,o.x+q.x*s,o.y+q.y*s);};
       float a=t,b=next,ga=gap(a),gb=gap(b),mid=.5f*(a+b);
       if(ga<=0)return a;
       if(gb>0){float gm=gap(mid);if(gm<=0){b=mid;gb=gm;}}
       if(gb<=0){for(int s=0;s<7;s++){float c=a+(b-a)*std::clamp(ga/(ga-gb),.05f,.95f),g=gap(c);if(g>0){a=c;ga=g;}else{b=c;gb=g;}}return b;}
       t=next;
     }
     if(t>=far)return -1;
   }
   return -1;
 }
};
}
