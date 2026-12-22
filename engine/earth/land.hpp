// Ground: measured grids, modeled relief below their resolution, and a fast ray search.
#pragma once
#include "core.hpp"
namespace land{
enum{TREES=10,SHRUB=20,GRASS=30,CROP=40,BUILT=50,BARE=60,SNOW=70,WATER=80,WETLAND=90,MANGROVE=95,MOSS=100};
struct Data{int n;float step;vector<float> z,rgb;vector<uint8_t> cover,trees;float half()const{return step*(n/2);}};
struct Mix{float water=0,forest=0,grass=0,bare=0,built=0,shrub=0,crop=0,wet=0,moss=0;}; // Shares of the cover classes.
struct Level{int n;float step,half;vector<float> z;vector<vector<float>> top;vector<int> size;};
struct Ground{
 vector<Data> data;vector<Level> levels;const Noise *noise=nullptr;
 double R=7400000;float rough=1,reach=0,snowfall=0,fine=30;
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
 V color(float x,float y)const{return pick(x,y,[&](const Data &d){return spline(d,x,y,[&](size_t i){return V{d.rgb[i*3],d.rgb[i*3+1],d.rgb[i*3+2]};});});}
 float canopy(float x,float y)const{return pick(x,y,[&](const Data &d){return spline(d,x,y,[&](size_t i){return float(d.trees[i]);});});}
 Mix cover(float x,float y)const{
   // Ten meter squares get irregular outlines.
   float wx=x+4.5f*(*noise)(x*.11,y*.11)+1.2f*(*noise)(x*.53+9,y*.53),wy=y+4.5f*(*noise)(x*.11+50,y*.11)+1.2f*(*noise)(x*.53,y*.53+30);
   float r=std::max(std::abs(wx),std::abs(wy));size_t k=0;while(k+1<data.size()&&r>=data[k].half()*.95f)k++;
   const Data &d=data[k];Mix m;
   float u=std::clamp(wx/d.step+d.n/2,0.f,d.n-1.01f),v=std::clamp(wy/d.step+d.n/2,0.f,d.n-1.01f);int i=u,j=v;float f=u-i,g=v-j;
   for(int q=0;q<4;q++){
     float w=(q&1?f:1-f)*(q&2?g:1-g);
     switch(d.cover[size_t(j+(q>>1))*d.n+i+(q&1)]){
       case WATER:m.water+=w;break;case TREES:case MANGROVE:m.forest+=w;break;case GRASS:m.grass+=w;break;case CROP:m.crop+=w;break;
       case SHRUB:m.shrub+=w;break;case WETLAND:m.wet+=w;break;case MOSS:m.moss+=w;break;case BUILT:m.built+=w;break;default:m.bare+=w;}
   }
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
     float a=k*l*(l<.4f?1.25f:1.f);if(a<.00004f)break;
     float c=std::cos(1.3f*i+.4f),s=std::sin(1.3f*i+.4f);double u=(x*c+y*s)/l+13.7*i,v=(y*c-x*s)/l+5.1*i;
     float n=(*noise)(u,v);
     if(steep>0){V p{float(u),float(v),z/l*1.7f};float q=1-2*std::abs(noise->at(p));n=mix(n,.9f*q,steep);}
     h+=a*n;
   }
   return h*rough;
 }
 // Height data smear cliffs into ramps. Give steep rock its ledges, joints and gullies back.
 float crag(float x,float y,float z,float slope,const Mix &m,float cell)const{
   float rock=std::max(sat(m.bare+.6f*m.moss+.35f*m.shrub+.25f*m.grass),step(1.f,1.5f,slope)),steep=step(.55f,1.1f,slope)*rock*rough;
   if(steep<=0)return 0;
   float h=0,zz=z+.03f*x-.02f*y+5*(*noise)(x/160,y/160);
   for(float l=34;l>cell*2.5f&&l>.7f;l*=.47f){
     // Joints: grooves that run down the face. Deeper where the rock is steeper.
     double u=(x+.3f*y)/l+l*3.1,v=(y-.3f*x)/l;float q=std::abs((*noise)(u,v));h-=std::min(1.6f,slope)*l*.20f*step(.32f,0,q)*step(-.5f,.3f,(*noise)(u*.31+4,v*.31));
     h+=std::min(1.6f,slope)*l*.10f*(*noise)(u*.7+9,v*.7);
     // Beds of unequal strength: hard ones stand as steps, soft ones as slopes. Never folds back.
     float a=zz/(l*.62f)+.6f*(*noise)(x/(l*9)+l,y/(l*9));h+=l*.62f*.13f*std::sin(6.2832f*a)*(.55f+.45f*(*noise)(zz/(l*2.3f)+l,3.7));
   }
   return h*steep;
 }
 bool isWater(float x,float y,const Mix &m,V c)const{return m.water>.5f&&snowy(c)<.5f&&luma(c)<.3f;}
 void bake(float first,int n){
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
         if(l.step*2.4f<fine*1.1f){
           Mix m=cover(x,y);V c=color(x,y);float dry=isWater(x,y,m,c)?0:step(.5f,.12f,m.water);
           if(dry>0)z+=dry*relief(x,y,z,slope,m,std::max(snowy(c),snowfall),l.step);
         }
         if(l.step<13&&slope>.55f){Mix m=cover(x,y);V c=color(x,y);if(!isWater(x,y,m,c))z+=crag(x,y,z,slope,m,l.step)*(1-.6f*std::max(snowy(c),snowfall));}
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
