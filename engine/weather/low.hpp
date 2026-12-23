// What floats and falls between the clouds and the ground: fog, rain and snow.
#pragma once
#include "clouds.hpp"
namespace low{
// Fog fills everything below one height above sea level, so it lies in valleys and hills stand out of it.
struct Fog{float ext=0,top=0,soft=60,patchy=.5f;};
struct Air{
 Fog fog;const clouds::Sky *sky=nullptr;V blow{1,0,0};
 bool any()const{if(fog.ext>0)return true;for(auto &l:sky->layers)if(l.rain>0)return true;return false;}
 float ceiling()const{float h=fog.ext>0?fog.top+.8f*fog.soft:-1e9f;for(auto &l:sky->layers)if(l.rain>0)h=std::max(h,l.base+rise(l));return h;}
 // Rain begins inside a tower, but right at the base of a sheet.
 static float rise(const clouds::Layer &l){return l.kind==clouds::SHEET?120:550;}
 float mist(V p,float z)const{
   if(fog.ext<=0||z>fog.top+.8f*fog.soft)return 0;
   auto &n=sky->noise;V q=p;q.z=z;
   float lift=(n.at(n.soft,q*(1/420.f))-.5f)*1.1f+(n.at(n.bump,q*(1/170.f))-.6f)*.5f+(n.at(n.soft,q*(1/60.f))-.5f)*.25f;
   float d=(fog.top-z)/fog.soft+fog.patchy*lift;return fog.ext*sat(d);
 }
 // Extinction by rain and by snow at a place.
 void fall(V p,float z,float &rain,float &snow)const{
   rain=snow=0;
   for(auto &l:sky->layers){
     if(l.rain<=0||z>l.base+rise(l))continue;
     float depth=std::max(0.f,l.base-z),lean=std::min(2500.f,depth*sky->speed/(l.snow>.5f?1.2f:7.f)); // Wind carries it along while it falls.
     auto &n=sky->noise;V g=p-blow*lean;g.z=z*.10f; // Small drops drift further than large ones and gusts tear at the curtain, so its edge frays.
     lean*=.75f+.6f*n.at(n.soft,g*(1/2300.f));V gust{n.at(n.soft,g*(1/3100.f))-.5f,n.at(n.soft,g*(1/3100.f)+V{.37f,.61f,.13f})-.5f,0};
     V from=p-blow*lean+gust*(l.kind==clouds::SHEET?0:std::min(2200.f,900+depth));
     if(clouds::Sky::absent(l,from))continue;
     V q=sky->place(from);float x=q.x/l.dx,y=q.y/l.dx,X=std::floor(x),Y=std::floor(y);auto f=[&](float a){int i=int(a)%l.n;return i<0?i+l.n:i;};
     int i=f(X),j=f(Y),I=f(X+1),J=f(Y+1);float w=mix(mix(l.wet[size_t(j)*l.n+i],l.wet[size_t(j)*l.n+I],x-X),mix(l.wet[size_t(J)*l.n+i],l.wet[size_t(J)*l.n+I],x-X),y-Y);
     if(w<=0)continue;
     V s=p-blow*lean;s.z=z*.12f; // Shafts: long upright streaks.
     w*=.15f+1.5f*smooth(1.6f*n.at(n.soft,s*(1/700.f))-.3f)*(.55f+.9f*n.at(n.soft,s*(1/190.f)));
     w*=l.rain*(1-l.virga*sat(depth/std::max(300.f,.8f*l.base)))*step(l.base+rise(l),l.base+.5f*rise(l)-120,z);
     (l.snow>.5f?snow:rain)+=w;
   }
 }
 // Optical depth toward a light source.
 float toward(V p,V d)const{
   float z=sky->heightOf(p),top=ceiling();if(z>=top||d.z<=.005f)return 0;
   float tau=0,far=std::min(40000.f,(top-z)/d.z),last=0;constexpr int n=10;
   for(int i=0;i<n;i++){float to=far*sq((i+1.f)/n);V q=p+d*(.5f*(to+last));float h=sky->heightOf(q),r,s;fall(q,h,r,s);tau+=(mist(q,h)+r+s)*(to-last);last=to;}
   return tau;
 }
 // Scattering by large round drops, with the main and the secondary bow. Angles from Descartes, Airy width.
 static V bow(float c){
   float a=std::acos(std::clamp(-c,-1.f,1.f))*57.29578f;auto lobe=[](float a,float m,float w){return std::exp(-.5f*sq((a-m)/w));};
   float inner=.035f*step(42,30,a);
   return V{inner+.0922f*lobe(a,42.2f,.46f)+.0297f*lobe(a,50.6f,.9f),inner+.0806f*lobe(a,41.5f,.46f)+.0259f*lobe(a,51.9f,.9f),inner+.0756f*lobe(a,40.6f,.48f)+.0243f*lobe(a,53.6f,1.f)};
 }
 clouds::Result march(V o,V d,float limit,float jitter)const{
   using clouds::Sky;clouds::Result out;float top=ceiling(),a=0,b=std::min(limit,150000.f);
   float z0=o.z;if(z0>top){if(d.z>=0||!sky->ring(z0,d,top,a))return out;}else{float e;if(sky->ring(z0,d,top,e))b=std::min(b,e);}
   if(b<=a)return out;
   auto &src=sky->src;int lights=std::min<size_t>(4,src.size());V beam[4],arc[4];float mist1[4],mist2[4],wet1[4],ice1[4];
   V m=o+d*(a+.3f*std::min(b-a,20000.f));
   for(int s=0;s<lights;s++){
     float c=d.dot(src[s].dir);beam[s]=sky->a->beam(std::max(0.f,sky->heightOf(m)),src[s].dir,src[s].power,m.x,m.y);
     mist1[s]=Sky::drops(12,c);mist2[s]=.7f*Sky::lobe(.55f,c)+.3f*Sky::lobe(-.2f,c);
     wet1[s]=.5f*Sky::lobe(.985f,c)+.42f*Sky::lobe(.72f,c);ice1[s]=.5f*Sky::lobe(.97f,c)+.35f*Sky::lobe(.6f,c)+.15f*Sky::lobe(-.2f,c);arc[s]=bow(c);
   }
   V sum{};float T=1,far=0,weight=0,t=a;uint32_t dice=scramble(uint32_t(jitter*16777216.f)+77);V before[4];float covered=1;float next=-1;
   for(int i=0;i<600&&t<b&&T>.01f;i++){
     dice=scramble(dice+0x9e3779b9u);
     float dt=std::clamp(.07f*(t-a)+.04f*t,6.f,350.f);V p=o+d*(t+dt*unit(dice));float z=sky->heightOf(p),e=mist(p,z),r,s;
     if(e>0)dt=std::max(4.f,std::min(dt,.5f/e));
     dt=std::min(dt,b-t);fall(p,z,r,s);float all=e+r+s;if(all<=1e-8f){t+=dt;continue;}
     float tau=all*dt,now=t+.5f*dt;t+=dt;
     if(now>next){ // Shadows of the clouds change slowly along the ray.
       float over=0;for(auto &l:sky->layers)if(l.kind!=clouds::ICE&&z<l.base+l.thick){V q=sky->place(p);q.z=std::max(.5f*l.dz,z-l.base);over+=Sky::grid(l,l.up,q);}
       covered=1/(1+.11f*over);
       for(int k=0;k<lights;k++){float w=sky->shade(p,k),g=std::exp(-w);before[k]={g,(1-g)*.45f/(1+.11f*w),0};}
       next=now+std::max(60.f,.04f*now);
     }
     float above=e>0?fog.ext*std::max(0.f,fog.top-z):0,under=fog.ext>0?e*60:0;
     V J=(sky->ambient*(.55f/(1+.11f*above))+sky->floor*(.45f/(1+.11f*under)))*covered;
     if(sky->flash)J+=sky->flash(p)*(.25f*(e+.30f*r+.5f*s)/all); // Large drops send most light onwards, a bolt seen from the side gets little of it.
     for(int k=0;k<lights;k++){
       if(beam[k].top()<=0)continue;float gone=above/std::max(.05f,src[k].dir.z),direct=before[k].x,spread=before[k].y;
       V one=V{1,1,1}*(e*(mist1[k]*std::exp(-gone)+.8f*mist2[k]*std::exp(-.32f*gone))+r*wet1[k]+s*ice1[k])+arc[k]*r;
       float many=(e*.80f*std::pow(1+.13f*gone,-1.35f)*std::min(1.f,.3f+gone)+(r+s)*.12f)*std::max(.15f,src[k].dir.z);
       J+=beam[k]*(one*(PI*direct/all)+V{1,1,1}*(many/all*(direct+spread)+.8f*spread*std::max(.1f,src[k].dir.z)));
     }
     float f=std::exp(-tau);sum+=J*(T*(1-f));far+=now*T*(1-f);weight+=T*(1-f);T*=f;
   }
   out.light=sum;out.through=T<.012f?0:T;out.far=weight>0?far/weight:1e6f;return out;
 }
};
}
