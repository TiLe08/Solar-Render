// Clouds in up to three layers. How much sky they cover and how high they float comes from the
// weather data. Where each cloud stands and its shape is modeled.
#pragma once
#include "air.hpp"
namespace clouds{
constexpr int T=96;
struct Volume{ // Tiled Perlin-Worley noise, 0 to 1.
 vector<float> a;
 void make(uint32_t seed){
   a.resize(size_t(T)*T*T);
   auto wrap=[](int i,int n){return ((i%n)+n)%n;};
   auto worley=[&](float x,float y,float z,int n,uint32_t k){
     x*=n;y*=n;z*=n;int i=x,j=y,l=z;float best=9;
     for(int c=-1;c<=1;c++)for(int b=-1;b<=1;b++)for(int q=-1;q<=1;q++){
       uint32_t h=scramble(wrap(i+q,n)+n*(wrap(j+b,n)+n*wrap(l+c,n)),seed+k);
       float u=i+q+unit(h)-x,v=j+b+unit(scramble(h))-y,w=l+c+unit(scramble(h+77))-z;best=std::min(best,u*u+v*v+w*w);
     }
     return 1-std::min(1.f,std::sqrt(best));
   };
   auto value=[&](float x,float y,float z,int n,uint32_t k){
     x*=n;y*=n;z*=n;int i=x,j=y,l=z;float u=smooth(x-i),v=smooth(y-j),w=smooth(z-l);
     auto g=[&](int p,int q,int r){return unit(scramble(wrap(i+p,n)+n*(wrap(j+q,n)+n*wrap(l+r,n)),seed+k));};
     return mix(mix(mix(g(0,0,0),g(1,0,0),u),mix(g(0,1,0),g(1,1,0),u),v),mix(mix(g(0,0,1),g(1,0,1),u),mix(g(0,1,1),g(1,1,1),u),v),w);
   };
   #pragma omp parallel for schedule(dynamic)
   for(int k=0;k<T;k++)for(int j=0;j<T;j++)for(int i=0;i<T;i++){
     float x=(i+.5f)/T,y=(j+.5f)/T,z=(k+.5f)/T;
     float p=.5f*value(x,y,z,5,1)+.28f*value(x,y,z,10,2)+.14f*value(x,y,z,20,3)+.08f*value(x,y,z,40,4);
     float w=.55f*worley(x,y,z,6,5)+.3f*worley(x,y,z,12,6)+.15f*worley(x,y,z,24,7);
     a[(size_t(k)*T+j)*T+i]=.45f*p+.55f*w;
   }
 }
 float at(float x,float y,float z)const{
   x-=std::floor(x);y-=std::floor(y);z-=std::floor(z);x*=T;y*=T;z*=T;int i=x,j=y,k=z;float u=x-i,v=y-j,w=z-k;
   i%=T;j%=T;k%=T;int I=(i+1)%T,J=(j+1)%T,K=(k+1)%T;auto g=[&](int p,int q,int r){return a[(size_t(r)*T+q)*T+p];};
   return mix(mix(mix(g(i,j,k),g(I,j,k),u),mix(g(i,J,k),g(I,J,k),u),v),mix(mix(g(i,j,K),g(I,j,K),u),mix(g(i,J,K),g(I,J,K),u),v),w);
 }
};
struct Layer{float base,thick,cover,ext,cell;int kind;float cut=0,span=.2f;}; // kind 0 cumulus, 1 sheet, 2 cirrus.
struct Result{V light;float through=1,far=0;};
struct Sky{
 vector<Layer> layers;Volume noise;const Noise *flat=nullptr;double R=6371000;V wind{1,0,0};float ox=0,oy=0;
 vector<air::Source> src;vector<V> sunlight,moonlight;V ambient,floor;const air::Air *a=nullptr;
 float shape(const Layer &l,V p,float h)const{ // Without threshold.
   float s=1/l.cell;
   if(l.kind==2){
     float u=(p.x*wind.x+p.y*wind.y)/l.cell,v=(p.y*wind.x-p.x*wind.y)/l.cell;
     float w=flat->fractal(u*.6f+3,v*.6f+ox,3);
     return .5f+.5f*(.65f*flat->fractal(u*.35f+.8f*w,v*1.9f+1.3f*w+oy,6,.58f)+.35f*flat->fractal(u*.25f+9,v*.25f+4,3));
   }
   float big=noise.at(p.x*s+ox,p.y*s+oy,p.z*s*(l.kind?.8f:1.f)+.31f);
   float wide=.5f+.5f*flat->fractal(p.x*s*.45f+ox,p.y*s*.45f+oy,2);
   return l.kind?.75f*big+.25f*wide:.7f*big+.3f*wide;
 }
 float profile(const Layer &l,float h)const{
   if(l.kind==0)return step(0,.07f,h)*std::pow(sat(1-h),.55f);
   return step(0,.2f,h)*step(1,.6f,h);
 }
 float density(const Layer &l,V p,float h,bool fine=true)const{
   if(l.kind==0)h-=.10f+.10f*flat->fractal(p.x/700+3,p.y/700,3); // The base is level, but not cut with a knife.
   if(h<=0||h>=1)return 0;
   float d=(shape(l,p,h)-l.cut)/l.span;
   if(l.kind==0)d=d-.75f*(1-profile(l,h));else d*=profile(l,h);
   if(d<=0)return 0;
   if(d<1.1f){
     // Smaller and smaller lumps eat into the edge.
     float s=(l.kind?5.f:6.f)/l.cell,q=noise.at(p.x*s,p.y*s,p.z*s);
     if(fine){float t=s*4.3f;float u=t*3.7f,v=u*3.3f;q=.58f*q+.24f*noise.at(p.x*t+.3f,p.y*t,p.z*t)+.11f*noise.at(p.x*u,p.y*u+.6f,p.z*u)+.07f*noise.at(p.x*v+.1f,p.y*v,p.z*v+.4f);}
     d-=(1.1f-d)*1.05f*(1-q)*(l.kind?(l.cover<.92f?1.f:.6f):mix(.3f,1.05f,smooth(h*3.5f)));
   }
   return sat(d*(l.kind&&l.cover<.92f?4.5f:3.f))*l.ext;
 }
 void init(const Noise &n,uint32_t seed){
   flat=&n;noise.make(seed);ox=unit(scramble(seed+5))*7;oy=unit(scramble(seed+6))*7;
   for(auto &l:layers){
     // Find the threshold that covers the requested share of the sky, seen from below.
     constexpr int m=110;vector<float> top(m*m);
     #pragma omp parallel for
     for(int j=0;j<m;j++)for(int i=0;i<m;i++){
       float best=0;V p{(i-m/2)*l.cell*.21f,(j-m/2)*l.cell*.21f,0};
       for(int k=0;k<(l.kind==2?1:9);k++){float h=(k+.7f)/9.6f;p.z=l.base+h*l.thick;
         float v=shape(l,p,h);if(l.kind==0)v-=l.span*.75f*(1-profile(l,h));best=std::max(best,v);}
       top[j*m+i]=best;
     }
     std::sort(top.begin(),top.end());
     int at=std::clamp(int((1-l.cover)*m*m),0,m*m-1);l.cut=top[at]-(l.cover>.97f?.6f*l.span:0)-.02f;
     if(l.kind==2)continue;
     // The lumps at the edge take some cover away again. Correct for it by counting real columns.
     for(int turn=0;turn<7;turn++){
       int hit=0;constexpr int w=70;
       #pragma omp parallel for reduction(+:hit)
       for(int k=0;k<w*w;k++){V p{(k%w-w/2)*l.cell*.23f,(k/w-w/2)*l.cell*.23f,0};float tau=0;
         for(int q=0;q<10;q++){float h=(q+.5f)/10;p.z=l.base+h*l.thick;tau+=density(l,p,h)*l.thick*.1f;}hit+=tau>.6f;}
       l.cut+=(float(hit)/(w*w)-l.cover)*l.span*(l.cover>.97f?0.f:.9f);
     }
   }
 }
 float heightOf(V p)const{return p.z+(p.x*p.x+p.y*p.y)/(2*R);}
 // Optical depth towards the source.
 float shade(V p,V s,const Layer *only=nullptr)const{
   float tau=0;
   for(auto &l:layers){
     if(only&&&l!=only)continue;
     float z=heightOf(p);if(z>l.base+l.thick||s.z<.005f)continue;
     float t0=std::max(0.f,(l.base-z)/s.z),t1=(l.base+l.thick-z)/s.z;t1=std::min(t1,t0+l.thick*5);
     if(l.kind==2){V q=p+s*(.5f*(t0+t1));tau+=density2(l,q)/std::max(.1f,s.z);continue;}
     int n=only?6:10;
     for(int i=0;i<n;i++){float a=t0+(t1-t0)*sq(i/float(n)),b=t0+(t1-t0)*sq((i+1.f)/n);if(!only){a=t0+(t1-t0)*i/n;b=t0+(t1-t0)*(i+1)/n;}
       V q=p+s*(.5f*(a+b));tau+=density(l,q,(heightOf(q)-l.base)/l.thick,!only||i<3)*(b-a);}
   }
   return tau;
 }
 float density2(const Layer &l,V p)const{return sat((shape(l,p,.5f)-l.cut)/l.span*.8f)*l.ext*l.thick;}
 // Share of direct light and of all light that gets down through the clouds. Two-stream, g .85.
 static float diffuse(float tau){return 1/(1+.75f*.15f*tau);}
 float phase(const Layer &l,float c)const{
   auto hg=[](float g,float c){return (1-g*g)/(4*PI*std::pow(1+g*g-2*g*c,1.5f));};
   return l.kind==2?.75f*hg(.80f,c)+.25f*hg(-.1f,c):.7f*hg(.85f,c)+.3f*hg(-.2f,c);
 }
 bool ring(float z0,V d,float h,float &t)const{ // First distance at which the ray reaches this height.
   double A=(d.x*d.x+d.y*d.y)/(2*R),B=d.z,C=z0-h;
   if(A<1e-12){if(std::abs(B)<1e-9)return false;t=-C/B;return t>0;}
   double q=B*B-4*A*C;if(q<0)return false;q=std::sqrt(q);double a=(-B-q)/(2*A),b=(-B+q)/(2*A);t=a>0?a:b;return t>0;
 }
 Result march(V o,V d,float limit,float jitter,int quality)const{
   Result out;V sum{};float T=1,far=0,weight=0;
   vector<int> order(layers.size());for(size_t i=0;i<order.size();i++)order[i]=i;
   std::sort(order.begin(),order.end(),[&](int a,int b){return std::abs(layers[a].base-o.z)<std::abs(layers[b].base-o.z);});
   for(int k:order){
     const Layer &l=layers[k];float a=0,b=0;bool in=o.z>l.base&&o.z<l.base+l.thick;
     if(o.z<=l.base){if(!ring(o.z,d,l.base,a)||!ring(o.z,d,l.base+l.thick,b))continue;}
     else if(in){float p=1e9,q=1e9;ring(o.z,d,l.base,p);ring(o.z,d,l.base+l.thick,q);if(p<=0)p=1e9;if(q<=0)q=1e9;b=std::min(p,q);}
     else{if(d.z>=0||!ring(o.z,d,l.base+l.thick,a))continue;if(!ring(o.z,d,l.base,b))b=a+60000;}
     b=std::min(b,a+std::max(30000.f,l.thick*12));
     if(a>220000)continue;
     b=std::min(b,limit);if(b<=a)continue;
     int n=l.kind==2?1:std::clamp(int((b-a)/(l.thick*.028f)),24,quality);float dt=(b-a)/n;
     V beam[4],amb=ambient;float ph[4];
     V m=o+d*(.5f*(a+b));
     for(size_t s=0;s<src.size()&&s<4;s++){V up=V{float(m.x/R),float(m.y/R),1}.unit();beam[s]=a_beam(m,l,src[s],up);ph[s]=phase(l,d.dot(src[s].dir));}
     // Long strides through clear air, short ones inside a cloud.
     float coarse=l.kind==2?b-a:std::clamp(dt,l.thick*(quality>60?.035f:.09f),l.thick*(quality>60?.12f:.3f)),small=l.kind==2?b-a:std::max(l.thick*(quality>60?.016f:.03f),a*.0015f),t=a+jitter*(l.kind==2?.5f:1.f)*coarse;
     int idle=9;
     for(int i=0;i<(l.kind==2?1:quality*14)&&t<b&&T>.004f;i++){
       bool in=idle<6;float dt=l.kind==2?b-a:in?small:coarse;V p=o+d*t;float h=(heightOf(p)-l.base)/l.thick,s=l.kind==2?0:density(l,p,h);
       if(l.kind!=2&&!in&&s>0){
         float lo=std::max(a,t-coarse),hi=t; // Find the edge itself, so that it is sharp.
         for(int k=0;k<5;k++){float c=.5f*(lo+hi);V q=o+d*c;if(density(l,q,(heightOf(q)-l.base)/l.thick)>0)hi=c;else lo=c;}
         t=lo+small*.5f*jitter;idle=0;continue;
       }
       idle=s>0?0:idle+1;float now=t;t+=dt;
       float tau=l.kind==2?density2(l,p)/std::max(.08f,std::abs(d.z)+.0002f*std::sqrt(now)):s*dt;
       if(tau<=1e-5f)continue;
       V J=amb*(l.kind==2?.5f:mix(.30f,.72f,h))+floor*(l.kind==2?.3f:.40f*(1-h));
       for(size_t q=0;q<src.size()&&q<4;q++){
         if(beam[q].top()<=0)continue;
         float up=l.kind==2?.2f:shade(p,src[q].dir,&l);
         // Light scattered once keeps its direction. The rest behaves like light in a thick slab.
         float powder=1-.55f*std::exp(-2.2f*(up+tau));
         float many=diffuse(up)*(.18f+.50f*std::max(.12f,src[q].dir.z));
         J+=beam[q]*(PI*ph[q]*(std::exp(-up)+.25f*std::exp(-.25f*up))+many*powder*(l.kind==2?.35f:1.f));
       }
       float e=std::exp(-tau);sum+=J*(T*(1-e));far+=now*T*(1-e);weight+=T*(1-e);T*=e;
     }
   }
   out.light=sum;out.through=T<.006f?0:T;out.far=weight>0?far/weight:1e6f;return out;
 }
 V a_beam(V m,const Layer &l,const air::Source &s,V up)const{(void)up;return a->beam(l.base+.6*l.thick,s.dir,s.power,m.x,m.y);}
};
}
