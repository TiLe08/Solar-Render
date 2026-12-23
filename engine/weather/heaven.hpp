// The whole sky of a world with air: clear air, clouds, fog and rain together, as light from every
// direction, as light on a surface, and as the haze in front of things in a picture.
#pragma once
#include "low.hpp"
#include "bolt.hpp"
namespace weather{
// Light from the whole sky, clouds included, by direction. Rows follow the square root of the sine.
struct Dome{
 static constexpr int w=180,h=56;vector<V> a=vector<V>(w*h);vector<V> irr=vector<V>(48*24);V under{};
 static V dir(int i,int j){float z=sq((j+.5f)/h),p=2*PI*(i+.5f)/w,r=std::sqrt(1-z*z);return {r*std::sin(p),r*std::cos(p),z};}
 V at(V d)const{
   if(d.z<0)return mix(at({d.x,d.y,0}),under,smooth(-d.z*6));
   float u=(std::atan2(d.x,d.y)/(2*PI)+1)*w-.5f,v=std::clamp(std::sqrt(d.z)*h-.5f,0.f,h-1.001f);int i=u,j=v;u-=i;v-=j;
   return mix(mix(a[j*w+i%w],a[j*w+(i+1)%w],u),mix(a[(j+1)*w+i%w],a[(j+1)*w+(i+1)%w],u),v);
 }
 void gather(){
   for(int q=0;q<24;q++)for(int p=0;p<48;p++){
     float z=-1+2*(q+.5f)/24,r=std::sqrt(1-z*z),b=2*PI*(p+.5f)/48;V n{r*std::sin(b),r*std::cos(b),z},s{};
     for(int j=0;j<h;j++){float dz=(2.f*j+1)/(h*h);for(int i=0;i<w;i++)s+=a[j*w+i]*(std::max(0.f,n.dot(dir(i,j)))*dz*2/w);}
     irr[q*48+p]=s+under*(.5f*(1-z));
   }
 }
 // Mean radiance weighted by the cosine: what a white card with this normal reflects.
 V on(V n)const{
   float u=(std::atan2(n.x,n.y)/(2*PI)+1)*48-.5f,v=std::clamp((n.z+1)*12-.5f,0.f,22.999f);int i=u,j=v;u-=i;v-=j;
   return mix(mix(irr[j*48+i%48],irr[j*48+(i+1)%48],u),mix(irr[(j+1)*48+i%48],irr[(j+1)*48+(i+1)%48],u),v);
 }
};
// Air light in front of everything, on a coarse grid of the frame and at fixed distances.
struct Veil{
 int gw,gh,n;float cell=8;std::vector<double> stops;vector<V> light,pass;
 vector<float> rise; // Per node: how far its direction lies over the horizon.
 void find(float x,float y,float t,V &L,V &T)const{
   float u=std::clamp(x/cell,0.f,gw-1.001f),v=std::clamp(y/cell,0.f,gh-1.001f);int i=u,j=v;u-=i;v-=j;
   // Rays that end on the ground know nothing of the sky just over them, so no mixing across the horizon.
   float w[4]={(1-u)*(1-v),u*(1-v),(1-u)*v,u*v},level=0,left=0;for(int q=0;q<4;q++)level+=w[q]*rise[size_t(j+q/2)*gw+i+q%2];
   for(int q=0;q<4;q++){if((rise[size_t(j+q/2)*gw+i+q%2]>=0)!=(level>=0))w[q]=0;left+=w[q];}
   int k=std::lower_bound(stops.begin(),stops.end(),double(t))-stops.begin();k=std::min(k,n-1);
   float lo=k?stops[k-1]:0,f=sat((t-lo)/(stops[k]-lo));
   auto get=[&](const vector<V> &a,int k){auto g=[&](int p,int q){return a[(size_t(q)*gw+p)*n+k];};
     return (g(i,j)*w[0]+g(i+1,j)*w[1]+g(i,j+1)*w[2]+g(i+1,j+1)*w[3])*(1/left);};
   L=mix(k?get(light,k-1):V{},get(light,k),f);T=mix(k?get(pass,k-1):V{1,1,1},get(pass,k),f);
 }
};
struct Heaven{
 bolt::Storm storm;std::function<void()> strike; // Called once the clouds stand.
 Dome dome;Veil veil;float gloom=1;bool weather=false,falling=false,far=false;
 // beyond: light from outside the air by direction. scattered: its mean, sent down again by the air.
 template<class F> void make(const air::Air &a,clouds::Sky &deck,low::Air &damp,const Noise &noise,uint32_t seed,V eye,const vector<air::Source> &src,V soil,F beyond,V scattered){
   weather=!deck.layers.empty()||damp.fog.ext>0;constexpr int w=Dome::w,h=Dome::h;
   if(weather){deck.init(noise,seed);if(strike)strike();if(storm.any())deck.flash=[this](V p){return storm.tint*storm.around(p);};}
   // Twice: first clear, to light the clouds, then with them.
   std::vector<double> end{1e7};vector<V> clear(w*h);
   #pragma omp parallel for schedule(dynamic)
   for(int k=0;k<w*h;k++)a.march(eye.z,Dome::dir(k%w,k/w),src,end,[&](int,V l,V t){clear[k]=l+beyond(Dome::dir(k%w,k/w))*t+scattered*(V{1,1,1}-t);});
   dome.a=clear;
   auto below=[&](float dim){V l=dome.on({0,0,1});for(auto &s:src)l+=a.beam(eye.z,s.dir,s.power)*(std::max(0.f,s.dir.z)*dim);return l*soil;};
   dome.gather();dome.under=below(1);dome.gather();
   if(!weather)return;
   falling=damp.any();deck.ambient=dome.on({0,0,1});deck.floor=dome.under;
   #pragma omp parallel for schedule(dynamic)
   for(int k=0;k<w*h;k++){
     V d=Dome::dir(k%w,k/w);auto c=deck.march(eye,d,1e9,.5f,0);
     if(falling){auto f=damp.march(eye,d,1e9,.5f);c.light=f.light+c.light*f.through;c.far=mix(f.far,std::min(c.far,9e5f),f.through);c.through*=f.through;}
     if(c.through>.999f)continue;
     V l,t;std::vector<double> two{std::max(1.f,std::min(c.far,9e5f)),1e7};a.march(eye.z,d,src,two,[&](int i,V x,V y){if(!i){l=x;t=y;}});
     dome.a[k]=l*(1-.7f*(1-c.through))+t*c.light+(clear[k]-l)*c.through;
   }
   float open=0;if(!src.empty())open=std::exp(-.5f*deck.shade(eye,0)-(falling?.5f*damp.toward(eye,src[0].dir):0));
   dome.gather();dome.under=below(open);dome.gather();
   // Air in the shade of clouds scatters less light toward the camera.
   if(!src.empty()){float sum=0;for(int k=0;k<144;k++){V p{(k%12-5.5f)*1500,(k/12-5.5f)*1500,eye.z};float t=deck.shade(p,0)+(falling?damp.toward(p,src[0].dir):0),g=std::exp(-t);sum+=g+(1-g)*.6f/(1+.11f*t);}gloom=sum/144;}
 }
 // Haze in front of everything. aim(x,y) is the direction of a place in the picture.
 template<class F> void frame(const air::Air &a,V eye,const vector<air::Source> &src,int W,int H,F aim){
   veil.gw=W/8+2;veil.gh=H/8+2;for(double t=40;t<(far?5e6:6e5);t*=1.30)veil.stops.push_back(t);veil.stops.push_back(1e7);veil.n=veil.stops.size();
   veil.light.resize(size_t(veil.gw)*veil.gh*veil.n);veil.pass.resize(veil.light.size());veil.rise.resize(size_t(veil.gw)*veil.gh);float dip=std::sqrt(2*std::max(0.f,eye.z)/float(a.s.radius));
   #pragma omp parallel for schedule(dynamic,2)
   for(int j=0;j<veil.gh;j++)for(int i=0;i<veil.gw;i++){
     V d=aim(i*8,j*8);veil.rise[size_t(j)*veil.gw+i]=d.z+dip;a.march(eye.z,d,src,veil.stops,[&](int k,V l,V t){size_t q=(size_t(j)*veil.gw+i)*veil.n+k;veil.light[q]=l;veil.pass[q]=t;});}
 }
};
}
