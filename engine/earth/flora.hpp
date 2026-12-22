// Plants of other worlds. Leaves are curved surfaces with smooth normals and a waxy skin, black or any other color.
// Forms follow plants that evolved more than once on Earth: umbrella trees, tree ferns, rosettes, cushions, turf.
// Sizes of the finished meshes are in meters. Colors multiply the tint of each copy, dead parts (kind 6) and wood carry their own.
#pragma once
#include "plants.hpp"
namespace flora{
using bvh::Mesh;using bvh::Tri;using plants::ball;
constexpr int DEAD=6,BULB=7; // BULB: thin colored skin that light shines through.
struct Skin{V color;int kind=1;float gloss=1,ao0=.35f,ao1=1;};
inline V turn(V v,V k,float a){float c=std::cos(a),s=std::sin(a);return v*c+k.cross(v)*s+k*(k.dot(v)*(1-c));}
// A curved leaf. up is the side that sees the sky, curl bends it down along its length in radians, fold lifts its edges.
// thick > 0 closes it to a fleshy body. Returns the tip.
inline V leaf(Mesh &m,V p,V along,V up,float len,float wide,float curl,float fold,int n,int across,const Skin &skin,float thick=0,float taper=1.6f,float broad=.38f){
 along=along.unit();V side=along.cross(up).unit();up=side.cross(along);const int w=2*across+1;
 vector<V> at((n+1)*w),low(thick>0?at.size():0);V q=p,dir=along;
 for(int i=0;i<=n;i++){
   float t=float(i)/n,half=.5f*wide*std::pow(std::sin(PI*std::pow(std::min(1.f,.06f+.94f*t),std::log(.5f)/std::log(broad))),1/taper);if(i==n)half=0;
   V u=side.cross(dir);
   for(int k=-across;k<=across;k++){float s=float(k)/across;V v=q+side*(half*s*std::cos(fold*std::abs(s)))+u*(half*std::abs(s)*std::sin(fold));at[i*w+k+across]=v;if(thick>0)low[i*w+k+across]=v-u*(thick*(1-s*s)*(1-.85f*t)*(half>0?1:0));}
   if(i<n){q=q+dir*(len/n);dir=turn(dir,side,-curl/n).unit();}
 }
 auto sheet=[&](const vector<V> &a,float sign){
   auto normal=[&](int i,int k){V x=a[std::min(n,i+1)*w+k]-a[std::max(0,i-1)*w+k],y=a[i*w+std::min(w-1,k+1)]-a[i*w+std::max(0,k-1)];if(i==n)y=a[(n-1)*w+std::min(w-1,k+1)]-a[(n-1)*w+std::max(0,k-1)];V c=y.cross(x);return c.dot(c)>1e-20f?c.unit()*sign:up*sign;};
   for(int i=0;i<n;i++)for(int k=0;k+1<w;k++){
     float t=(i+.5f)/n,ao=mix(skin.ao0,skin.ao1,t);auto one=[&](int i0,int k0,int i1,int k1,int i2,int k2){
       V x=a[i0*w+k0],y=a[i1*w+k1],z=a[i2*w+k2];V c=(y-x).cross(z-x);if(c.dot(c)<1e-22f)return;
       std::array<V,3> nn{normal(i0,k0),normal(i1,k1),normal(i2,k2)};m.normals.push_back(nn);
       m.tri.push_back({x,y-x,z-x,skin.color,(nn[0]+nn[1]+nn[2]).unit(),ao,skin.kind,skin.gloss,int(m.normals.size())-1});};
     one(i,k,i+1,k,i+1,k+1);one(i,k,i+1,k+1,i,k+1);}
 };
 sheet(at,1);if(thick>0)sheet(low,-1);return q;
}
// Round stem along points with radii. Bark is kind 2.
inline void stem(Mesh &m,const vector<V> &at,const vector<float> &r,int sides,V color,float ao=.8f,int kind=2,float rough=0,uint32_t seed=1){
 int n=at.size();V x{1,0,0};vector<V> ring(n*sides),out(n*sides);
 for(int i=0;i<n;i++){V d=(at[std::min(n-1,i+1)]-at[std::max(0,i-1)]).unit();x=(x-d*x.dot(d)).unit();V y=d.cross(x);Rng z{scramble(seed,i)};
   for(int k=0;k<sides;k++){float a=2*PI*k/sides;V u=x*std::cos(a)+y*std::sin(a);out[i*sides+k]=u;ring[i*sides+k]=at[i]+u*(r[i]*(1+rough*(2*z()-1)));}}
 for(int i=0;i+1<n;i++)for(int k=0;k<sides;k++){int a=i*sides+k,b=i*sides+(k+1)%sides,c=a+sides,d=b+sides;
   auto one=[&](int p,int q,int s){m.normals.push_back({out[p],out[q],out[s]});m.tri.push_back({ring[p],ring[q]-ring[p],ring[s]-ring[p],color,out[p],ao,kind,0,int(m.normals.size())-1});};
   one(a,b,d);one(a,d,c);}
}
const V BARK{.060f,.050f,.045f},STRAW{.21f,.155f,.095f},DRY{.115f,.080f,.052f};
inline V dry(Rng &r){return mix(DRY,STRAW,sq(r()))*(.7f+.6f*r());}
// Feathered frond: a stalk that arches, with narrow leaflets on both sides.
inline void frond(Mesh &m,Rng &r,V p,V along,float len,float droop,float wide,int pairs,int cut,bool dead,float tone){
 V up=V{0,0,1};V side=along.cross(up).unit();vector<V> at,dir;V q=p,d=along.unit();const int n=18;float sway=.35f*(r()-.5f);
 for(int i=0;i<=n;i++){at.push_back(q);dir.push_back(d);q=q+d*(len/n);d=turn(turn(d,side,-droop/n*(.4f+1.2f*i/n)),{0,0,1},sway/n).unit();}
 vector<float> rad;for(int i=0;i<=n;i++)rad.push_back(len*.0055f*(1-.85f*i/n));
 stem(m,at,rad,5,dead?DRY*.9f:V{.035f,.022f,.018f},.7f);
 for(int j=0;j<pairs;j++)for(int s=-1;s<=1;s+=2){
   float t=.13f+.865f*(j+.35f*r()+(s>0?.3f:0))/pairs,f=t*n;int i=std::min(n-1,int(f));V o=mix(at[i],at[i+1],f-i),a=dir[i],b=a.cross(up).unit(),u=b.cross(a);
   if(dead&&r()<.25f)continue;if(r()<.015f)continue; // Lost leaflets.
   float shape=std::pow(std::sin(PI*std::pow(t,.72f)),.7f)*.92f+.08f,L=wide*shape*(.88f+.24f*r());
   V go=(b*float(s)+a*(.35f+.65f*t)+u*(.22f-(dead?.7f:0.f)+.16f*(r()-.5f))).unit();
   float dull=dead?0:r();V c=dead?dry(r):V{1,1,1}*(tone*(.72f+.5f*r()));int kind=dead?DEAD:1;if(!dead&&dull<.012f){c=dry(r);kind=DEAD;}
   leaf(m,o,go,u+ball(r)*.12f,L,L*.17f+len*.0035f,(dead?1.5f:.55f)+.5f*r(),.25f+.3f*r(),cut,1,{c,kind,kind==1?1.f:.15f,.45f,1},0,1.5f,.30f);
 }
}
// Rosette on the ground, fronds about 1 m long.
inline Mesh fern(uint32_t seed){
 Rng r{seed};Mesh m;int n=11+int(6*r());float a=6.283f*r();
 for(int i=0;i<n;i++){a+=2.39996f+.25f*(r()-.5f);float u=(i+.5f)/n,rise=mix(1.25f,.35f,u)+.2f*(r()-.5f);bool dead=u>.86f&&r()<.75f;if(dead)rise=.12f;
   V out{std::cos(a),std::sin(a),0};frond(m,r,out*.03f,(out*std::cos(rise)+V{0,0,std::sin(rise)}).unit(),(.75f+.4f*r())*(.75f+.35f*u),.9f+.6f*u+.4f*r(),.17f,34,3,dead,.8f+.4f*r());}
 for(int i=0;i<3;i++){float b=6.283f*r();vector<V> at;vector<float> w;V p{.02f*std::cos(b),.02f*std::sin(b),0};float turnAt=.16f+.18f*r(); // Young fronds, still rolled up.
   for(int k=0;k<=26;k++){float t=k/26.f,s=t<.62f?0:(t-.62f)/.38f;V e{std::cos(b),std::sin(b),0};float R=.032f*(1-.75f*s),g=s*9.f;
     at.push_back(t<.62f?p+V{0,0,turnAt*t/.62f}+e*(.03f*t):p+V{0,0,turnAt}+e*(.0186f+R*(1-std::cos(g))*.9f)+V{0,0,R*std::sin(g)});w.push_back(.0065f*(1-.5f*t));}
   stem(m,at,w,6,{.075f,.022f,.018f},.8f,DEAD);}
 m.finish();return m;
}
// Fleshy rosette, 0.5 m in radius.
inline Mesh rosette(uint32_t seed){
 Rng r{seed};Mesh m;int n=30+int(12*r());float a=6.283f*r();
 for(int i=0;i<n;i++){a+=2.39996f+.12f*(r()-.5f);float u=(i+.5f)/n,rise=mix(1.45f,.16f,std::pow(u,.8f)),L=mix(.16f,.52f,std::pow(u,.55f))*(.9f+.2f*r());V out{std::cos(a),std::sin(a),0},go=(out*std::cos(rise)+V{0,0,std::sin(rise)}).unit();
   bool dead=u>.9f&&r()<.6f;V c=dead?dry(r)*.5f:V{1,1,1}*(.75f+.45f*r())*(u<.25f?1.5f:1.f);
   leaf(m,out*(.02f+.03f*u)+V{0,0,.05f*(1-u)},go,V{0,0,1}+go*-.2f,L,L*.23f,(dead?1.4f:-.25f)+.35f*r(),.55f,14,3,{c,dead?DEAD:1,dead?.2f:1.f,mix(.75f,.25f,u*.5f),1},L*(dead?.01f:.05f),2.1f,.42f);}
 m.finish();return m;
}
// Turf: 0.3 m high blades with a few seed heads.
inline Mesh turf(uint32_t seed,int blades){
 Rng r{seed};Mesh m;
 for(int i=0;i<blades;i++){
   float a=6.283f*r(),q=.17f*std::sqrt(r()),b=a+2.4f*(r()-.5f),h=.3f*(.35f+.75f*r()),up=1.45f-.55f*r();V p{q*std::cos(a),q*std::sin(a),-.015f},go{std::cos(b)*std::cos(up),std::sin(b)*std::cos(up),std::sin(up)};
   bool dead=r()<.13f;V c=dead?dry(r):V{1,1,1}*(.6f+.8f*r());leaf(m,p,go,V{0,0,1}-go*go.z+ball(r)*.3f,h,.0042f+.004f*r(),.5f+1.3f*r(),.5f,5,1,{c,dead?DEAD:1,dead?.1f:.7f,.25f,1},0,2.6f,.25f);}
 m.finish();return m;
}
// Cushion of tiny leaves, 0.3 m in radius and a hand high.
inline Mesh cushion(uint32_t seed){
 Rng r{seed};Mesh m;V lump[4];for(auto &l:lump)l={.22f*(2*r()-1),.22f*(2*r()-1),.10f+.10f*r()};
 auto high=[&](float x,float y){float h=0;for(auto &l:lump)h+=.055f*std::exp(-(sq(x-l.x)+sq(y-l.y))/sq(l.z));return h*step(.33f,.16f,std::hypot(x,y));};
 for(int i=0;i<2600;i++){float a=6.283f*r(),q=.31f*std::sqrt(r()),x=q*std::cos(a),y=q*std::sin(a),e=.01f,h=high(x,y);if(h<.004f&&r()<.6f)continue;
   V n=V{high(x-e,y)-high(x+e,y),high(x,y-e)-high(x,y+e),2*e}.unit(),go=(n+ball(r)*.9f).unit();float L=.010f+.012f*r();bool dead=r()<.05f;
   leaf(m,V{x,y,h-.006f},go,n+ball(r)*.4f,L,L*.42f,.5f,.4f,2,1,{dead?dry(r):V{1,1,1}*(.7f+.6f*r()),dead?DEAD:1,dead?.1f:.6f,.3f,1},0,1.6f,.4f);}
 m.finish();return m;
}
// What lies under plants: shed leaflets and bits of twig in a patch 0.35 m in radius.
inline Mesh litter(uint32_t seed){
 Rng r{seed};Mesh m;
 for(int i=0;i<34;i++){float a=6.283f*r(),q=.35f*std::sqrt(r()),b=6.283f*r();V p{q*std::cos(a),q*std::sin(a),.002f+.006f*r()},go=V{std::cos(b),std::sin(b),.22f*(r()-.35f)}.unit();
   if(i%6==0){V e=p+go*(.04f+.13f*r());vector<V> at{p,mix(p,e,.5f)+ball(r)*.006f,e};stem(m,at,{.0028f,.0024f,.0015f},5,BARK*(1+1.2f*r()),.8f);}
   else{float L=.03f+.075f*r();leaf(m,p,go,V{0,0,1}+ball(r)*.5f,L,L*.16f+.003f,1.4f*(r()-.4f),.3f+.4f*r(),4,1,{dry(r)*(r()<.35f?.4f:1.f),DEAD,.2f,.6f,.8f},0,1.5f,.35f);}}
 m.finish();return m;
}
// Clump of wiry stalks up to 0.75 m high, each with a few hanging spore cases as thin as paper.
inline Mesh lantern(uint32_t seed){
 Rng r{seed};Mesh m;int n=7+int(7*r());
 auto pod=[&](V at,float R,V c){ // Rounded, longer than wide, narrow at the stalk.
   constexpr int A=12,B=9;vector<V> p,q;for(int j=0;j<=B;j++)for(int i=0;i<=A;i++){float b=PI*j/B,a=2*PI*i/A,rib=1+.07f*std::cos(6*a);float w=std::sin(b)*rib*(1-.28f*std::cos(b));V v{w*std::cos(a),w*std::sin(a),1.25f*std::cos(b)-1.25f};p.push_back(at+v*R);q.push_back(V{v.x,v.y,.8f*std::cos(b)}.unit());}
   for(int j=0;j<B;j++)for(int i=0;i<A;i++){int a=j*(A+1)+i,b=a+1,e=a+A+1,f=e+1;auto one=[&](int x,int y,int z){if((p[y]-p[x]).cross(p[z]-p[x]).len()<1e-12f)return;m.normals.push_back({q[x],q[y],q[z]});float dark=(i%2?1.f:.62f)*(1-.45f*float(j)/B);m.tri.push_back({p[x],p[y]-p[x],p[z]-p[x],c*dark,q[x],.8f,BULB,.8f,int(m.normals.size())-1});};one(a,e,f);one(a,f,b);}
 };
 for(int i=0;i<n;i++){float a=6.283f*r(),h=.35f+.40f*r(),lean=.10f+.22f*r();V e{std::cos(a),std::sin(a),0};vector<V> at;vector<float> w;V foot=e*(.05f*r());
   for(int k=0;k<=16;k++){float t=k/16.f;at.push_back(foot+e*(lean*h*2*t*t)+V{0,0,h*(1.28f*t-.36f*t*t*t)-.01f});w.push_back(.0024f*(1-.55f*t));}
   stem(m,at,w,5,{.030f,.020f,.018f},.8f);int pods=1+int(3*r());
   for(int k=0;k<pods;k++){float R=(.009f+.007f*r())*(k?.75f:1.f);V p=at[16-3*k],d=p+ball(r)*.006f+V{0,0,-.014f};stem(m,{p,d},{.0009f,.0008f},4,{.04f,.02f,.018f});V c=r()<.2f?V{.30f,.16f,.07f}:V{.34f,.075f,.030f};pod(d,R,c*(.7f+.6f*r()));}
   for(int k=0;k<4;k++){float b=6.283f*r();leaf(m,at[2+2*k],V{std::cos(b),std::sin(b),.9f}.unit(),{0,0,1},.07f+.06f*r(),.006f,.9f,.4f,4,1,{V{1,1,1}*(.7f+.5f*r()),1,.8f,.4f,1});}}
 m.finish();return m;
}
// Umbrella tree, 9 m high with a crown 4.5 m in radius. Every fork splits in two, leaves sit only at the tips.
inline Mesh parasol(uint32_t seed){
 Rng r{seed};Mesh m;const int levels=8;vector<std::pair<V,V>> tips;
 std::function<void(V,V,float,float,int)> fork=[&](V p,V d,float len,float rad,int k){
   vector<V> at{p};vector<float> w{rad*1.06f};V q=p,e=d;int n=k?3:7;
   for(int i=0;i<n;i++){q=q+e*(len/n);at.push_back(q);w.push_back(rad*(1-.16f*(i+1)/n)*(k?1:1+.35f*std::exp(-3.f*(i+1)/n)));e=(e+ball(r)*(k?.10f:.05f)+V{0,0,k>4?.05f:.02f}).unit();}
   stem(m,at,w,k?6:12,BARK*(.85f+.4f*r()),.75f,2,.05f,scramble(seed,k*97+int(p.x*100)));
   if(k==levels){tips.push_back({q,e});return;}
   int kids=k==0?4:r()<.10f?1:2;V x,y;basis(e,x,y);float a=6.283f*r();
   for(int i=0;i<kids;i++){float b=a+6.283f*(i+.25f*(r()-.5f))/kids,t=(k==0?.62f:.36f)*(.75f+.5f*r());V go=(e*std::cos(t)+(x*std::cos(b)+y*std::sin(b))*std::sin(t)).unit();
     if(go.z<.10f)go=V{go.x,go.y,.10f}.unit();fork(q,go,len*(k==0?.27f:.80f)*(.85f+.3f*r()),rad*(k==0?.50f:.74f),k+1);}
 };
 fork({0,0,-.3f},V{.12f*(r()-.5f),.12f*(r()-.5f),1}.unit(),4.3f,.27f,0);
 for(auto &[p,d]:tips){int n=24+int(10*r());float a=6.283f*r();V x,y;basis(d,x,y);float tone=.75f+.5f*r();
   for(int i=0;i<n;i++){a+=2.39996f;float u=(i+.5f)/n,t=mix(.15f,1.75f,u)+.25f*(r()-.5f);V out=x*std::cos(a)+y*std::sin(a),go=(d*std::cos(t)+out*std::sin(t)).unit();bool dead=u>.9f&&r()<.5f;
     leaf(m,p,go,d-go*go.dot(d)+V{0,0,.2f},.34f+.16f*r(),.034f,(dead?1.2f:.45f)+.5f*r(),.3f,3,1,{dead?dry(r):V{1,1,1}*(tone*(.75f+.5f*r())),dead?DEAD:1,dead?.1f:1.f,.3f,1},0,3.f,.22f);}}
 plants::fit(m,9,4.5f);
 for(auto &n:m.normals)for(auto &v:n)v=v.unit();m.finish();return m;
}
// Tree fern: scarred trunk, a crown of arching fronds and a skirt of dead ones. 7 m high, 3 m in radius.
inline Mesh plume(uint32_t seed){
 Rng r{seed};Mesh m;const float H=5.3f;V top{};vector<V> at;vector<float> w;float lean=.5f*r(),b=6.283f*r();
 for(int i=0;i<=60;i++){float t=i/60.f;at.push_back({lean*t*t*std::cos(b)+.05f*std::sin(5*t+b),lean*t*t*std::sin(b)+.05f*std::sin(4*t),H*t-.2f});w.push_back((.105f+.10f*std::exp(-7*t)+.03f*sq(t))*(i&1?1.f:.90f));}
 stem(m,at,w,12,BARK,.7f,2,.07f,seed);top=at.back();
 int n=24+int(6*r());float a=6.283f*r();
 for(int i=0;i<n;i++){a+=2.39996f+.2f*(r()-.5f);float u=(i+.5f)/n,rise=mix(1.35f,.15f,u);V out{std::cos(a),std::sin(a),0};bool dead=u>.80f;
   frond(m,r,top+V{0,0,.05f*(1-u)}+out*.07f,(out*std::cos(rise)+V{0,0,std::sin(dead?-.35f:rise)}).unit(),(2.5f+.9f*r())*(dead?.8f:.8f+.25f*u),dead?1.25f:1.15f+.5f*r(),.42f,46,3,dead,.8f+.4f*r());}
 m.finish();return m;
}
}
