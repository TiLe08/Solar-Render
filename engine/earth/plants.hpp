// Modeled trees, shrubs, grass and rocks. Shapes are generic. Position, height, crown width and
// color of each copy come from the data where the data can show them.
#pragma once
#include "bvh.hpp"
namespace plants{
using bvh::Mesh;using bvh::Tri;
inline void triangle(Mesh &m,V a,V b,V c,V color,int kind,V soft={},float ao=1){m.tri.push_back({a,b-a,c-a,color,soft,ao,kind,0});}
// Tapered branch with a few sides.
inline void limb(Mesh &m,V a,V b,float ra,float rb,int sides,V color){
 V d=(b-a).unit(),x,y;basis(d,x,y);
 for(int i=0;i<sides;i++){
   float p=2*PI*i/sides,q=2*PI*(i+1)/sides;V u=x*std::cos(p)+y*std::sin(p),w=x*std::cos(q)+y*std::sin(q),n=(u+w).unit();
   triangle(m,a+u*ra,a+w*ra,b+u*rb,color,2,n,.7f);triangle(m,a+w*ra,b+w*rb,b+u*rb,color,2,n,.7f);
 }
}
inline void leaf(Mesh &m,V p,V along,V side,float len,float wide,V color,V soft,float ao){
 V tip=p+along*len,mid=p+along*(len*.45f);
 triangle(m,p,mid+side*(wide*.5f),tip,color,1,soft,ao);triangle(m,p,tip,mid-side*(wide*.5f),color,1,soft,ao);
}
inline V ball(Rng &r){V v;do v={2*r()-1,2*r()-1,2*r()-1};while(v.dot(v)>1);return v;}
constexpr int PAD=8; // Snow that lies on a plant.
// A cushion of snow along a branch: domed on top, flat below, uneven as it slid and settled.
inline void pad(Mesh &m,Rng &r,const vector<V> &at,const vector<float> &half,const vector<float> &thick,int across=5){
 int n=at.size(),w=across+1;if(n<2)return;vector<V> top(size_t(n)*w),low(size_t(n)*w);vector<float> lump(n);for(float &l:lump)l=.72f+.56f*r();
 for(int i=0;i<n;i++){
   V d=(at[std::min(n-1,i+1)]-at[std::max(0,i-1)]).unit(),side=d.cross({0,0,1});if(side.dot(side)<1e-6f)side={1,0,0};side=side.unit();V up=side.cross(d);float l=lump[i],lean=.35f*(r()-.5f);
   for(int k=0;k<w;k++){float a=PI*k/across,c=std::cos(a),e=std::sin(a);top[i*w+k]=at[i]+side*(half[i]*l*(c+lean*e))+up*(thick[i]*l*std::pow(e,.75f)*(.9f+.2f*r()));low[i*w+k]=at[i]+side*(half[i]*l*c)-up*(.12f*thick[i]*e);}
 }
 auto sheet=[&](const vector<V> &a,float sign){
   auto normal=[&](int i,int k){V x=a[std::min(n-1,i+1)*w+k]-a[std::max(0,i-1)*w+k],y=a[i*w+std::min(w-1,k+1)]-a[i*w+std::max(0,k-1)],c=y.cross(x);return c.dot(c)>1e-18f?c.unit()*sign:V{0,0,sign};};
   for(int i=0;i+1<n;i++)for(int k=0;k+1<w;k++){
     auto one=[&](int p,int q,int s,int t,int u,int v){V x=a[p*w+q],y=a[s*w+t],z=a[u*w+v];if((y-x).cross(z-x).len()<1e-10f)return;std::array<V,3> nn{normal(p,q),normal(s,t),normal(u,v)};m.normals.push_back(nn);m.tri.push_back({x,y-x,z-x,{1,1,1},(nn[0]+nn[1]+nn[2]).unit(),1,PAD,0,int(m.normals.size())-1});};
     one(i,k,i+1,k,i+1,k+1);one(i,k,i+1,k+1,i,k+1);}
 };
 // Turn both sheets so that the dome looks up.
 V x=top[w+w/2]-top[w/2],y=top[w/2+1]-top[w/2-1];float s=y.cross(x).z>0?1.f:-1.f;sheet(top,s);sheet(low,-s);
}
// Stretch a finished mesh to a given height and crown radius, standing on the ground.
inline void fit(Mesh &m,float height,float radius){
 bvh::Box b;for(auto &t:m.tri){b.add(t.a);b.add(t.a+t.u);b.add(t.a+t.v);}
 float k=height/std::max(.01f,b.hi.z),w=radius/std::max({.01f,(b.hi.x-b.lo.x)/2,(b.hi.y-b.lo.y)/2});
 V s{w,w,k};for(auto &t:m.tri){t.a=t.a*s;t.u=t.u*s;t.v=t.v*s;}
}
// load is the snow on the branches, 0 to 1. Branches sink under it.
// Spruce-like: whorls of drooping branches with sprays of needles. 18 m high, crown radius 2.6 m.
inline Mesh conifer(uint32_t seed,float load=0){
 Rng r{seed};Mesh m;const float H=18,R=2.6f;V bark{.10f,.075f,.055f};
 limb(m,{0,0,-.5f},{0,0,H*.55f},.21f,.11f,8,bark);limb(m,{0,0,H*.55f},{0,0,H*.99f},.11f,.012f,6,bark);
 float slim=.85f+.3f*r();
 for(float z=load>0?.5f+.8f*r():1.2f+1.4f*r();z<H-.15f;z+=load>0?.24f+.10f*r():.27f+.13f*r()){
   float u=z/H,L=R*slim*std::pow(1-u,.78f)*(u<.12f?.65f+3*u:1.f)+.12f;int n=5+int(3*r());float a0=6.283f*r();if(load>0){L*=.72f+.50f*r();n++;}
   for(int i=0;i<n;i++){
     float a=a0+6.283f*(i+.6f*r())/n,len=L*(.62f+.5f*r()),fall=mix(.42f,-.35f,u)+.12f*(r()-.5f)+(load>0?load*(.30f+.25f*r()):0);
     V out{std::cos(a),std::sin(a),0},side{-out.y,out.x,0},from{0,0,z};
     auto curve=[&](float t){return from+out*(len*t)+V{0,0,-len*(fall*t-.28f*t*t)};};
     limb(m,from,curve(.55f),.022f*len/2+.006f,.008f,3,bark);
     int k=std::max(5,int(len*(load>0?44:26)));
     for(int j=0;j<k;j++){
       float t=.10f+.9f*std::sqrt((j+r())/k);V p=curve(t),dir=(curve(std::min(1.f,t+.05f))-curve(t-.05f)).unit();
       float s=(j&1?1.f:-1.f)*(.5f+.6f*r()),reach=(.16f+.30f*(1-t)*len/2)*(.7f+.6f*r());
       V go=(dir*(.75f+.3f*r())+side*s+V{0,0,-.16f-.35f*r()}).unit(),flat=go.cross(V{0,0,1}+ball(r)*.7f).unit();
       V rad=(V{p.x,p.y,.45f*len}).unit();
       float ao=.22f+.78f*sq(t)*(.75f+.25f*u);float tone=.75f+.5f*r();
       leaf(m,p,go,flat,reach+.10f,.075f+.03f*r(),V{tone,tone,tone*.95f},rad,ao);
       if(load>0)leaf(m,p+go*(reach*.3f),(go*.5f+V{0,0,-.9f}+ball(r)*.3f).unit(),flat,.10f+.16f*r(),.045f,V{tone,tone,tone*.95f}*.8f,rad,ao*.7f); // Hanging twigs close the gaps.
       leaf(m,p+go*(reach*.4f),(go+side*(-s*.9f)+V{0,0,-.2f}).unit(),flat,reach*.6f+.06f,.06f,V{tone,tone,tone*.95f}*1.08f,rad,ao);
     }
     if(load>0&&r()<.35f+.75f*load){
       vector<V> at;vector<float> half,thick;float from=.12f+.35f*r()*(1-load),till=.80f+.24f*r();int parts=std::max(4,int(len*4)+2);
       for(int j=0;j<=parts;j++){float e=float(j)/parts,t=mix(from,till,e),round=std::sqrt(std::max(0.f,1-sq(sq(2*e-1))))+.02f;at.push_back(curve(t)+V{0,0,.015f});half.push_back((.07f+.16f*load+.14f*(1-t)*len/2)*round);thick.push_back((.045f+.15f*load)*(.7f+.6f*r())*round);}
       pad(m,r,at,half,thick);
     }
   }
 }
 for(int i=0;i<14;i++){V g=(V{0,0,1.2f}+ball(r)).unit();leaf(m,{0,0,H-.35f*r()},g,g.cross({1,0,.2f}).unit(),.25f,.05f,{1,1,1},{0,0,1},1);}
 fit(m,H,R);m.finish();return m;
}
struct Growth{int levels,leaves;float spread,length,shrink,width,leafSize;bool bare;V bark;float load=0;};
inline void grow(Mesh &m,Rng &r,V p,V d,float len,float rad,int level,const Growth &g,V heart,float size){
 int parts=level<2?3:2;V q=p,dir=d;
 for(int i=0;i<parts;i++){
   V next=q+dir*(len/parts);
   if(level<=g.levels-1||g.bare||i==0)limb(m,q,next,rad*(1-.28f*i/parts),rad*(1-.28f*(i+1)/parts),level<2?7:level<4?4:3,g.bark);
   if(g.load>0&&level>0&&std::abs(dir.z)<.80f&&r()<.45f+.6f*g.load){ // Snow stays on what leans.
     float w=rad*(.9f+.5f*g.load)+.0015f,up=(.012f+1.5f*rad)*g.load*(1.1f-std::abs(dir.z)),lift=rad*.55f;V o{0,0,lift};
     if(level<5)pad(m,r,{q+o,mix(q,next,.33f)+o,mix(q,next,.67f)+o,next+o},{w*.6f,w,w,w*.5f},{up*.6f,up,up,up*.5f},4);
     else{V side=dir.cross({0,0,1}).unit(),top{0,0,lift+up};auto c=V{1,1,1};triangle(m,q-side*w+o,next-side*w+o,mix(q,next,.5f)+top,c,PAD,(V{0,0,1}-side*.7f).unit());triangle(m,q+side*w+o,next+side*w+o,mix(q,next,.5f)+top,c,PAD,(V{0,0,1}+side*.7f).unit());}
   }
   q=next;dir=(dir+ball(r)*.17f+V{0,0,.05f}).unit();
 }
 if(level>=g.levels-2&&!g.bare){
   int n=g.leaves/(level==g.levels?1:3);
   for(int i=0;i<n;i++){
     V at=p+(q-p)*r()+ball(r)*(len*.62f+g.leafSize),out=at-heart;float deep=sat(out.len()/size);
     V along=(ball(r)+V{0,0,-.25f}+out.unit()*.4f).unit(),flat=along.cross(V{0,0,.7f}+ball(r)).unit();
     float tone=.72f+.56f*r(),s=g.leafSize*(.7f+.6f*r());
     leaf(m,at,along,flat,s,s*.62f,V{tone*(1+.10f*(r()-.5f)),tone,tone},(out.unit()+ball(r)*.45f+V{0,0,.25f}).unit(),.12f+.88f*sq(deep)*(.7f+.3f*sat(.5f+out.z/size)));
   }
 }
 if(level>=g.levels)return;
 int kids=2+(r()<(level<3?.75f:.35f));float a=6.283f*r();
 for(int i=0;i<kids;i++){
   V x,y;basis(dir,x,y);float b=a+6.283f*(i+.35f*r())/kids,t=g.spread*(.65f+.7f*r())*(i==0&&level<3?.55f:1.f);
   V go=(dir*std::cos(t)+(x*std::cos(b)+y*std::sin(b))*std::sin(t)+V{0,0,.10f}).unit();
   grow(m,r,q,go,len*g.shrink*(.8f+.4f*r()),rad*(kids==2?.72f:.62f),level+1,g,heart,size);
 }
}
// 14 m high with a crown radius of 4 m, or bare in winter.
inline Mesh broadleaf(uint32_t seed,bool bare,float load=0){
 Rng r{seed};Mesh m;Growth g{8,bare?0:26,.62f,3.1f,.80f,0,.17f,bare,{.13f,.11f,.09f},load};
 grow(m,r,{0,0,-.3f},V{.05f*(r()-.5f),.05f*(r()-.5f),1}.unit(),3.6f,.22f,0,g,{0,0,8.6f},6.2f);
 fit(m,14,4);m.finish();return m;
}
// 1.5 m high, 1 m in radius.
inline Mesh shrub(uint32_t seed,bool bare,float load=0){
 Rng r{seed};Mesh m;Growth g{4,bare?0:16,.55f,.4f,.80f,0,.055f,bare,{.16f,.13f,.10f},load};
 int stems=7;
 for(int i=0;i<stems;i++){
   float a=6.283f*(i+r())/stems,t=.25f+.6f*r();
   grow(m,r,{.08f*std::cos(a),.08f*std::sin(a),-.05f},V{std::cos(a)*std::sin(t),std::sin(a)*std::sin(t),std::cos(t)},.42f,.017f,0,g,{0,0,.55f},1.05f);
 }
 fit(m,1.5f,1);m.finish();return m;
}
// Low desert shrub: a cushion of small leaves on many thin twigs, in lobes. About 1 m wide and 0.6 m high.
inline Mesh sage(uint32_t seed){
 Rng r{seed};Mesh m;V bark{.15f,.12f,.095f};int lobes=9+int(6*r());
 for(int k=0;k<lobes;k++){
   float a=2.4f*k+r(),e=.36f*std::sqrt((k+.3f)/lobes),size=.13f+.09f*r(),up=(.30f+.16f*r())*(1-.9f*sq(e/.5f));V c{e*std::cos(a),e*std::sin(a),up};
   for(int j=0;j<5;j++){V q=c+ball(r)*size*.8f;limb(m,{.05f*std::cos(a+j),.05f*std::sin(a+j),-.03f},q,.007f,.002f,3,bark);}
   for(int i=0;i<420;i++){
     V u=ball(r).unit();if(u.z<-.55f)continue;float deep=std::pow(r(),.45f);V p=c+u*(size*(.35f+.75f*deep))+V{0,0,.03f*r()};if(p.z<.01f)continue;
     V along=(u+ball(r)*.8f+V{0,0,.55f}).unit(),flat=along.cross(ball(r)).unit();float tone=(.62f+.6f*r())*(r()<.05f?1.7f:1.f),low=sat(p.z/.35f);
     leaf(m,p,along,flat,.022f+.022f*r(),.008f+.006f*r(),V{tone,tone,tone},(u*.7f+V{p.x,p.y,.25f}.unit()*.6f+ball(r)*.35f).unit(),(.18f+.82f*sq(deep))*(.35f+.65f*low));
   }
 }
 m.finish();return m;
}
// A tuft of blades, 0.3 m high, 0.16 m in radius at the ground.
inline Mesh tuft(uint32_t seed,int blades,float bend,float windBend=0){
 Rng r{seed};Mesh m;
 for(int i=0;i<blades;i++){
   float a=6.283f*r(),q=.16f*std::sqrt(r()),b=a+2.2f*(r()-.5f),h=.3f*(.4f+.6f*r()),lean=bend*(.3f+r())*h,w=.0022f+.0022f*r();
   V p{q*std::cos(a),q*std::sin(a),-.02f},go{std::cos(b),std::sin(b),0},side{-go.y,go.x,0};float tone=.62f+.7f*r();
   V mid=p+go*(lean*.3f)+V{0,0,h*.6f},tip=p+go*lean+V{0,0,h*(1-.35f*lean/h)};
   V low=V{tone,tone,tone}*.75f,high=V{tone,tone,tone}*1.05f,n=(V{0,0,1.f}+go*.4f+ball(r)*.3f).unit();
   if(windBend>0){
     mid.x+=windBend*h*.18f;tip.x+=windBend*h;
     w*=.7f;
     if(i==0 && bend<1.f){
       V stalk=p+V{windBend*.38f,0,.39f},end=stalk+V{.055f*windBend,0,.047f};
       V head{1.16f,2.4f,1.26f};
       triangle(m,p-side*.0013f,p+side*.0013f,stalk,high,1,n,.85f);
       triangle(m,stalk-side*.0036f,stalk+side*.0036f,end,head,1,n,.95f);
     }
   }
   triangle(m,p-side*w,p+side*w,mid+side*(w*.8f),low,1,n,.35f);triangle(m,p-side*w,mid+side*(w*.8f),mid-side*(w*.8f),low,1,n,.35f);
   triangle(m,mid-side*(w*.8f),mid+side*(w*.8f),tip,high,1,n,.85f);
 }
 m.finish();return m;
}
// Angular block: a ball cut by random planes, worn a little. About 1 m across.
inline Mesh rock(uint32_t seed,const Noise &noise){
 Rng r{seed};Mesh m;constexpr int cuts=17;V n[cuts];float d[cuts];V stretch{1,.62f+.3f*r(),.42f+.3f*r()};
 for(int i=0;i<cuts;i++){n[i]=ball(r).unit();d[i]=.36f+.17f*r();}
 auto shape=[&](V u){
   float t=1;for(int i=0;i<cuts;i++){float c=u.dot(n[i]);if(c>.05f){float k=d[i]/c;t=std::min(t,k);}}
   t=std::min(t,.62f);
   t*=1+.035f*noise.at(u*3+V{float(seed%97),0,0})+.02f*noise.at(u*9)+.010f*noise.at(u*23);
   V p=u*t;return p*stretch;
 };
 const int k=26;
 for(int f=0;f<6;f++)for(int j=0;j<k;j++)for(int i=0;i<k;i++){
   auto at=[&](int a,int b){float x=std::tan((2.f*a/k-1)*PI/4),y=std::tan((2.f*b/k-1)*PI/4);
     V c=f==0?V{1,x,y}:f==1?V{-1,y,x}:f==2?V{y,1,x}:f==3?V{x,-1,y}:f==4?V{x,y,1}:V{y,x,-1};return shape(c.unit());};
   V a=at(i,j),b=at(i+1,j),c=at(i+1,j+1),e=at(i,j+1);
   if(std::max({a.z,b.z,c.z})<-.12f)continue;
   triangle(m,a,b,c,{1,1,1},3);triangle(m,a,c,e,{1,1,1},3);
 }
 m.finish();return m;
}
}
