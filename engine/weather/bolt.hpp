// Lightning: channels that branch on their way to the ground, and their light in cloud, rain and on the land.
//
// Light of a flash: median optical energy of a first stroke 3.6 MJ and 1.2 MJ for each later one between
// 0.4 and 1 micrometer (Quick and Krider 2013), four strokes, about half of it visible: 4 MJ. The picture
// adds it to the light that falls in while the shutter is open. The path of each channel is invented.
#pragma once
#include "clouds.hpp"
#include <functional>
namespace bolt{
struct Piece{V a,b;float power;};   // Straight bits of a channel. Places as the ray sees them, not above sea level.
struct Lamp{V p;float power;};      // Many pieces together, for lighting other things.
struct Storm{
 vector<Piece> pieces;vector<Lamp> lamps;float fine=22;const V tint{.76f,.92f,1.40f};int struck=0;
 struct Box{V low;float step;int nx,ny,nz;vector<float> a;};vector<Box> glow;
 bool any()const{return !lamps.empty();}
 // A crooked line between two places. Each half is crooked again.
 void crook(vector<V> &out,V a,V b,Rng &r,float rough=.17f){
   float l=(b-a).len();if(l<fine){out.push_back(b);return;}
   V u,v,d=(b-a).unit();basis(d,u,v);float g=6.2832f*r(),e=rough*l*(.35f+.9f*r());V m=(a+b)*.5f+(u*std::cos(g)+v*std::sin(g))*e;crook(out,a,m,r,rough);crook(out,m,b,r,rough);
 }
 void channel(V a,V b,float from,float to,int depth,Rng &r,float floor){
   vector<V> path{a};crook(path,a,b,r);int n=path.size()-1;float whole=(b-a).len();
   for(int i=0;i<n;i++)pieces.push_back({path[i],path[i+1],mix(from,to,(i+.5f)/n)*(path[i+1]-path[i]).len()});
   if(depth>=3)return;
   for(int i=n/12;i<n-2;i++){ // Side branches point onward and die in the air.
     float at=float(i)/n,chance=(depth?.030f:.042f)*(.4f+1.2f*at);if(r()>chance)continue;
     V d=(path[std::min(n,i+6)]-path[std::max(0,i-4)]).unit(),u,v;basis(d,u,v);float g=6.2832f*r(),bend=.35f+.75f*r();V go=(d+(u*std::cos(g)+v*std::sin(g))*bend).unit();
     float l=whole*(1-.75f*at)*(.12f+.38f*r()*r());V e=path[i]+go*l;if(e.z<floor+60)e.z=floor+60+100*r();
     channel(path[i],e,mix(from,to,at)*(.10f+.30f*r()*r()),.01f*from,depth+1,r,floor);}
 }
 // The end of every flash: its pieces share the light, become lamps and light the cloud around s.
 template<class D> void finish(size_t first,float light,float big,float tall,V s,float sag,D dense){
     float sum=0;for(size_t i=first;i<pieces.size();i++)sum+=pieces[i].power;
     float gain=light/sum;for(size_t i=first;i<pieces.size();i++)pieces[i].power*=gain; // Sunlight brings 530 W/m2 of visible light.
     // Bundle the pieces into lamps.
     size_t old=lamps.size();for(size_t i=first;i<pieces.size();i++){V m=(pieces[i].a+pieces[i].b)*.5f;bool in=false;for(size_t k=old;k<lamps.size()&&!in;k++)if((lamps[k].p*(1/lamps[k].power)-m).len()<420*big){lamps[k].p+=m*pieces[i].power;lamps[k].power+=pieces[i].power;in=true;}
       if(!in)lamps.push_back({m*pieces[i].power,pieces[i].power});}
     for(size_t k=old;k<lamps.size();k++)lamps[k].p=lamps[k].p*(1/lamps[k].power);
     std::sort(lamps.begin()+old,lamps.end(),[](const Lamp &a,const Lamp &b){return a.power>b.power;});
     float kept=0,all=0;for(size_t k=old;k<lamps.size();k++){all+=lamps[k].power;if(k<old+18)kept+=lamps[k].power;}if(lamps.size()>old+18)lamps.resize(old+18);for(size_t k=old;k<lamps.size();k++)lamps[k].power*=all/kept;
     // Light in the cloud around it. Drops hardly absorb: they pass it on until it leaks out.
     Box b;b.step=170*big;b.nx=b.ny=150;b.nz=std::min(150,int(tall/b.step)+3);b.low={s.x-.5f*b.nx*b.step,s.y-.5f*b.ny*b.step,-sag};b.a.assign(size_t(b.nx)*b.ny*b.nz,0);
     vector<float> fog(b.a.size());auto cell=[&](int i,int j,int k){return b.low+V{i*b.step,j*b.step,k*b.step};};
     #pragma omp parallel for schedule(dynamic)
     for(int k=0;k<b.nz;k++)for(int j=0;j<b.ny;j++)for(int i=0;i<b.nx;i++)fog[(size_t(k)*b.ny+j)*b.nx+i]=dense(cell(i,j,k));
     #pragma omp parallel for schedule(dynamic)
     for(int k=0;k<b.nz;k++)for(int j=0;j<b.ny;j++)for(int i=0;i<b.nx;i++){V p=cell(i,j,k);float sum=0;
       for(size_t q=old;q<lamps.size();q++){V to=lamps[q].p-p;float r=std::max(110.f*big,to.len()),tau=0;constexpr int m=9;
         for(int c=0;c<m;c++){V x=(p+to*((c+.5f)/m)-b.low)*(1/b.step);int I=x.x+.5f,J=x.y+.5f,K=x.z+.5f;if(I>=0&&J>=0&&K>=0&&I<b.nx&&J<b.ny&&K<b.nz)tau+=fog[(size_t(K)*b.ny+J)*b.nx+I]*r/m;}
         sum+=lamps[q].power/(4*PI*r*r)*(std::exp(-tau)+(1-std::exp(-tau))*std::min(30.f,.6f+.45f*tau)*std::exp(-.012f*tau));}
       b.a[(size_t(k)*b.ny+j)*b.nx+i]=sum;}
     glow.push_back(std::move(b));
 }
 // open: share of flashes that leave the cloud through its side. eyeZ: height of the camera.
 // near: place in m from the camera, or 0 0 to look for heavy rain ahead. ground(x,y): height there.
 template<class F> void make(const clouds::Sky &sky,int flashes,float shutter,V near,V ahead,uint32_t seed,F ground,float energy=4e6f,float open=0,float eyeZ=2){
   using clouds::Sky;Rng r{scramble(seed,8191)};
   auto wet=[&](const clouds::Layer &l,V p){if(l.wet.empty()||Sky::absent(l,p))return 0.f;V q=sky.place(p);auto f=[&](float a){int i=int(std::floor(a/l.dx))%l.n;return i<0?i+l.n:i;};return l.wet[size_t(f(q.y))*l.n+f(q.x)];};
   const clouds::Layer *home=nullptr;for(auto &l:sky.layers)if(l.kind==clouds::STORM)home=&l;
   if(!home)for(auto &l:sky.layers)if(l.rain>0)home=&l;
   if(!home)return;
   const float big=home->kind==clouds::STORM?std::max(1.f,home->thick/20000):1,least=.004f*std::min(1.f,home->ext/.03f); // Storms of giant planets are many times deeper.
   auto dense=[&](V p){float z=sky.heightOf(p),e=0;for(auto &l:sky.layers){if(l.kind==clouds::ICE||z<l.base||z>l.base+l.thick||Sky::absent(l,p))continue;V q=sky.place(p);q.z=z-l.base;e+=Sky::grid(l,l.matter,q);}
     return e;};
   fine=22*big;
   for(int n=0;n<flashes;n++){
     V s{};int thick=0;float best=-9,high=home->base+std::min(.34f*home->thick,3200.f*big)*(.7f+.5f*r());
     for(int k=0;k<3000;k++){ // Flashes start in thick cloud over the heaviest rain.
       V p;if(near.x!=0||near.y!=0){float a=6.2832f*r(),e=(n?4000.f:400.f+4.f*k)*big*std::sqrt(r());p={near.x+e*std::cos(a),near.y+e*std::sin(a),0};}
       else if(home->x!=0||home->y!=0){float a=6.2832f*r(),e=16000*big*std::sqrt(r());p={home->x+e*std::cos(a),home->y+e*std::sin(a),0};}
       else{float t=3000+45000*r(),b=(r()-.5f)*.9f;V side{ahead.y,-ahead.x,0};p=(ahead+side*b)*t;p.z=0;}
       float sag=(p.x*p.x+p.y*p.y)/(2*sky.R),w=.7f*wet(*home,p)+.3f*r()-(near.x!=0||near.y!=0?(p-near).len()/(9000*big):0);int in=0;for(int m=1;m<=6;m++)in+=dense({p.x,p.y,mix(home->base,high,m/6.f)-sag})>least;w+=.4f*in;if(w>best){best=w;s=p;thick=in;}}
     if(thick<4)continue; // No cloud, no flash.
     float base=home->base,sag=(s.x*s.x+s.y*s.y)/(2*sky.R);bool out=open>0&&r()<open;
     if(out){V from{},to{};float most=0; // From high in the cloud out into clear air, where the camera can see it.
       auto free=[&](V p){float tau=0,l=(p-V{0,0,eyeZ}).len();for(int c=0;c<48&&tau<6;c++)tau+=dense(mix(V{0,0,eyeZ},p,(c+.5f)/48))*l/48;return std::exp(-tau);};
       for(int c=0;c<1500;c++){float a=6.2832f*r(),e=16000*big*std::sqrt(r());V p{s.x+e*std::cos(a),s.y+e*std::sin(a),base+home->thick*(.35f+.45f*r())-sag};if(dense(p)<least)continue;
         a=6.2832f*r();float l=(2500+4500*r())*big;V q=p+V{l*std::cos(a),l*std::sin(a),l*(.5f*r()-.6f)};float view=0;for(int m=2;m<=8;m++){V x=mix(p,q,m/8.f);if(dense(x)<least)view+=free(x);}
         view*=.5f+.5f*l/(7000*big);if(view>most){most=view;from=p;to=q;}}
       if(most>.8f){size_t first=pieces.size();channel(from,to,1,.5f,0,r,base-sag-9e4f);finish(first,energy*(.5f+r())/shutter/530,big,home->base+home->thick,from,sag,dense);continue;}
     }
     bool strike=n==0||r()<.65f;struck+=strike;size_t first=pieces.size();V top{s.x,s.y,high-sag};float level=ground(s.x,s.y);
     if(strike){float g=6.2832f*r(),e=(high-base)*(.2f+.6f*r());float x=s.x+e*std::cos(g),y=s.y+e*std::sin(g);channel(top,{x,y,ground(x,y)-2},1,1,0,r,level);}
     int arms=strike?3:5;for(int k=0;k<arms;k++){V go{};float most=0; // Arms stay inside the cloud: the way with the most cloud wins.
       for(int c=0;c<24;c++){float g=6.2832f*(k+r())/arms,e=(1200+4500*r())*big;V to{s.x+e*std::cos(g),s.y+e*std::sin(g),top.z+1600*big*(r()-.35f)};float full=0;for(int m=1;m<=8;m++)full+=dense(top+(to-top)*(m/8.f))>least;if(full<8)continue;if(e>most){most=e;go=to;}}
       if(most>0)channel(top,go,strike?.55f:.9f,.08f,1,r,base-sag-400);}
     if(pieces.size()==first)channel(top,top+V{250,120,300},1,.2f,2,r,base-sag);
     finish(first,energy*(strike?1.f:.6f)*(.5f+r())/shutter/530,big,home->base+home->thick,s,sag,dense);
   }
 }
 // The channels in a picture: thin lines that outshine everything, with the glare that any lens adds. out holds each floats per
 // pixel, the first three are the color. seen(direction,distance,x,y): the share of light that reaches the lens from there.
 template<class S> void draw(vector<float> &out,int each,int W,int H,V eye,V F,V right,V up,float px,S seen)const{
   auto &all=pieces;if(all.empty())return;
   vector<V> add(size_t(W)*H),pass(all.size());
   #pragma omp parallel for schedule(dynamic,16)
   for(size_t i=0;i<all.size();i++){
     V m=(all[i].a+all[i].b)*.5f-eye;float t=m.len();V d=m*(1/t);if(d.dot(F)<.05f)continue;
     float x=.5f*W+d.dot(right)/d.dot(F)/px,y=.5f*H-d.dot(up)/d.dot(F)/px;
     pass[i]=seen(d,t,std::clamp(x,0.f,W-1.f),std::clamp(y,0.f,H-1.f))*tint*(all[i].power/(4*t*t));} // Irradiance at the lens, with a white card in sunlight as 1.
   int reach=W/14;vector<float> flare(size_t(reach+1)*(reach+1));double total=0;float core=W/2600.f; // Glare falls off with nearly the cube of the angle.
   for(int b=0;b<=reach;b++)for(int a=0;a<=reach;a++){float q=std::hypot(float(a),float(b)),v=q<reach?std::pow(1+sq(q/core),-1.7f)-std::pow(1+sq(reach/core),-1.7f):0;flare[size_t(b)*(reach+1)+a]=v;total+=v*(a?2:1)*(b?2:1);}
   for(size_t i=0;i<all.size();i++){
     if(pass[i].top()<=0)continue;V a=all[i].a-eye,b=all[i].b-eye;float fa=a.dot(F),fb=b.dot(F);if(fa<1||fb<1)continue;
     float xa=.5f*W+a.dot(right)/fa/px,ya=.5f*H-a.dot(up)/fa/px,xb=.5f*W+b.dot(right)/fb/px,yb=.5f*H-b.dot(up)/fb/px;int n=std::max(1,int(std::ceil(std::hypot(xb-xa,yb-ya)*2)));if(n>40000)continue;
     float c=((a+b)*.5f).unit().dot(F);V bit=pass[i]*(1/(px*px*c*c*c*n));
     for(int k=0;k<n;k++){float x=mix(xa,xb,(k+.5f)/n)-.5f,y=mix(ya,yb,(k+.5f)/n)-.5f;int X=std::floor(x),Y=std::floor(y);float u=x-X,v=y-Y;
       for(int q=0;q<4;q++){int p=X+(q&1),o=Y+(q>>1);if(p>=0&&o>=0&&p<W&&o<H)add[size_t(o)*W+p]+=bit*((q&1?u:1-u)*(q&2?v:1-v));}}
   }
   vector<int> hot;for(size_t i=0;i<add.size();i++)if(add[i].top()>0)hot.push_back(i);
   #pragma omp parallel for schedule(dynamic,8)
   for(int y=0;y<H;y++)for(int i:hot){int b=std::abs(i/W-y);if(b>reach)continue;int x=i%W;V e=add[i];for(int p=std::max(0,x-reach);p<=std::min(W-1,x+reach);p++){float w=float(flare[size_t(b)*(reach+1)+std::abs(p-x)]/total);size_t k=(size_t(y)*W+p)*each;out[k]+=e.x*w;out[k+1]+=e.y*w;out[k+2]+=e.z*w;}}
 }
 // Mean light around a place, from all sides, in units of sunlight.
 float around(V p)const{
   float sum=0;for(auto &b:glow){V x=(p-b.low)*(1/b.step);if(x.x<0||x.y<0||x.z<0||x.x>=b.nx-1||x.y>=b.ny-1||x.z>=b.nz-1)continue;int i=x.x,j=x.y,k=x.z;float u=x.x-i,v=x.y-j,w=x.z-k;
     auto g=[&](int i,int j,int k){return b.a[(size_t(k)*b.ny+j)*b.nx+i];};
     sum+=mix(mix(mix(g(i,j,k),g(i+1,j,k),u),mix(g(i,j+1,k),g(i+1,j+1,k),u),v),mix(mix(g(i,j,k+1),g(i+1,j,k+1),u),mix(g(i,j+1,k+1),g(i+1,j+1,k+1),u),v),w)*smooth(sat(1.12f-V{x.x-.5f*b.nx,x.y-.5f*b.ny,0}.len()/(.5f*b.nx))/.6f);}
   return sum;
 }
 // Light on a white card at p. One lamp stands for all, chosen by its share. seen(to,far) tells if the way is free.
 template<class S> V on(V p,V n,Rng &r,S seen)const{
   float all=0;for(auto &l:lamps){V t=l.p-p;all+=l.power/std::max(1e4f,t.dot(t));}if(all<=0)return {};
   float pick=r()*all;for(auto &l:lamps){V t=l.p-p;float w=l.power/std::max(1e4f,t.dot(t));pick-=w;if(pick>0)continue;V d=t.unit();float c=n.dot(d);if(c<=0||!seen(d,t.len()))return {};return tint*(all/(4*PI)*c);}
   return {};
 }
};
}
