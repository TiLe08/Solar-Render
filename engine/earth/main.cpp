// Photograph of present-day Earth from the ground. East, north, up, in meters.
// Reads settings as "name numbers" lines on standard input, arrays from the folder in argument 1,
// writes linear RGB to argument 2 and a short record to argument 3. See engine/landscape.py.
#include "land.hpp"
#include "../weather/heaven.hpp"
#include "flora.hpp"
#include "stones.hpp"
#include "../lights.hpp"
#include "soil.hpp"
#include "limb.hpp"
#include <iostream>
#include <unistd.h>
#include <map>
#include <sstream>
using namespace std;
using land::Mix;
map<string,vector<double>> conf;
double num(const string &k,double other){auto i=conf.find(k);return i==conf.end()||i->second.empty()?other:i->second[0];}
V vec(const string &k,V other={}){auto i=conf.find(k);return i==conf.end()||i->second.size()<3?other:V{float(i->second[0]),float(i->second[1]),float(i->second[2])};}
template<class T> vector<T> load(const string &path,size_t n){
 vector<T> a(n);FILE *f=fopen(path.c_str(),"rb");size_t got=f?fread(a.data(),sizeof(T),n,f):0;if(f)fclose(f);
 if(got!=n){fprintf(stderr,"Cannot read %s\n",path.c_str());exit(2);}return a;
}
Noise noise;land::Ground ground;air::Air atmosphere;clouds::Sky deck;low::Air damp;bvh::Forest forest;pebbles::Bed bed;
// Plants of another world: color of the leaves, of light that shines through them, shine of their skin, and what they shed.
struct {bool on=false;V color,glow,litter;float gloss=0;} alien;
vector<air::Source> sources;
#include "reach.hpp"
Reach reach;Jet jet;
bool redTurf=false;
int W,H,spp;float px,far_=0;uint32_t seed;V eye;float wind=4;V blow{0,1,0};float glassy=1;
constexpr int ROCKS=4,TUFTS=4,CONIFERS=3,BROAD=3,SHRUBS=3,SCRUB=5;
struct Wave{float kx,ky,phase,slope,length;};vector<Wave> waves;float slopes=0;
weather::Heaven heaven;auto &dome=heaven.dome;auto &veil=heaven.veil;
struct Star{V dir,light;};vector<Star> stars;
struct Glow{int w=0,h=0;vector<V> a;V x,y,z;
 V at(V d)const{if(!w)return {};
   float u=(atan2(d.dot(y),d.dot(x))/(2*PI)+1)*w-.5f,v=clamp((asin(clamp(d.dot(z),-1.f,1.f))/PI+.5f)*h-.5f,0.f,h-1.001f);int i=u,j=v;u-=i;v-=j;
   auto g=[&](int p,int q){return a[size_t(q)*w+p%w];};return mix(mix(g(i,j),g(i+1,j),u),mix(g(i,j+1),g(i+1,j+1),u),v);}
} glow;
struct Moon{bool on=false;V dir,light,pole,prime,ninety;float size=0,squash=1;int w=0,h=0;vector<float> map;} moon;
float sunSize=.00465f,sunSquash=1;V sunDir;bool sunUp=false;
V airglow{},scattered{}; // Night glow of the high air, and the part of it that the lower air sends down again.
lights::Layer distant,before; // Comets behind the Moon, aurora in front of everything beyond the clouds.
V bare(V d,bool disks);
// Planets and moons as globes: gas giants with clouds and haze, or bare rock. Nearest first.
struct Globe{V dir,pole,color;float size,squash=0;bool gas=false;};vector<Globe> globes;V globeLight;float starPower=1;bool shine=false;int chartW=0,chartH=0;vector<float> chart;
limb::Edge edge; // Set while the star is behind the planet or close to its edge.
float ownMoon=0; // Radius of the moon under our feet, in units of the distance to its planet.
// Share of a disk of radius a that a disk of radius b hides, their centers s apart.
float hidden(float a,float b,float s){
 if(s>=a+b)return 0;if(s<=abs(a-b))return b>=a?1:sq(b/a);
 float p=(s*s+a*a-b*b)/(2*s*a),q=(s*s+b*b-a*a)/(2*s*b);p=clamp(p,-1.f,1.f);q=clamp(q,-1.f,1.f);
 return sat((a*a*(acos(p)-p*sqrt(1-p*p))+b*b*(acos(q)-q*sqrt(1-q*q)))/(PI*a*a));
}
bool globe(V d,V &col){
 for(auto &g:globes){
   if(d.dot(g.dir)<cos(g.size*1.02f))continue;
   // Squeezed along its axis into a ball, where all is simple.
   float k=1/(1-g.squash)-1;auto fit=[&](V v){return v+g.pole*(v.dot(g.pole)*k);};V m=fit(g.dir),q=fit(d);
   float a=q.dot(q),b=q.dot(m),c=m.dot(m)-sq(sin(g.size)),e=b*b-a*c;if(e<=0)continue;
   V n=q*((b-sqrt(e))/a)-m,flat=n.unit();n=fit(flat).unit();
   float day=1;if(g.gas&&ownMoon>0){V to=V{0,0,-ownMoon}-d*((b-sqrt(e))/a);float along=to.dot(globeLight);if(along>0)day=1-hidden(sunSize,ownMoon/along,(to-globeLight*along).dot(to-globeLight*along)>0?sqrt((to-globeLight*along).dot(to-globeLight*along))/along:0);} // The shadow of our own moon on its planet.
   float mu=max(.01f,-n.dot(d)),mu0=n.dot(globeLight);V paint=g.color;
   if(!g.gas){col=mu0>0?paint*(.4f*mu0+1.2f*mu0/(mu0+mu)):V{};return true;}
   if(chartW){
     V x=(V{0,0,1}-g.pole*g.pole.z).unit(),y=g.pole.cross(x);float u=(atan2(flat.dot(y),flat.dot(x))/(2*PI)+1)*chartW,v=clamp((.5f-asin(clamp(flat.dot(g.pole),-1.f,1.f))/PI)*chartH-.5f,0.f,chartH-1.001f);
     int i=u,j=v;u-=i;v-=j;auto at=[&](int p,int q){const float *f=&chart[(size_t(q)*chartW+p%chartW)*3];return V{f[0],f[1],f[2]};};paint=mix(mix(at(i,j),at(i+1,j),u),mix(at(i,j+1),at(i+1,j+1),u),v);
   }
   // Light seeps a little past the terminator of a deep atmosphere.
   float s=.045f,soft=mu0>4*s?mu0:s*log1p(exp(mu0/s));float deep=soft/(soft+mu);
   col=paint*(1.55f*soft*deep+.25f*soft);
   if(edge.on())return col={},true; // The far side is dark. Its rim has a model of its own.
   float w=d.dot(globeLight),gg=.68f,hg=(1-gg*gg)/pow(1+gg*gg-2*gg*w,1.5f),tau=.05f; // Thin haze above the clouds scatters forward.
   col+=V{.97f,.98f,1.f}*(.25f*hg*deep*(1-exp(-tau*(1/mu+1/max(.02f,soft)))));
   col=col*day;return true;
 }
 return false;
}
// Height in km of a ray above the clouds of the nearest gas giant, and the direction straight up at that point.
double above(V d,V &up){
 for(auto &g:globes)if(g.gas){float k=1/(1-g.squash)-1;auto fit=[&](V v){return v+g.pole*(v.dot(g.pole)*k);};V m=fit(g.dir),q=fit(d).unit(),n=q*m.dot(q)-m;double r=sqrt(double(n.dot(n))),R=sin(g.size);up=fit(n).unit();return (r/R-1)*edge.R;}
 return 1e9;
}
// What lies beyond the air and the clouds.
V space(V d,bool disks){
 V c=bare(d,disks);if(!before.on)return c;auto l=before.at(d.x,d.y,d.z);return c*float(l.through)+V{float(l.r),float(l.g),float(l.b)};
}
V bare(V d,bool disks){
 V c=glow.at(d)+airglow*(1/(max(0.f,d.z)+.25f));
 if(!globes.empty()&&d.z>-.05f&&!(shine&&!disks)){V g;if(globe(d,g))return g*atmosphere.tint*starPower;} // A planet that is a lamp of its own must not count twice.
 auto offset=[&](V to,float squash){V up=(V{0,0,1}-to*to.z).unit(),side=to.cross(up);return array<float,2>{d.dot(side),d.dot(up)/squash};};
 if(distant.on){auto l=distant.at(d.x,d.y,d.z);c+=V{float(l.r),float(l.g),float(l.b)};}
 if(!disks)return c;
 V rim{},pass{1,1,1};
 if(edge.on()){V up;double h=above(d,up);if(h>=0&&h<edge.top){rim=edge.light(h,asin(clamp(globeLight.dot(up),-1.f,1.f)),d.dot(globeLight))*atmosphere.tint*starPower;pass=edge.through(h);c=c*pass;}}
 if(sunUp&&d.dot(sunDir)>.9998f){
   auto q=offset(sunDir,sunSquash);float r=hypot(q[0],q[1])/sunSize;
   if(r<1)c+=pass*atmosphere.tint*(starPower/sq(sunSize)*(1-.6f*(1-sqrt(1-r*r)))/.8f);
 }
 if(moon.on&&d.dot(moon.dir)>.9998f){
   auto q=offset(moon.dir,moon.squash);float r=hypot(q[0],q[1])/moon.size;
   if(r<1){
     V up=(V{0,0,1}-moon.dir*moon.dir.z).unit(),side=moon.dir.cross(up);
     V n=(side*(q[0]/moon.size)+up*(q[1]/moon.size)-moon.dir*sqrt(1-r*r)).unit();
     V col{.12f,.115f,.105f};
     if(moon.w){
       float u=atan2(n.dot(moon.ninety),n.dot(moon.prime))/(2*PI)+.5f,v=.5f-asin(clamp(n.dot(moon.pole),-1.f,1.f))/PI;
       float x=u*moon.w-.5f,y=clamp(v*moon.h-.5f,0.f,moon.h-1.001f);int i=floor(x),j=y;x-=i;y-=j;
       auto g=[&](int p,int q){const float *m=&moon.map[(size_t(q)*moon.w+((p%moon.w)+moon.w)%moon.w)*3];return V{m[0],m[1],m[2]};};
       col=mix(mix(g(i,j),g(i+1,j),x),mix(g(i,j+1),g(i+1,j+1),x),y);
     }
     float mu0=n.dot(moon.light),mu=max(.02f,-n.dot(d));
     c=col*(mu0>0?(.4f*mu0+1.2f*mu0/(mu0+mu)):0.f)+col*.00012f;
   }
 }
 return c+rim;
}
// Statistics of a wind-driven sea, Cox and Munk 1954. Long waves are drawn, short ones stay a spread of slopes.
void makeWaves(){
 slopes=.003f*glassy*glassy*glassy+.00512f*max(.05f,wind)*glassy;const int n=46;float peak=clamp(.55f*wind*wind*glassy,.8f,150.f);Rng r{scramble(seed,77)};
 for(int i=0;i<n;i++){
   float l=.10f*pow(peak/.10f,(i+r()*.9f)/n),spread=1.1f*(r()+r()+r()-1.5f)*(1.5f-.5f*i/n),a=atan2(blow.x,blow.y)+spread,k=2*PI/l;
   waves.push_back({k*sin(a),k*cos(a),6.283f*r(),sqrt(2*slopes/n),l});
 }
}
V waveSlope(float x,float y,float foot,float &rest){
 V s{};rest=.0008f;
 x+=.7f*noise(x*.05,y*.05);y+=.7f*noise(x*.05+7,y*.05);
 float gust=1+.45f*noise.fractal(x*.004,y*.004,3);
 for(auto &w:waves){
   float keep=step(foot*1.6f,foot*4,w.length);rest+=.5f*w.slope*w.slope*(1-keep*keep)*gust;
   if(keep<=0)continue;
   float c=cos(w.kx*x+w.ky*y+w.phase)*w.slope*keep*sqrt(gust);float k=1/hypot(w.kx,w.ky);s.x+=c*w.kx*k;s.y+=c*w.ky*k;
 }
 return s;
}
float fresnel(float c){c=1-sat(c);return .02f+.98f*c*c*c*c*c;}
struct Seen{float t=-1;V normal,albedo,soft;float ao=1;int kind=0;bool water=false;float gloss=0,rest=0,snow=0,foam=0,wet=0;}; // kind as in bvh::Tri, 4 ground.
float burden=0,treeReach=0; // Snow on the plants, and how far trees are drawn one by one.
float playa=0; // 1 on the bed of a dried salt lake.
bool near2(V p){return p.x*p.x+p.y*p.y<9e6f;}
// Crust in plates of one to two meters: height of the rim, how much rim, and a number for each plate.
V crust(float x,float y){
 x+=.22f*noise.fractal(x*.9f,y*.9f+7,3);y+=.22f*noise.fractal(x*.9f+31,y*.9f,3);x/=1.5f;y/=1.5f;int X=floor(x),Y=floor(y);float a=9,b=9,mark=0;V A{},B{};
 for(int j=-1;j<=1;j++)for(int i=-1;i<=1;i++){uint32_t h=scramble(uint32_t(X+i)*73856093u^uint32_t(Y+j)*19349663u,17);V q{X+i+.1f+.8f*unit(h),Y+j+.1f+.8f*unit(scramble(h,3)),0};float d=sq(q.x-x)+sq(q.y-y);if(d<a){b=a;B=A;a=d;A=q;mark=unit(scramble(h,9));}else if(d<b){b=d;B=q;}}
 V g=B-A;float edge=(b-a)*.5f/max(.05f,g.len())*1.5f,rim=exp(-sq(edge/.055f))*(.55f+.9f*noise.fractal(x*3.1f,y*3.1f,3)+.3f);return {.045f*max(0.f,rim),max(0.f,rim),mark};
}
// Water near the shore: the baked wave, ripples on it, foam, and sand shining through where it is shallow.
void surfAt(V p,V d,float foot,Seen &s){
 const auto &sh=ground.shore;auto w=sh.at(p.x,p.y,1);float wide=foot/max(.05f,-d.z)*.5f;s.water=true;
 V n=ground.normal(p.x,p.y,foot),r=waveSlope(p.x,p.y,max(wide,foot),s.rest);float calm=w.s<0?.12f:mix(.45f,1.f,sat(w.s/160));s.rest*=calm*calm;
 float thick=sh.lace(p.x,p.y,w.foam,foot);
 V slope{-n.x/n.z+r.x*calm,-n.y/n.z+r.y*calm,0};
 if(thick>0){auto h=[&](float x,float y){return noise.fractal(x*7,y*7,4,.65f);};float e=.012f,c=h(p.x,p.y),k=.035f/e*sat(.05f/foot)*(.4f+w.roll);slope+=V{h(p.x+e,p.y)-c,h(p.x,p.y+e)-c,0}*(k*thick);}
 s.normal=V{-slope.x,-slope.y,1}.unit();s.foam=thick;
 // Light that enters shallow water comes back from the bed, and thin crests let some of it through.
 float clear=exp(-2*w.depth/1.1f);V deep=ground.dry(p.x,p.y)*.0f+V{.007f,.020f,.026f},stirred=V{.045f,.050f,.040f}*(.25f+.75f*sat(w.foam*1.6f));
 s.albedo=mix(mix(deep,stirred,step(220,20,w.s)),sh.beach*.42f,clear)+V{.004f,.020f,.017f}*w.crest;
}
bool look(V o,V d,float far,Seen &s,bool detail){
 float g=ground.find(o,d,far,detail?.004f:.3f,px*(detail?.8f:3));if(g==0&&!detail)g=1e-3f; // A mirrored ray that starts right in front of a bank.
 float t=g>0?g:far;
 bvh::Hit h=forest.hit(o,d,t);
 if(bed.on){
   auto e=bed.hit(o,d,t);
   if(e.stone>=0){
     s.t=t=e.t;s.kind=5;V p=o+d*t;V n=pebbles::out(e.normal);s.soft=n;V c=ground.color(p.x,p.y);Mix m=ground.cover(p.x,p.y);float grown=sat(.25f+m.forest+m.grass+m.shrub+m.wet);
     V rock=mix(c,V{.13f,.115f,.10f},.55f*grown);if(alien.on)rock=rock*.72f;s.albedo=bed.look(e,p,max(.0006f,t*px*.7f),rock,alien.on?mix(c,alien.litter,.5f*grown):c*.8f,grown,ground,n);
     if(n.dot(d)>-.02f)n=(n-d*(n.dot(d)+.02f)).unit();s.normal=n;return true;
   }
 }
 if(h.copy>=0){
   const auto &c=forest.copies[h.copy];const auto &q=forest.meshes[c.mesh].tri[h.tri];
   s.t=t;V n=bvh::Forest::normal(c,q.u.cross(q.v));if(n.dot(d)>0)n=-n;
   s.normal=n;s.soft=q.soft.dot(q.soft)>0?bvh::Forest::normal(c,q.soft):n;s.albedo=q.kind==2||q.kind==flora::DEAD||q.kind==flora::BULB?q.color:q.kind==plants::PAD?snow::WHITE:q.color*c.tint;s.ao=q.ao;if(q.kind==plants::PAD)s.snow=1;s.kind=q.kind;s.gloss=q.gloss;
   if(q.bent>=0){ // Curved leaf or stem.
     V l=forest.meshes[c.mesh].curved(q,bvh::Forest::local(c,o-c.at),bvh::Forest::local(c,d)),flat=n;n=bvh::Forest::normal(c,l);if(n.dot(flat)<0)n=-n;if(n.dot(d)>-.01f)n=(n-d*(n.dot(d)+.01f)).unit();
     s.normal=n;V up=bvh::Forest::normal(c,q.soft);s.soft=n;(void)up;
     if(detail&&s.t<60){V p=o+d*t;float e=noise.fractal(p.x*90+p.z*40,p.y*90-p.z*37,3,.6f)*sat(.006f/(s.t*px));s.albedo=s.albedo*(1+.35f*e);if(q.kind==2)s.normal=(n+V{noise(p.x*70,p.z*50),noise(p.y*70,p.z*50+9),noise(p.x*60+p.y*60,p.z*160)}*.28f*sat(.01f/(s.t*px))).unit();}
   }
   if(q.kind==3&&detail){
     V p=o+d*t;float e=noise.fractal(p.x*9+p.z*5,p.y*9-p.z*7,4,.6f),f=noise.fractal(p.x*60+p.z*31,p.y*60-p.z*43,3,.7f);
     if(float lies=ground.winter*step(.55f,.80f,n.z+.25f*noise.fractal(p.x*3,p.y*3,3));lies>0){s.albedo=mix(s.albedo,snow::WHITE,lies);s.snow=lies;e*=1-lies;f*=1-lies;}
     s.normal=s.soft=(n+V{f,noise(p.y*70,p.z*70+p.x*20),.5f*e}*.16f).unit();s.albedo=s.albedo*(1+.30f*e+.22f*f);
   }
   return true;
 }
 if(g<=0)return false;
 s.t=g;s.kind=4;V p=o+d*g;float foot=max(.0008f,g*px*.6f);
 Mix m=ground.cover(p.x,p.y);V c=ground.color(p.x,p.y);
 s.albedo=c;s.snow=ground.snowy(c);
 if(ground.isWater(p.x,p.y,m,c)&&(ground.shore.on()||redTurf||ground.normal(p.x,p.y,6).z>.998f)){ // A bank that the map calls water is no mirror.
   if(float w;ground.wild(p.x,p.y,w)){surfAt(p,d,foot,s);return true;}
   s.water=true;s.normal=waveSlope(p.x,p.y,max(foot/max(.02f,-d.z)*.5f,foot),s.rest);if(!reach.section.empty())reach.riffles(p,foot,s.normal,s.rest,s.foam,s.albedo);
   if(jet.speed>0){
     V delta=p-jet.base;float radius=hypot(delta.x,delta.y);
     float phase=radius*6.8f+.44f*noise.fractal(p.x,p.y,2);
     s.normal+=delta*(.086f*cos(phase)*exp(-radius/7)/max(.1f,radius));
     s.foam=step(2.7f,.28f,radius+.7f*noise.fractal(p.x*3,p.y*3,3));
   }
   s.normal=V{-s.normal.x,-s.normal.y,1}.unit();
   return true;
 }
 V n=ground.normal(p.x,p.y,foot);
 land::Ground::Wall wall=ground.wall(p.x,p.y);if(!wall.plain())n=mix(n,ground.wallNormal(p,max(.004f,g*px*.8f),wall),sat(max(wall.steep,wall.apron)*4)).unit();
 s.normal=n;s.soft=n;
 if(ground.winter>0){ // A satellite pixel blends white snow with dark rock, heath and trees. Pull them apart again.
   float l=luma(c),low=min({c.x,c.y,c.z})/max(.01f,c.top()),part=sat((l-.13f)/.47f)*step(.50f,.68f,low),steep=1-ground.normal(p.x,p.y,max(6.f,foot)).z;
   if(g<treeReach)part=max(part,step(.3f,.6f,m.forest)*(1-.8f*step(.12f,.3f,steep)));
   if(part>.02f){
     float grain=.5f+.42f*(noise.fractal(p.x*.09f+4,p.y*.09f,3,.6f)*sat(8/foot)+.8f*noise.fractal(p.x*.75f,p.y*.75f+9,3,.6f)*sat(1.2f/foot)),limit=clamp(grain+1.6f*(steep-.12f),.02f,.97f),sharp=sat(5/foot);
     float lies=mix(part,step(limit-.10f,limit+.10f,part),sharp);if(part>.93f)lies=1;
     V rock=V{.120f,.106f,.092f}*(1+.35f*noise.fractal(p.x*.3f,p.y*.3f,3));c=mix(rock,snow::WHITE*clamp(.80f+.25f*l,.85f,1.02f),lies);s.albedo=c;s.snow=lies;
   }
 }
 V wide=foot<4?ground.normal(p.x,p.y,4):n;float slope=sqrt(1-wide.z*wide.z)/max(.05f,wide.z),high=p.z+(p.x*p.x+p.y*p.y)*(.5f/float(ground.R));
 V bend{};float hang=step(.45f,.95f,slope),rock=max(m.bare+.5f*m.moss,s.snow*hang);
 if(detail){
   // Relief between the size of a pixel and the finest baked grid, as a tilt of the surface.
   float k=(.05f*(1-s.snow)+.02f*s.snow+rock*(.10f+.10f*min(1.3f,slope))+.16f*m.forest)*ground.rough,cell=ground.around(p.x,p.y).step;int i=0;
   for(float l=ground.fine*3.2f;l>foot*mix(4.f,9.f,hang)&&i<10;l*=.5f,i++){
     if(l>cell*2.4f&&l<ground.fine*1.1f)continue;
     // On cliffs, thin beds and long upright joints take turns.
     float tall=mix(1.6f,i&1?.35f:l>40?1.4f:2.8f,hang),flat=mix(1,i&1||l>40?1:.45f,hang);
     V q{p.x/l*flat+7.3f*i,p.y/l*flat+3.1f*i,high/l*tall};float fade=sat(l/(foot*mix(4.f,9.f,hang))-1);
     bend+=V{noise.at(q),noise.at(q+V{31.7f,5.3f,2.1f}),.7f*noise.at(q+V{3.7f,55.3f,9.1f})}*(k*fade*(1-.85f*playa)*(1-wall.steep)*(l>ground.fine*1.1f?.6f:1.f));
   }
 }
 // Snow stays on ledges and slides off steep rock, also where a satellite pixel blends both.
 V tilt=(wide+bend).unit();float steep=sqrt(max(0.f,1-tilt.z*tilt.z))/max(.05f,tilt.z);
 float shed=s.snow*step(.72f,1.0f,steep);
 if(shed>0){c=mix(c,V{.125f,.112f,.10f},shed);s.albedo=c;s.snow*=1-shed;}
 if(!detail)return true;
 n=(n+bend).unit();if(n.dot(d)>-.02f)n=(n-d*(n.dot(d)+.02f)).unit();
 {
   float bare=sat(max(rock,hang)*(1-s.snow))*mix(.12f,1.f,step(.12f,.4f,slope));
   float stony=step(.10f,.38f,slope)*sat(1.2f*max(rock,1-m.forest-.5f*m.grass));
   if(float w;ground.wild(p.x,p.y,w)){float k=1-ground.shore.dune(p.x,p.y,w);bare*=k;stony*=k;} // Sand has no beds.
   if(!redTurf&&stony>0&&s.snow<.5f){
     // From above a wall is a few pixels, often in shadow and lit by blue sky. Its rock has the hue of the sunlit ground around it.
     V m{};float all=0;for(int k=0;k<10;k++){float a=k*2.4f,q=40+16*k;V v=ground.color(p.x+q*cos(a),p.y+q*sin(a));float w=sq(luma(v)*max(0.f,1-v.z/max(.01f,v.x)))+1e-9f;m+=v*w;all+=w;}
     m=m*(1/all);c=mix(c,m*(mix(luma(m),luma(c),.4f*sat(luma(c)/max(.01f,luma(m))))/max(.01f,luma(m))),.85f*stony);
   }
   if(bare>.05f){
     auto q=rock::tone(p.x,p.y,high,hang,max(foot,.004f),ground.stone);float w=.16f*bare*q.warm;
     c=c*mix(1.f,q.light,bare)*V{1+w,1+.15f*w,1-1.1f*w};
   }
   // Crowns too far away to be drawn one by one still catch the light one by one.
   if(m.forest>.3f&&g>2500)c=c*max(.25f,1+m.forest*(.75f*noise.fractal(p.x/9,p.y/9,2)*sat(9/foot)+.35f*noise.fractal(p.x/70,p.y/70,3)));
   s.albedo=c;
 }
 if(playa>0&&near2(p)){ // Salt grows out of the cracks of a drying lake and lifts their rims.
   float h=sat(1.6f-foot/.05f);if(h>0){V a=crust(p.x,p.y);float e=foot*1.5f+.012f;V x=crust(p.x+e,p.y),y=crust(p.x,p.y+e);n=(n+V{-(x.x-a.x)/e,-(y.x-a.x)/e,0}*(playa*h)).unit();c=c*(1+playa*h*(.20f*a.y-.05f+.10f*(a.z-.5f)));s.albedo=c;}
 }
 // Patches, grains and stains finer than a satellite pixel.
 float fresh=ground.snowfall*step(1.3f,.75f,sqrt(1-n.z*n.z)/max(.05f,n.z)+.25f*noise.fractal(p.x*.2,p.y*.2,4));
 float broad=noise.fractal(p.x*.21,p.y*.21,clamp(int(log2(1.6f/foot)+1),1,4),.6f),mid=noise.fractal(p.x*2.3+5,p.y*2.3,4,.62f)*sat(.10f/foot),grain=noise.fractal(p.x*41,p.y*41+3,3,.75f)*sat(.012f/foot);
 float near=sat(1.5f-g/1500);
 float green=m.grass+m.crop+m.wet+m.shrub+.7f*m.moss+m.forest;
 float stain=1+(.16f*broad+.20f*mid+.26f*grain)*mix(1,ground.winter>0?.05f:.18f,s.snow)*mix(.35f,1,near);
 s.albedo=c*max(.25f,stain);
 // Between plants the soil shows: darker and browner than the mean of the pixel.
 float bareSoil=sat(green)*step(150,30,g)*(1-s.snow);
 if(alien.on&&slope<1.3f&&g>40){ // Low heath covers slopes in patches, thinner where they are steep.
   V fall=ground.normal(p.x,p.y,14);float cut=ground.cut?ground.cut(p.x,p.y,-fall.x/fall.z,-fall.y/fall.z,1.5f)*step(35,140,g):0;
   float heath=-.20f*cut+noise.fractal(p.x*.024f+9,p.y*.024f,4,.6f)+.55f*noise.fractal(p.x*.21f,p.y*.21f+6,3)*sat(1.5f/foot-.2f)+.35f*noise.fractal(p.x*1.3f,p.y*1.3f,2)*sat(.25f/foot);
   s.albedo=s.albedo*clamp(1+.16f*cut,.45f,1.3f); // Sky light reaches the floor of a gully less.
   s.albedo=mix(s.albedo,alien.color*2.f*max(.4f,stain),.80f*step(-.22f,.18f,heath)*step(1.3f,.55f,slope)*step(40,160,g)*(1-m.water));
 }
 if(alien.on){ // Shed leaves lie in drifts, with soil and dark films of life between them.
   float drift=noise.fractal(p.x*.9f+3,p.y*.9f,4,.6f),film=noise.fractal(p.x*3.1f,p.y*3.1f+8,4,.65f);V floor=mix(alien.litter,alien.litter*V{.42f,.38f,.38f},step(-.15f,.35f,drift));
   floor=mix(floor,alien.color*1.6f,.75f*step(.02f,.30f,film));s.albedo=mix(s.albedo,floor*max(.3f,stain),.85f*sat(green)*step(400,60,g)*(1-s.snow));
 }else s.albedo=mix(s.albedo,V{luma(c)*1.05f,luma(c)*.82f,luma(c)*.58f}*max(.3f,stain)*.8f,.7f*bareSoil);
 if(fresh>0){s.albedo=mix(s.albedo,snow::WHITE*(1+.02f*mid),fresh);s.snow=max(s.snow,fresh);}
 V grit{};
 if(ground.crumble>0&&g<45){auto q=soil::gravel(p.x,p.y,foot,scramble(seed,43));float k=1-s.snow;grit=q.bump*(.75f*k);
   // Stones of the soil have the color of the rock here, not of the shed leaves.
   s.albedo=mix(s.albedo,(q.tone>1?mix(s.albedo,c,.35f):s.albedo)*q.tone,k);}
 float bump=mix(.13f,.05f,s.snow)*sq(sat(.02f/foot));
 s.normal=(n+grit+V{noise(p.x*53,p.y*53),noise(p.x*53+9,p.y*53+4),0}*bump+V{noise(p.x*11,p.y*11),noise(p.x*11+9,p.y*11+4),0}*(.10f*sq(sat(.08f/foot)))).unit();
 if(float w;ground.wild(p.x,p.y,w)&&w<0){auto q=ground.shore.at(p.x,p.y,1);if(q.wet>0){s.wet=q.wet;s.normal=mix(s.normal,V{0,0,1},.7f*q.wet).unit();s.albedo=s.albedo*mix(1.f,.42f,step(0,.35f,q.wet));}}
 return true;
}
float shadowBias(float t){return .0015f+t*2.0f*px*.5f+t*2e-6f;}
bool blocked(V p,V d,float foot=.05f){
 if(d.z<=-.02f)return true;
 float far=min(d.z>.001f?9500/d.z:3e5f,3e5f);
 if(ground.find(p,d,far,foot)>0)return true;
 float t=min(far,5000.f);if(forest.hit(p,d,t,true).copy>=0)return true;
 return bed.hit(p,d,min(far,60.f),true).stone>=0;
}
V ball3(Rng &r){return plants::ball(r);}
V sunSample(const air::Source &s,Rng &r){V a,b;basis(s.dir,a,b);float q=sqrt(r())*(s.size>0?s.size:sunSize),p=6.2832f*r();return (s.dir+a*(q*cos(p))+b*(q*sin(p))).unit();}
vector<V> fallback(1);
// Direct beam at a point: attenuation by clear air and by clouds.
V beamAt(V p,const air::Source &s,float cloudTau){return atmosphere.beam(p.z+(double(p.x)*p.x+double(p.y)*p.y)/(2*ground.R),s.dir,s.power,p.x,p.y)*s.paint*exp(-cloudTau);}
float sparkle_(V p,const Seen &s,const air::Source &light){return snow::sparkle(p.x,p.y,max(.002f,s.t*px),light.size>0?light.size:sunSize,scramble(seed,61));}
V shade(V o,V d,const Seen &s,Rng &r,const vector<float> &tau,bool primary){
 V p=o+d*s.t,col{},under{};float bias=shadowBias(s.t);
 if(s.water){
   // One facet of the unresolved ripples per sample, seen by its share of the view.
   V n;for(int k=0;k<6;k++){float a=sqrt(-2*log(max(1e-6f,r()))*s.rest*.5f),b=6.2832f*r();n=(V{s.normal.x/s.normal.z+a*cos(b),s.normal.y/s.normal.z+a*sin(b),1}).unit();if(n.dot(d)<-.01f)break;}
   float c=max(.02f,-n.dot(d));V q=(d+n*(2*c)).unit();if(q.z<.005f)q=V{q.x,q.y,.005f+abs(q.z)*.5f}.unit();
   float F=fresnel(c);V mirror=dome.at(q);
   if(alien.on&&s.t>150){ // Far out a pixel holds thousands of facets, and the sky they mirror varies little. Average some of them at once.
     V m=mirror*F;float f=F;int all=1;for(int k=0;k<7;k++){float a=sqrt(-2*log(max(1e-6f,r()))*s.rest*.5f),b=6.2832f*r();V n2=(V{s.normal.x/s.normal.z+a*cos(b),s.normal.y/s.normal.z+a*sin(b),1}).unit();float c2=-n2.dot(d);if(c2<.01f)continue;
       V q2=(d+n2*(2*c2)).unit();if(q2.z<.005f)q2=V{q2.x,q2.y,.005f+abs(q2.z)*.5f}.unit();float e=fresnel(c2);m+=dome.at(q2)*e;f+=e;all++;}
     mirror=m*(1/f);F=f/all;
   }
   if(primary&&!(alien.on&&s.t>6000)){
     Seen t;V from=p+V{0,0,bias+.02f};
     bool reflectedHit=look(from,q,60000,t,false);
     if(reflectedHit){
      if(t.water)mirror=mirror*.07f;else{ // It meets the lake again right at the shore, below the dark bank.
       V lit{};for(size_t k=0;k<sources.size();k++)lit+=beamAt(p,sources[k],tau[k])*max(0.f,(t.kind==1?t.soft:t.normal).dot(sources[k].dir));
       V c=t.albedo*(lit*(t.kind==1?.6f:.8f)+dome.on(t.kind==1?t.soft:t.normal)*t.ao);
       float keep=exp(-t.t*(float(atmosphere.mie[5]+atmosphere.ray[5])));mirror=mix(dome.at({q.x,q.y,.02f}),c,keep);
     }}
     if(jet.speed>0)mirror=jet.scatter(from,q,reflectedHit?t.t:60000,mirror,r());
   }
   if(s.foam>0){
     V white{},c2=V{.72f,.74f,.75f}*(.80f+.20f*s.foam),n=s.normal;
     for(size_t k=0;k<sources.size();k++){V l=sunSample(sources[k],r);float a=.65f*max(0.f,n.dot(l))+.35f*max(0.f,.45f+.55f*n.dot(l))*.6f;V b=beamAt(p,sources[k],tau[k]);if(b.top()<=0||l.z<=0||blocked(p+V{0,0,bias+.02f},l))continue;white+=b*a;}
     // Bubbles heap up in clumps with dark hollows between them, down to the size of a hand.
     float fine=sat(.12f/(s.t*px)-.3f),heap=1+.85f*sat(.9f/(s.t*px)-.3f)*noise.fractal(p.x*1.9,p.y*1.9,3,.6f)+1.1f*fine*noise.fractal(p.x*11,p.y*11+5,3,.7f);
     under=c2*(white+dome.on(n)*.92f)*clamp(heap,.30f,1.45f);
   }
   col=mirror*F+s.albedo*.8f*dome.on({0,0,1})*(1-F);
   for(size_t k=0;k<sources.size();k++){
     V l=sources[k].dir,b=beamAt(p,sources[k],tau[k]);if(b.top()<=0||l.z<=0||blocked(p+V{0,0,bias+.02f},l))continue;
     col+=s.albedo*b*(l.z*.8f*(1-F));
     V h=(l-d).unit();float var=max(.0002f,s.rest+2e-5f),sx=h.x/h.z-(-0.f)-s.normal.x/s.normal.z,sy=h.y/h.z-s.normal.y/s.normal.z;
     float pr=exp(-(sx*sx+sy*sy)/var)/(PI*var);
     col+=b*(PI*pr*fresnel(-h.dot(d))/(4*(max(0.f,-d.z)+.6f*sqrt(var))*sq(sq(h.z))));
   }
   if(s.foam>0)col=mix(col,under,s.foam);
   return col;
 }
 V n=s.normal,out=p+n*bias;
 if(alien.on&&(s.kind==1||s.kind==flora::DEAD||s.kind==flora::BULB)){
   // Dark leaves are seen by the shine of their skin more than by their color.
   float shine=alien.gloss*s.gloss;V through=s.kind==1?alien.glow:s.kind==flora::BULB?s.albedo:s.albedo*.5f;V skin=s.kind==flora::BULB?s.albedo*.25f:s.albedo;
   for(size_t k=0;k<sources.size();k++){
     V b=beamAt(p,sources[k],tau[k]);if(b.top()<=0)continue;V l=sunSample(sources[k],r);float a=n.dot(l);if(blocked(p+(a>0?n:-n)*bias+l*bias,l))continue;
     if(a<=0){col+=through*b*(-a);continue;}
     V h=(l-d).unit();float e=mix(12.f,70.f,shine),nv=max(.05f,-n.dot(d));
     col+=skin*b*a+b*(shine*fresnel(-h.dot(d))*(e+2)/(8*max(a,nv))*pow(sat(n.dot(h)),e)*a);
   }
   V m=dome.on(n)*(.35f+.65f*s.ao),back=dome.on(-n)*(.35f+.65f*s.ao);
   if(primary&&s.t<250){V q=cosine(n,r(),r());float far=6;if(forest.hit(out,q,far,true).copy>=0)m=m*.18f;}else m=m*.75f;
   col+=skin*m+through*back*.6f;
   V q=(d-n*(2*n.dot(d))+ball3(r)*mix(.55f,.22f,shine)).unit();
   if(shine>0&&q.dot(n)>0){float open=.25f+.75f*s.ao;if(primary&&s.t<250){float far=6;open=q.z<0||forest.hit(out,q,far,true).copy>=0?.08f:1;}else if(q.z<0)open=.1f;col+=dome.at(q)*(shine*(.02f+fresnel(-n.dot(d)))*open);}
   return col;
 }
 if(s.kind==1){
   for(size_t k=0;k<sources.size();k++){
     V b=beamAt(p,sources[k],tau[k]);if(b.top()<=0)continue;V l=sunSample(sources[k],r);
     float a=n.dot(l);if(blocked(p+(a>0?n:-n)*bias+l*bias,l))continue;
     float round=max(0.f,s.soft.dot(l));
     // Leaves pass part of the light, greener than they reflect it.
     col+=b*(a>0?s.albedo*(.65f*a+.35f*round):s.albedo*V{.80f,1.02f,.45f}*(-a*.62f));
   }
   col+=s.albedo*dome.on(s.soft)*s.ao;
   return col;
 }
 float open=s.kind==4?1:s.ao;
 for(size_t k=0;k<sources.size();k++){
   V l=sunSample(sources[k],r);float a=n.dot(l);if(a<=0)continue;
   V b=beamAt(p,sources[k],tau[k]);if(b.top()<=0||blocked(out,l,max(.03f,s.t*px*1.5f)))continue;
   float back=1;
   if(s.kind==4||s.kind==3||s.kind==5){float c=-d.dot(l);back=1+.25f*pow(sat(c),6)*(1-s.snow);} // Shadows hide behind their grains.
   col+=s.albedo*b*(a*back);
   if(s.snow>.3f){ // Snow throws light forward, and single crystals flash.
     col+=s.albedo*b*(a*.55f*s.snow*pow(sat(d.dot(l)),5));
     if(s.kind==4)col+=b*(sparkle_(p,s,sources[k])*s.snow*step(0,.1f,a));}
   if(s.snow>.3f){V h=(l-d).unit();col+=b*(s.snow*sat(.02f/(s.t*px))*pow(sat(n.dot(h)),30)*fresnel(-h.dot(d)));}
   if(s.gloss>0){V h=(l-d).unit();col+=b*(s.gloss*pow(sat(n.dot(h)),60)*1.2f);}
 }
 if(primary){
   const int rays=spp<8?3:spp<16?2:1;V sum{},light=dome.on({0,0,1})*.45f;
   for(size_t k=0;k<sources.size();k++)light+=beamAt(p,sources[k],tau[k])*(.30f*max(0.f,sources[k].dir.z));
   const float most=2.5f*dome.on(n).top();auto lost=[&](V v){float m=v.top();return m>most?v*(most/m):v;};
   for(int i=0;i<rays;i++){
     V q=cosine(n,(i+r())/rays,r());float t=400;
     float g=ground.find(out,q,3000,max(.08f,s.t*px*3));auto h=forest.hit(out,q,t,false);if(bed.on&&g<=0&&h.copy<0&&bed.hit(out,q,12).stone>=0)g=1;
     // Open sky is known exactly. Only what hides it needs sampling, so open ground has no noise.
     if(g>0||h.copy>=0)sum+=(h.copy>=0?(alien.on?alien.color*1.5f:mix(forest.copies[h.copy].tint*.7f,snow::WHITE*.8f,.5f*burden)):mix(s.albedo,ground.color(p.x,p.y),.5f))*light-lost(dome.at(q));
   }
   sum=dome.on(n)+sum*(1.f/rays);
   col+=s.albedo*V{max(0.f,sum.x),max(0.f,sum.y),max(0.f,sum.z)};
 }else col+=s.albedo*dome.on(n)*open;
 if(s.wet>0&&primary){ // Sand that a wave has just left is a dull mirror.
   V m=(V{0,0,1}+ground.normal(p.x,p.y,.3f)*.6f+ball3(r)*mix(.10f,.012f,s.wet)+(n-V{0,0,1})*(.35f*(1-s.wet)+.03f)).unit();float c=max(.02f,-m.dot(d));V q=(d+m*(2*c)).unit();if(q.z<.01f)q=V{q.x,q.y,.01f}.unit();
   float F=fresnel(c)*step(.02f,1.1f,s.wet+.25f*s.wet*noise.fractal(p.x*.7,p.y*.7,4));V back=dome.at(q);Seen t;
   if(look(p+V{0,0,bias+.01f},q,20000,t,false)&&!t.water){V lit{};for(size_t k=0;k<sources.size();k++)lit+=beamAt(p,sources[k],tau[k])*max(0.f,t.normal.dot(sources[k].dir));back=t.albedo*(lit*.7f+dome.on(t.normal)*t.ao);}
   for(size_t k=0;k<sources.size();k++){V l=sources[k].dir,h=(l-d).unit();float var=mix(.012f,.0009f,s.wet),e=(sq(h.x/h.z-m.x/m.z)+sq(h.y/h.z-m.y/m.z))/var;if(l.z>0&&e<12){V b=beamAt(p,sources[k],tau[k]);if(b.top()>0&&!blocked(p+V{0,0,bias+.02f},l))back+=b*(exp(-e)/(var*4*max(.05f,-d.z)));}}
   col=col*(1-F)+back*F;
 }
 return col;
}
// Salt and moving sand keep a beach bare. Nothing roots in the sea.
bool grows(float x,float y){float s;if(!ground.wild(x,y,s)||s<-surf::Shore::WIDE)return true;return !ground.shore.sea(x,y,s)&&ground.shore.dune(x,y,s)<.35f+.3f*noise(x*.7,y*.7);}
void plant(){
 Rng r{scramble(seed,5)};
 bool bare=num("leafless",0)>0;float needle=num("needle",.5),tallGrass=num("grass_height",.25),lushness=playa>.5f?0:num("grass",1),stones=num("stones",1),bed_share=num("stone_share",0);
 for(int i=0;i<ROCKS;i++)forest.meshes.push_back(plants::rock(scramble(seed,100+i),noise));
 for(int i=0;i<TUFTS;i++)forest.meshes.push_back(plants::tuft(scramble(seed,200+i),i<2?46:30,i<2?.7f:1.1f,redTurf?min(.65f,.075f*wind):0.f));
 bool woods=conf.count("singles")||ground.data[1].cover.size();
 if(woods){
   for(int i=0;i<CONIFERS;i++)forest.meshes.push_back(plants::conifer(scramble(seed,300+i),burden));
   for(int i=0;i<BROAD;i++)forest.meshes.push_back(plants::broadleaf(scramble(seed,400+i),bare,burden));
   for(int i=0;i<SHRUBS;i++)forest.meshes.push_back(plants::shrub(scramble(seed,500+i),bare,burden));
 }
 int firstTree=ROCKS+TUFTS,firstBroad=firstTree+CONIFERS,firstShrub=firstBroad+BROAD;
 auto add=[&](float x,float y,float wide,float tall,int mesh,V tint,float sink=0){if(!grows(x,y))return;
   float a=6.2832f*r(),z=ground.height(x,y);
   bool tuft=redTurf&&mesh>=ROCKS&&mesh<ROCKS+TUFTS;
   if(tuft)a=atan2(blow.y,blow.x)+.48f*noise.fractal(x*.7f,y*.7f,2)+.09f*(a-3.14f);
   if(hypot(x,y)<600&&!ground.rest(x,y,z))return;forest.copies.push_back({{x,y,z-sink},tint,cos(a),sin(a),wide,tall,mesh});
   if(tuft){V n=ground.normal(x,y,.23f);auto &c=forest.copies.back();
     c.gx=-n.x/max(.6f,n.z);c.gy=-n.y/max(.6f,n.z);}
 };
 auto leafColor=[&](float x,float y,float boost){
   V c=ground.color(x,y);float l=luma(c),snow=ground.snowy(c);
   // Snow, roads and roofs in the pixel say nothing about the leaves.
   if(redTurf)return c*(boost*(.74f+.54f*r()));
   float plain=max(step(.15f,.4f,snow),step(.62f,.85f,c.z/max(.01f,max(c.x,c.y))));c=mix(c,V{.045f,.062f,.034f},plain);l=luma(c);
   c=c*(boost*(.85f+.3f*r()));l=luma(c);float k=clamp(l,.05f,boost<1.8f?.28f:.15f)/max(.005f,l);c=c*k;
   return V{c.x*(.92f+.16f*r()),c.y,c.z*.80f};};
 // Spruce and pine stay green in autumn, while the pixel shows their colorful neighbors.
 auto needleColor=[&](float x,float y,float boost){V c=leafColor(x,y,boost);return mix(c,V{.84f,1.10f,.38f}*(.6f*luma(c)),step(.72f,.95f,c.x/max(.001f,c.y)));};
 auto kindAt=[&](float x,float y){return needle>=1||r()<sat(needle+.5f*noise(x*.01,y*.01)*(needle*(1-needle)*4))?0:1;};
 // Mapped trees at their own places.
 int n=num("singles",0),kept=0;vector<float> t;
 if(n)t=load<float>("singles",size_t(n)*4);
 vector<array<float,3>> mapped;
 for(int i=0;i<n;i++){
   float x=t[i*4],y=t[i*4+1],h=t[i*4+2]*(.95f+.12f*r()),c=t[i*4+3];
   if(hypot(x,y)<c+num("clearing",4)||h<2)continue;
   Mix m=ground.cover(x,y);if(m.built>.6f||m.water>.6f)continue;
   int kind=kindAt(x,y);
   if(h<3){add(x,y,c*.9f,h/1.5f,firstShrub+int(r()*SHRUBS),leafColor(x,y,2.1f),.05f);}
   else if(kind==0)add(x,y,max(.8f,min(c,h*.2f))/2.6f,h/18,firstTree+int(r()*CONIFERS),needleColor(x,y,2.3f)*V{.88f,.96f,1.f},.1f);
   else add(x,y,max(1.2f,c*1.15f)/4,h/14,firstBroad+int(r()*BROAD),leafColor(x,y,2.4f),.1f);
   kept++;
 }
 // Young and hidden trees between the crowns that the map tells apart.
 if(n){float reach=num("mapped",0);
   for(float y=-reach;y<reach;y+=4.5f)for(float x=-reach;x<reach;x+=4.5f){
     float a=x+4.5f*r(),b=y+4.5f*r(),u=r(),v=r();if(hypot(a,b)<num("clearing",4)+3)continue;
     float h=ground.canopy(a,b)*(.35f+.5f*v);if(h<1.5f||u>.6f||ground.cover(a,b).forest<.5f)continue;
     int kind=kindAt(a,b);add(a,b,h*(kind?.30f:.18f)/(kind?4:2.6f),h/(kind?14:18),kind?firstBroad+int(r()*BROAD):firstTree+int(r()*CONIFERS),(kind?leafColor(a,b,2.f):needleColor(a,b,2.f)),.1f);
   }}
 // Beyond the 1 m map, forest pixels are filled with trees of the usual size.
 float inner=n>=0?num("mapped",0):0,outer=num("forest_reach",4500),typical=num("tree_height",16);
 for(float y=-outer;y<outer;y+=7)for(float x=-outer;x<outer;x+=7){
   float a=x+6.5f*r(),b=y+6.5f*r(),q=max(abs(a),abs(b));if(q<inner||hypot(a,b)>outer)continue;
   Mix m=ground.cover(a,b);if(m.forest<.5f)continue;
   float h=typical*(.65f+.6f*r());int kind=kindAt(a,b);float sink=num("bare_earth",0)>0&&q<4900?.1f:.55f*h;
   add(a,b,h*(kind?.32f:.17f)*(.8f+.4f*r())/(kind?4:2.6f),h/(kind?14:18),kind?firstBroad+int(r()*BROAD):firstTree+int(r()*CONIFERS),(kind?leafColor(a,b,2.2f):needleColor(a,b,2.2f)),sink);
 }
 int trees=forest.copies.size();
 auto ring=[&](float from,float to,float cell,auto f){
   for(float y=-to;y<to;y+=cell)for(float x=-to;x<to;x+=cell){float a=x+cell*r(),b=y+cell*r(),q=hypot(a,b);if(q<from||q>=to)continue;f(a,b,q);}};
 // Shrubs.
 ring(1.5f,260,2.1f,[&](float x,float y,float){
   Mix m=ground.cover(x,y);float p=(.55f*m.shrub+.06f*m.wet+.035f*m.forest+.012f*m.grass)*(.5f+noise.fractal(x*.05,y*.05,3));
   if(ground.winter>0)p*=.5f; // Low ones are buried.
   if(redTurf||r()>p||(ground.winter<=0&&ground.snowy(ground.color(x,y))>.4f))return;
   float h=.3f+1.1f*sq(r())+.3f*m.shrub,w=h*(.6f+.5f*r());if(hypot(x,y)<w+1.2f)return;
   add(x,y,w,h/1.5f,firstShrub+int(r()*SHRUBS),leafColor(x,y,1.9f),.03f);});
 int shrubs=forest.copies.size()-trees;
 // Grass, thinned out and enlarged with distance.

 float edges[]={0,7,16,36,80,170},cells[]={.11f,.19f,.38f,.8f,1.7f};
 if(lushness>0)for(int k=0;k<5;k++)ring(max(.35f,edges[k]),edges[k+1],cells[k],[&](float x,float y,float){
   Mix m=ground.cover(x,y);V c=ground.color(x,y);float green=(c.y-c.x)/max(.01f,c.y+c.x);
   float p=.95f*(m.grass+m.wet)+.9f*m.crop+.35f*m.shrub+.55f*m.moss+.45f*m.forest+(.05f*m.bare+.6f*m.built)*step(-.02f,.05f,green);
   p*=lushness*(1-max(ground.snowy(c),ground.winter))*(redTurf?1.f:step(-.20f,.02f,green+.02f))*(1-ground.snowfall);
   p*=sat(.95f+1.1f*noise.fractal(x*.5,y*.5,3)+.6f*noise.fractal(x*.05+4,y*.05,2));
   V nn=ground.normal(x,y,.5f);p*=step(.60f,.80f,nn.z);
   if(r()>p)return;
   if(redTurf&&m.water>.05f)return;
   float h=tallGrass*(m.moss>.5f?.35f:m.forest>.5f?.7f:1.f)*(.55f+.6f*r()+.5f*max(0.f,noise(x*.3,y*.3))),wide=max(1.f,cells[k]/.13f)*(.8f+.5f*r());
   if(redTurf)h*=.55f+.77f*sat(.45f+.83f*noise.fractal(x*.29f,y*.29f,3));
   V tint=leafColor(x,y,1.75f);float dead=r();if(dead<.22f)tint=mix(tint,(redTurf?V{1.95f,.55f,.26f}:V{1.25f,1.0f,.55f})*luma(tint)*1.35f,.8f);
   add(x,y,wide,h/.3f,ROCKS+int(r()*TUFTS),tint);});
 // Dry stalks that still stand out of the snow.
 if(ground.winter>0)ring(1.8f,70,.55f,[&](float x,float y,float){
   Mix m=ground.cover(x,y);float p=.55f*(m.grass+m.shrub+m.wet+.5f*m.forest)*sat(-.25f+2.2f*noise.fractal(x*.16f+40,y*.16f,3));if(m.water>.4f||r()>p)return;
   float h=.10f+.28f*sq(r());add(x,y,.5f+.6f*r(),h/.3f,ROCKS+2+int(r()*(TUFTS-2)),mix(V{.26f,.19f,.10f},V{.13f,.095f,.06f},r()),.02f);});
 // Desert scrub: grey-green cushions of sagebrush and its like, denser where water runs together, with dry bunch grass between.
 if(float scrub=playa>.5f?0:num("scrub",0);scrub>0){
   int first=forest.meshes.size();for(int i=0;i<SCRUB;i++)forest.meshes.push_back(plants::sage(scramble(seed,600+i)));
   double az=num("az",0)*PI/180,half=min(double(PI),num("hfov",60)*PI/360*1.15+.15);
   const V kinds[]={{.150f,.150f,.105f},{.110f,.118f,.068f},{.185f,.165f,.100f},{.090f,.092f,.060f}};
   float to[]={0,90,420,1300,3200},cell[]={1.5f,1.9f,3.0f,5.2f},least[]={.12f,.30f,.45f,.6f};
   for(int k=0;k<4;k++)ring(max(2.2f,to[k]),to[k+1],cell[k],[&](float x,float y,float q){
     if(q>30&&abs(remainder(atan2(x,y)-az,2*PI))>half)return;
     Mix m=ground.cover(x,y);float open=m.bare+.7f*m.shrub+.3f*m.grass;if(open<.3f||m.water>.3f)return;
     float patch=noise.fractal(x*.012f+7,y*.012f,4,.6f),fine=noise.fractal(x*.11f,y*.11f+3,2),e=6,hollow=(ground.height(x+e,y)+ground.height(x-e,y)+ground.height(x,y+e)+ground.height(x,y-e))/4-ground.height(x,y);
     float p=scrub*open*sat(.35f+1.5f*patch+.5f*fine+1.2f*hollow)*sq(cell[k])*.16f;V nn=ground.normal(x,y,3);p*=step(.70f,.88f,nn.z);if(r()>p)return;
     float s=least[k]+(k?.45f:.55f)*pow(r(),2.2f);int kind=sat(.5f+.9f*noise(x*.006f,y*.006f+20))*2.2f+1.6f*r();
     V c=kinds[min(3,kind)]*(.75f+.5f*r());c=mix(c,ground.color(x,y)*.8f,.12f);add(x,y,s*(1.15f+.5f*r()),s*(1.0f+.5f*r()),first+int(r()*SCRUB),c,.03f*s);});
   if(lushness>0)ring(1.6f,60,.9f,[&](float x,float y,float){
     Mix m=ground.cover(x,y);float p=scrub*(m.bare+.4f*m.shrub)*sat(.1f+1.3f*noise.fractal(x*.06f+30,y*.06f,3))*.35f;if(r()>p||ground.normal(x,y,.5f).z<.75f)return;
     float h=.12f+.22f*r();add(x,y,.8f+.7f*r(),h/.3f,ROCKS+int(r()*TUFTS),mix(V{.30f,.235f,.125f},V{.17f,.155f,.085f},r())*(.8f+.4f*r()));});
 }
 int tufts=forest.copies.size()-trees-shrubs;
 if(playa>.5f)stones=0;
 // Stones by size class. Counts fall steeply with size.
 float size[]={1.7f,.7f,.3f,.12f,.05f},grid[]={11,3.9f,1.35f,.46f,.17f},to[]={420,170,60,22,7.5f};
 if(stones>0)for(int k=0;k<5;k++)ring(size[k]*1.2f+.4f,to[k],grid[k],[&](float x,float y,float){
   Mix m=ground.cover(x,y);bool boulder=m.water>.4f&&!reach.section.empty()&&size[k]>.4f&&reach.at(y).froude>.64f;
   if(m.water>.4f&&!boulder)return;V c=ground.color(x,y);float snow=max({ground.snowy(c),ground.snowfall*.8f,ground.winter*step(.2f,.4f,luma(c))});
   V nn=ground.normal(x,y,3);float slope=sqrt(1-nn.z*nn.z)/max(.1f,nn.z);
   float cluster=sat(.35f+1.3f*noise.fractal(x*.07+3,y*.07,3));
   if(bed_share>0&&size[k]<1.f&&!boulder)return; // The bed of real shapes has these.
   float p=stones*cluster*((m.bare+.5f*m.moss)*(.10f+.8f*step(.08f,.5f,slope))+(m.grass+m.shrub+m.forest)*(.03f+.22f*step(.2f,.7f,slope)))*(1-.93f*snow);
   if(boulder)p=.52f+.42f*cluster;
   if(r()>p)return;
   float s=size[k]*(.55f+.9f*sq(r()));V a=c*(1.05f+.35f*(r()-.5f));if(snow>.5f)a=V{.20f,.19f,.18f};if(boulder)s*=1.6f;
   a=mix(a,V{1,.98f,.95f}*luma(a),.45f*(m.bare>.5f?.4f:1.f));if(m.bare<.5f)a=mix(a,V{.12f,.115f,.105f},.7f);
   add(x,y,s,s*(.8f+.4f*r()),int(r()*ROCKS),boulder?V{.034f,.036f,.039f}:a,.10f*s);});
 int rocks=forest.copies.size()-trees-shrubs-tufts;
 // Library models, already in meters.
 int tri=num("triangles",0);
 if(tri){
   auto raw=load<float>("mesh",size_t(tri)*15);map<pair<float,float>,int> at;
   for(int i=0;i<tri;i++){float *q=&raw[size_t(i)*15];auto key=make_pair(q[13],q[14]);
     if(!at.count(key)){at[key]=forest.meshes.size();forest.meshes.push_back({});}
     auto &m=forest.meshes[at[key]];V o{q[13],q[14],0},a=V{q[0],q[1],q[2]}-o,b=V{q[3],q[4],q[5]}-o,c=V{q[6],q[7],q[8]}-o;
     m.tri.push_back({a,b-a,c-a,{q[9],q[10],q[11]},{},1,0,q[12]});}
   for(auto &k:at){forest.meshes[k.second].finish();forest.copies.push_back({{k.first.first,k.first.second,ground.height(k.first.first,k.first.second)},{1,1,1},1,0,1,1,k.second});}
 }
 forest.finish();
 printf("trees %d\nmapped_trees %d\nshrubs %d\ntufts %d\nrocks %d\n",trees,kept,shrubs,tufts,rocks);
}
// Black woods. Cover and tree heights come from the borrowed place, species are invented.
void plantAlien(){
 Rng r{scramble(seed,5)};auto fresh=[&](int k,int i,int j){r.s=scramble(scramble(seed+k*7919u,uint32_t(i)*73856093u),uint32_t(j)*19349663u);}; // Every spot has its own dice, so a preview grows the same plants as a final.
 constexpr int TREE=4,LANTERN=4,FERN=5,ROSE=4,TURF=4,CUSHION=4,LITTER=4;
 vector<function<bvh::Mesh()>> make;int first[9]={};auto kind=[&](int k,int n,auto f){first[k]=make.size();for(int i=0;i<n;i++)make.push_back([=]{return f(scramble(seed,1000*k+i));});};
 kind(0,TREE,[](uint32_t s){return flora::parasol(s);});kind(1,TREE,[](uint32_t s){return flora::plume(s);});kind(2,FERN,[](uint32_t s){return flora::fern(s);});kind(3,ROSE,[](uint32_t s){return flora::rosette(s);});
 kind(4,TURF,[](uint32_t s){return flora::turf(s,70);});kind(5,CUSHION,[](uint32_t s){return flora::cushion(s);});kind(6,LITTER,[](uint32_t s){return flora::litter(s);});kind(7,LANTERN,[](uint32_t s){return flora::lantern(s);});
 forest.meshes.resize(make.size());
 #pragma omp parallel for schedule(dynamic,1)
 for(size_t i=0;i<make.size();i++)forest.meshes[i]=make[i]();
 const int many[]={TREE,TREE,FERN,ROSE,TURF,CUSHION,LITTER,LANTERN};float clear=num("clearing",4);double az=num("az",0)*PI/180,half=min(double(PI),num("hfov",60)*PI/360*1.2+.25);
 auto add=[&](float x,float y,int k,float wide,float tall,bool follow,float sink){if(!grows(x,y))return;
   float a=6.2832f*r(),tone=.65f+.8f*r();V c=alien.color*tone;float w=r();c=c*V{1+.35f*(w-.5f),1,1-.25f*(w-.5f)};if(r()<.07f)c=mix(c,V{.060f,.018f,.016f},.8f); // Young growth, not black yet.
   float z=ground.height(x,y);if(hypot(x,y)>20&&!ground.rest(x,y,z))return; // Not in the air before a broken wall.
   bvh::Copy q{{x,y,z-sink},c,cos(a),sin(a),wide,tall,first[k]+int(r()*many[k])};
   if(follow){V n=ground.normal(x,y,.18f*wide);q.gx=clamp(-n.x/max(.3f,n.z),-1.f,1.f);q.gy=clamp(-n.y/max(.3f,n.z),-1.f,1.f);}
   forest.copies.push_back(q);};
 {auto &q=conf["chosen"];const float usual[]={9,7,.8f,.42f,.3f,.1f,1,.75f};for(size_t i=0;i+3<q.size();i+=4){int k=q[i];float s=q[i+3]/usual[k];add(q[i+1],q[i+2],k,s,s,k>2,k<2?.06f*s:.01f);}} // Plants that the scene puts in a place.
 auto patch=[&](float x,float y){return noise.fractal(x*.012f+5,y*.012f,3);};
 auto tree=[&](float x,float y,float h){int k=patch(x,y)+.35f*(r()-.5f)>-.02f?0:1;float w=.85f+.3f*r();
   if(k==0)add(x,y,0,h/9*w*(h<5?1.15f:1.f),h/9,false,.05f);else add(x,y,1,mix(1.f,h/7,.6f)*w*.9f,h/7,false,.05f);};
 // How much of the ground lives: from the color and cover of the borrowed place.
 auto alive=[&](float x,float y){Mix m=ground.cover(x,y);if(m.water>.4f)return 0.f;V nn=ground.normal(x,y,.7f);float dark=step(.10f,.035f,luma(ground.color(x,y)));return sat(.12f+m.grass*.7f+m.shrub*.8f+.75f*m.forest+m.wet+m.crop)*mix(.25f,1.f,dark)*step(.45f,.72f,nn.z);};
 int n=num("singles",0),kept=0;vector<float> t;if(n)t=load<float>("singles",size_t(n)*4);
 for(int i=0;i<n;i++){fresh(1,i,0);float x=t[i*4],y=t[i*4+1],h=t[i*4+2]*(.85f+.35f*r());if(hypot(x,y)<h*.55f+clear||h<2.2f)continue;Mix m=ground.cover(x,y);if(m.water>.6f||m.built>.6f)continue;tree(x,y,min(h,15.f));kept++;}
 float inner=n?num("mapped",0):0,outer=num("forest_reach",4500),typical=num("tree_height",10);
 for(float y=-outer;y<outer;y+=8)for(float x=-outer;x<outer;x+=8){fresh(2,x/4,y/4);float a=x+7.5f*r(),b=y+7.5f*r(),q=max(abs(a),abs(b));if(q<inner||hypot(a,b)>outer||remainder(atan2(a,b)-az,2*PI)>half||remainder(atan2(a,b)-az,2*PI)<-half)continue;
   V nn=ground.normal(a,b,8);if(nn.z<.50f)continue;if(ground.cover(a,b).forest>.5f)tree(a,b,typical*(.55f+.75f*r()));else if(r()<.5f*alive(a,b)*sat(.4f+2*patch(a*2,b*2)))tree(a,b,typical*(.25f+.4f*r()));}
 int trees=forest.copies.size();
 int turn=9;auto ring=[&](float from,float to,float cell,auto f){
   turn++;int most=ceil(to/cell);for(int j=-most;j<most;j++)for(int i=-most;i<most;i++){fresh(turn,i,j);float x=i*cell,y=j*cell,a=x+cell*r(),b=y+cell*r(),q=hypot(a,b);if(q<from||q>=to)continue;if(q>12&&abs(remainder(atan2(a,b)-az,2*PI))>half)continue;f(a,b,q);}};
 float lush=num("grass",1);
 ring(1.7f,300,1.9f,[&](float x,float y,float q){float p=lush*alive(x,y)*(.55f+1.1f*noise.fractal(x*.09f,y*.09f,3));if(r()>p*(q<45?.95f:.55f))return;float s=.55f+.75f*r();if(q<1.2f+s)return;add(x,y,2,s,s*(.8f+.4f*r()),false,.02f);});
 ring(1.5f,110,1.15f,[&](float x,float y,float q){float p=lush*(q<40?2.6f:1.f)*(.05f+.30f*alive(x,y))*sat(.15f+1.6f*noise.fractal(x*.16f+7,y*.16f,3));if(r()>p)return;float s=.45f+.95f*sq(r());if(q<1+.6f*s)return;add(x,y,3,s,s*(.85f+.3f*r()),true,.02f);});
 ring(170,3400,6.5f,[&](float x,float y,float q){V nn=ground.normal(x,y,6);Mix m=ground.cover(x,y);if(nn.z<.60f||m.water>.4f)return;float cut=ground.cut?ground.cut(x,y,-nn.x/nn.z,-nn.y/nn.z,1.5f):0,p=lush*sat(.34f-.22f*cut+1.5f*noise.fractal(x*.024f+9,y*.024f,4)+.4f*noise.fractal(x*.004f,y*.004f+2,2))*step(.60f,.80f,nn.z);if(r()>p)return;
   float h=1.1f+2.6f*sq(r());if(r()<.55f)add(x,y,0,h/9*1.5f,h/9,false,.1f*h);else if(q<800)add(x,y,2,h*1.1f,h*.9f,false,.1f);else add(x,y,1,h/7*1.4f,h/7,false,.1f);}); // Scrub on far slopes.
 int shrubs=forest.copies.size()-trees;
 float edges[]={.9f,8,18,40,90,190},cells[]={.13f,.24f,.48f,.95f,1.9f};
 for(int k=0;k<5;k++)ring(edges[k],edges[k+1],cells[k],[&](float x,float y,float){
   float p=.55f*lush*alive(x,y)*sat(.18f+1.6f*noise.fractal(x*.45f+2,y*.45f,3)+.5f*noise.fractal(x*.06f,y*.06f+4,2));if(r()>p)return;float s=.55f+.9f*r()*(1+noise(x*.3f,y*.3f));add(x,y,4,max(1.f,cells[k]/.17f)*(.8f+.5f*r()),s,true,.005f);});
 ring(.8f,26,.42f,[&](float x,float y,float){float p=(.45f+.75f*alive(x,y))*sat(.36f+1.8f*noise.fractal(x*.35f+11,y*.35f,3));if(r()>p)return;float s=.45f+.8f*r();add(x,y,5,s,s*(.7f+.6f*r()),true,.004f);});
 ring(.7f,15,.40f,[&](float x,float y,float){if(r()>(.45f+alive(x,y))*(.75f+.9f*noise.fractal(x*.5f+1,y*.5f,2)))return;add(x,y,6,.8f+.5f*r(),1,true,0);});
 ring(1.4f,34,.85f,[&](float x,float y,float q){float p=lush*.42f*alive(x,y)*sat(.02f+2.2f*noise.fractal(x*.21f+3,y*.21f,3));if(r()>p)return;float s=.6f+.6f*r();if(q<1.2f+.4f*s)return;add(x,y,7,s,s,true,.01f);});
 int tufts=forest.copies.size()-trees-shrubs;forest.finish();
 printf("trees %d\nmapped_trees %d\nshrubs %d\ntufts %d\n",trees,kept,shrubs,tufts);
}
int main(int argc,char**argv){
 if(argc!=3)return 1;
 string line;while(getline(cin,line)){istringstream s(line);string k;double v;if(!(s>>k))continue;auto &q=conf[k];while(s>>v)q.push_back(v);}
 if(chdir(argv[1]))return 2;
 redTurf=num("red_turf",0)>0;ground.alignedCover=redTurf;
 if(int count=num("sections",0)){
   reach.start=num("origin",0);reach.spacing=num("interval",1);
   reach.section=load<Reach::Row>("sections",count);
 }
 W=num("width",640);H=num("height",512);spp=num("spp",4);seed=num("seed",84);
 float az=num("az",0)*PI/180,el=num("el",0)*PI/180;px=2*tan(num("hfov",60)*PI/360)/W;
 noise.make(scramble(seed,1));
 ground.noise=&noise;ground.R=num("radius",7400000);ground.rough=num("roughness",1);ground.snowfall=num("snowfall",0);ground.fine=num("spacing",30);ground.stone.massive=num("massive",0);
 for(int k=0;k<int(num("levels",0));k++){
   land::Data d;d.n=num("n",1025);d.step=conf["steps"][k];size_t c=size_t(d.n)*d.n;string id=to_string(k);
   d.z=load<float>("z"+id,c);d.rgb=load<float>("rgb"+id,c*3);d.cover=load<uint8_t>("cover"+id,c);d.trees=load<uint8_t>("trees"+id,c);ground.data.push_back(move(d));
 }
 ground.crumble=num("crumble",0);
 if(float rills=num("rills",0);rills>0)ground.cut=[rills](float x,float y,float sx,float sy,float cell){return rills*soil::gullies(x,y,sx,sy,cell,scramble(seed,41));};
 ground.winter=num("winter",0);ground.frozen=num("frozen",0)>0;burden=num("snow_load",0);treeReach=num("forest_reach",4500);
 if(ground.winter>0){float w=num("wind_from",270)*PI/180;auto &f=ground.drifts;f.noise=&noise;f.blow={-sin(w),-cos(w),0};f.wind=num("wind",4);f.depth=clamp(num("snow_depth",.5),.15,1.);
   if(int n=num("singles",0)){auto t=load<float>("singles",size_t(n)*4);Rng r{scramble(seed,51)};for(int i=0;i<n;i++)if(hypot(t[i*4],t[i*4+1])<160&&t[i*4+2]>3)f.wells.push_back({t[i*4],t[i*4+1],clamp(t[i*4+3]*.55f,.5f,1.6f),.35f+.4f*r()});f.sort();}}
 if(num("surf",0)>0){
   auto &q=ground.shore;q.noise=&noise;q.seed=scramble(seed,61);q.period=num("surf_period",9);q.time=num("surf_time",0);q.beach=vec("surf_sand",{.26f,.215f,.17f});q.land=[](float x,float y){return ground.raw(x,y);};
   for(auto &d:ground.data)if(d.step<=10)q.add(d.n,d.step,d.z);
   q.height=num("surf",0);if(!q.on())printf("surf_missing 1\n");
 }
 if(!reach.section.empty()&&reach.spacing<1)
   ground.waveHeight=[](float x,float y,float cell){return reach.displacement(x,y,cell);};
 ground.bake(num("cell",.012),num("grid",1025));
 far_=ground.reach;
 float base=ground.height(0,0);eye={0,0,base+float(num("eye",1.6))};
 for(size_t i=0;i+3<conf["sources"].size();i+=4){auto &q=conf["sources"];sources.push_back({V{float(q[i]),float(q[i+1]),float(q[i+2])}.unit(),float(q[i+3])});}
 air::Setup a;a.aod=num("aod",.1);a.angstrom=num("angstrom",1.3);a.ozone=num("ozone",300);a.pressure=num("pressure",1);a.absorb=num("absorb",.06);
 a.star=num("star",0);a.disk=max(.004,2*num("sun_size",.00465));
 a.blue=num("blue_absorb",0);a.haze=num("haze_height",1500);a.ground=max(0.f,base);a.radius=num("air_radius",ground.R);a.soil=vec("soil",{.12f,.13f,.10f});a.g=num("asymmetry",.76);
 atmosphere.init(a);
 wind=num("wind",4);{float w=num("wind_from",270)*PI/180;blow={-sin(w),-cos(w),0};}glassy=num("fetch",1);makeWaves();
 sunDir=vec("sun_dir");sunUp=num("sun_up",0)>0;sunSize=num("sun_size",.00465);sunSquash=num("sun_squash",1);airglow=vec("airglow");
 if(num("moon",0)>0){
   moon.on=true;moon.dir=vec("moon_dir").unit();moon.light=vec("moon_light").unit();moon.pole=vec("moon_pole");moon.prime=vec("moon_prime");moon.size=num("moon_size",.0045);moon.squash=num("moon_squash",1);
   moon.ninety=moon.pole.cross(moon.prime);moon.w=num("moon_w",0);moon.h=num("moon_h",0);if(moon.w)moon.map=load<float>("moon",size_t(moon.w)*moon.h*3);
 }
 if(int n=num("stars",0)){
   auto raw=load<float>("stars",size_t(n)*6);for(int i=0;i<n;i++){float *q=&raw[size_t(i)*6];stars.push_back({{q[0],q[1],q[2]},{q[3],q[4],q[5]}});}
   glow.w=num("glow_w",0);glow.h=num("glow_h",0);glow.x=vec("glow_x");glow.y=vec("glow_y");glow.z=vec("glow_z");
   if(glow.w){auto raw=load<float>("glow",size_t(glow.w)*glow.h*3);for(size_t i=0;i<raw.size();i+=3)glow.a.push_back({raw[i],raw[i+1],raw[i+2]});}
 }
  distant.load("distant");before.load("close");
 alien.on=num("flora",0)>0;alien.color=vec("flora_color");alien.glow=vec("flora_glow");alien.litter=vec("flora_litter");alien.gloss=num("flora_gloss",0);
 {auto &q=conf["globes"];for(size_t i=0;i+11<q.size();i+=12)globes.push_back({V{float(q[i]),float(q[i+1]),float(q[i+2])}.unit(),V{float(q[i+3]),float(q[i+4]),float(q[i+5])}.unit(),{float(q[i+6]),float(q[i+7]),float(q[i+8])},float(q[i+9]),float(q[i+10]),q[i+11]>0});}
 if(!globes.empty()){globeLight=vec("globe_light").unit();ownMoon=num("own_moon",0);chartW=num("chart_w",0);chartH=num("chart_h",0);if(chartW)chart=load<float>("chart",size_t(chartW)*chartH*3);}
 starPower=num("star_power",1);
 if(num("edge_radius",0)>0){
   edge.make(num("edge_radius",0),num("edge_scale",25),num("edge_bar",.5),num("edge_haze",1),sunSize);
   // The rim as a lamp: its light summed around the disk.
   const Globe &g=*find_if(globes.begin(),globes.end(),[](auto &a){return a.gas;});V a,b,all{},mid{};basis(g.dir,a,b);const int n=2880,m=60;float most=g.size*(1+edge.top/edge.R)*1.001f,least=g.size*(1-g.squash)*.998f;
   for(int i=0;i<n;i++){float p=2*PI*(i+.5f)/n;V side=a*cos(p)+b*sin(p),up;
     float lo=least,hi=most;for(int k=0;k<24;k++){float r=.5f*(lo+hi);(above((g.dir*cos(r)+side*sin(r)).unit(),up)<0?lo:hi)=r;} // Where the clouds end in this direction.
     float wide=g.size*edge.top/edge.R;for(int j=0;j<m;j++){float r=hi+wide*(j+.5f)/m;V d=(g.dir*cos(r)+side*sin(r)).unit();double h=above(d,up);V c=edge.light(h,asin(clamp(globeLight.dot(up),-1.f,1.f)),d.dot(globeLight))*(wide/m*sin(r)*2*PI/n);all+=c;mid+=d*luma(c);}}
   all=all*(starPower/PI);float power=luma(all);printf("rim_light %.6g\n",power);if(power>1e-8f)sources.push_back({mid.unit(),power,.03f,all*(1/power)});
 }
 if(num("shine",0)>0&&!globes.empty()){ // By night the lit planet is the lamp. Its light is the sum over its disk.
   const Globe &g=*max_element(globes.begin(),globes.end(),[](auto &a,auto &b){return a.size<b.size;});V a,b,all{},mid{};basis(g.dir,a,b);const int n=160;
   for(int j=0;j<n;j++)for(int i=0;i<n;i++){float u=((i+.5f)/n*2-1)*g.size*1.02f,v=((j+.5f)/n*2-1)*g.size*1.02f;V d=(g.dir+a*u+b*v).unit(),c;if(!globe(d,c))continue;all+=c;mid+=d*luma(c);}
   all=all*(sq(2*1.02f*g.size/n)/PI*starPower);float power=luma(all);
   if(power>1e-7f){sources.push_back({mid.unit(),power,g.size*.8f,all*(1/power)});shine=true;printf("planet_light %.6g\n",power);}
 }
 { // The bed of a dried lake: bare, pale and as flat as water left it. Nothing rolls there and nothing grows.
   double z=0,x=0,y=0,xx=0;vector<V> at;for(int k=0;k<120;k++){float a=k*2.399963f,q=60*sqrt(float(k)+.5f);V v{q*cos(a),q*sin(a),0};v.z=ground.height(v.x,v.y);at.push_back(v);z+=v.z/120;xx+=.5*(v.x*v.x+v.y*v.y);}
   for(auto &v:at)x+=v.x*(v.z-z),y+=v.y*(v.z-z);
   double rough=0;for(auto &v:at)rough+=sq(v.z-z-v.x*x/xx-v.y*y/xx)/120;int bare=0;float light=0;for(auto &v:at){auto m=ground.cover(v.x,v.y);bare+=m.bare>.8f;light+=luma(ground.color(v.x,v.y))/120;}
   float fall=hypot(x/xx,y/xx);playa=step(.9f,.4f,float(sqrt(rough)))*step(.004f,.002f,fall)*step(.85f,.97f,bare/120.f)*step(.20f,.30f,light);printf("dry_lake %.2f\n",playa);
 }
 if(alien.on)plantAlien();else plant();
 bed.lay(ground,scramble(seed,31),px,playa>.5f?0:num("stone_share",0),az,atan(.5*W*px));printf("stones %d\n",int(bed.field.stones.size()));
 // Clouds: base and thickness in m above sea level.
 deck.R=ground.R;deck.src=sources;deck.a=&atmosphere;deck.pixel=px;deck.wind=blow;deck.speed=wind;damp.sky=&deck;damp.blow=blow;
 deck.read(conf["clouds"]);deck.open("grown");
 {auto &q=conf["fog"];if(q.size()==4)damp.fog={float(q[0]),float(q[1]),float(q[2]),float(q[3])};}
 for(int k=0;k<weather::Dome::w*weather::Dome::h;k++)scattered+=space(weather::Dome::dir(k%weather::Dome::w,k/weather::Dome::w),false)*(.5f*(2*(k/weather::Dome::w)+1)/float(sq(weather::Dome::h))/weather::Dome::w);
 if(auto &q=conf["lightning"];q.size()>=5)heaven.strike=[&]{heaven.storm.make(deck,int(q[0]),float(q[1]),{float(q[2]),float(q[3]),0},{float(sin(az)),float(cos(az)),0},scramble(seed,71),[](float x,float y){return ground.height(x,y);},float(q[4]),q.size()>5?float(q[5]):0,eye.z);};
 V level;
 heaven.make(atmosphere,deck,damp,noise,scramble(uint32_t(num("cloud_seed",seed)),9),eye,sources,a.soil,[](V d){return space(d,false);},scattered);
 const bool weather=heaven.weather,falling=heaven.falling;const float gloom=heaven.gloom;
 level=dome.on({0,0,1});float cap=5*level.top();for(auto &s:sources)cap+=5*atmosphere.beam(eye.z,s.dir,s.power).top();
 if((jet.speed=num("jet_speed",0))>0){
   jet.base=vec("vent");jet.wind=blow*wind;jet.g=num("gravity",9.81);
   jet.skyLight=level;jet.light=sunDir;
   float shadow=weather?deck.shade(jet.base+V{0,0,9},0):0;
   jet.beam=atmosphere.beam(jet.base.z+9,sunDir,sources[0].power)*exp(-shadow);
 }
 // Frame.
 V F{sin(az)*cos(el),cos(az)*cos(el),sin(el)},right{cos(az),-sin(az),0},up=right.cross(F);
 auto aim=[&](float x,float y){return (F+right*((x-.5f*W)*px)+up*((.5f*H-y)*px)).unit();};
 heaven.frame(atmosphere,eye,sources,W,H,aim);
 vector<float> out(size_t(W)*H*3);int cut[4]={0,0,W,H};if(conf["crop"].size()==4)for(int k=0;k<4;k++)cut[k]=conf["crop"][k]; // Only a part of the frame, to check details at full size.
 // Optional low-sample reconstruction. Keep sky and water separate, and
 // measure Monte Carlo uncertainty from the actual rays in each pixel.
 struct Guide {float logDist=0,wet=0,land=0,second=0;};
 vector<Guide> guide(num("reconstruct",0)>0?size_t(W)*H:0);
 long long solid=0,wet=0,leafy=0,moonSeen=0,moonAll=0,sunSeen=0;double cloudy=0;float nearest=1e9;
 #pragma omp parallel for schedule(dynamic,2) reduction(+:solid,wet,leafy,moonSeen,moonAll,sunSeen,cloudy) reduction(min:nearest)
 for(int j=cut[1];j<cut[3];j++)for(int i=cut[0];i<cut[2];i++){
   Guide g;V sum{};Rng r{scramble(j*W+i,seed)};float jx=r(),jy=r();
   clouds::Result open,behind,thin;float thinAt=-1;bool haveOpen=false,haveBehind=false;float behindAt=0;vector<float> tau(sources.size(),-1);
   for(int q=0;q<spp;q++){
     if(q%max(1,spp/4)==0)haveOpen=haveBehind=false,thinAt=-1; // Clouds: four rays per pixel are enough.
     float u=jx+q*.7548776662f,v=jy+q*.5698402910f;u-=floor(u);v-=floor(v);
     V d=aim(i+u,j+v);Seen s;bool hit=look(eye,d,far_,s,true);V L,T,c;
     float t=hit?s.t:1e7f;veil.find(i+u,j+v,t,L,T);
     const clouds::Result *cloud=nullptr;
     if(!deck.layers.empty()){
       if(!hit){if(!haveOpen){open=deck.march(eye,d,1e9,r(),2);haveOpen=true;}cloud=&open;}
       else if(s.t>1500){if(!haveBehind||abs(s.t-behindAt)>.2f*behindAt){behind=deck.march(eye,d,s.t,r(),1);haveBehind=true;behindAt=s.t;}cloud=&behind;}
     }
     if(hit){
       solid++;wet+=s.water;leafy+=s.kind==1;nearest=min(nearest,s.t);
       V p=eye+d*s.t;
       for(size_t k=0;k<sources.size();k++)if(tau[k]<0)tau[k]=weather?deck.shade(p,k)+(falling?damp.toward(p,sources[k].dir):0):0;
       c=L*gloom+T*shade(eye,d,s,r,tau,true);
       if(heaven.storm.any()&&!s.water)c+=T*s.albedo*heaven.storm.on(p+s.normal*shadowBias(s.t),s.normal,r,[&](V to,float away){V from=p+s.normal*shadowBias(s.t);float near=min(away,60.f);return ground.find(from,to,min(away,9000.f),.3f)<=0&&forest.hit(from,to,near).copy<0;});
     }else c=L+T*space(d,true)+scattered*(V{1,1,1}-T);
     if(!hit&&sunUp&&d.dot(sunDir)>cos(sunSize)&&(!cloud||cloud->through>.02f))sunSeen++;
     if(moon.on&&d.dot(moon.dir)>cos(moon.size)){moonAll++;moonSeen+=!hit;}
     float shady=hit?gloom:1; // Air in front of clouds is dimmed as far as the cloud hides the open sky.
     if(cloud&&cloud->through<.9999f){
       V l,k;veil.find(i+u,j+v,cloud->far,l,k);V rest=c-l*shady;if(!hit)shady=mix(gloom,1.f,cloud->through);l=l*shady;rest={max(0.f,rest.x),max(0.f,rest.y),max(0.f,rest.z)};
       c=l+k*cloud->light+rest*cloud->through;if(!hit)cloudy+=1-cloud->through;
     }
     if(falling){
       float end=hit?s.t:1e9f;if(thinAt<0||abs(end-thinAt)>.12f*thinAt){thin=damp.march(eye,d,end,r());thinAt=end;}
       if(thin.through<.9999f){V l,k;veil.find(i+u,j+v,thin.far,l,k);V rest=c-l*shady;l=l*mix(gloom,shady,thin.through);rest={max(0.f,rest.x),max(0.f,rest.y),max(0.f,rest.z)};c=l+k*thin.light+rest*thin.through;}
     }
     if(jet.speed>0)c=jet.scatter(eye,d,t,c,r());
     // Keep single sparkles from burning holes. The solar disk itself may be as bright as it is.
     if(hit){float m=c.top(),most=alien.on&&s.water?60*cap:cap;if(m>most)c=c*(most/m);} // Glitter on water is made of such sparkles, so there they stay.
     if(!guide.empty()){
       if(hit){g.land++;g.logDist+=log(max(.1f,t));g.wet+=s.water;}
       g.second+=sq(luma(c));
     }
     sum+=c;
   }
   sum=sum*(1.f/spp);
   if(!guide.empty()){
     g.logDist/=max(1.f,g.land);g.land/=spp;g.wet/=spp;
     g.second=spp>1?max(0.f,g.second/spp-sq(luma(sum)))/(spp-1):.10f*sq(luma(sum));
     guide[size_t(j)*W+i]=g;
   }
   size_t k=(size_t(j)*W+i)*3;out[k]=sum.x;out[k+1]=sum.y;out[k+2]=sum.z;
 }
 if(!guide.empty()){
   auto src=out;
   #pragma omp parallel for schedule(static)
   for(int j=0;j<H;j++)for(int i=0;i<W;i++){
     size_t k=size_t(j)*W+i;auto a=guide[k];if(a.land<.95f)continue;
     V mean{};float second=0,uncertainty=0,total=0;
     int radius=a.wet>.5f&&a.logDist>4.5f?3:2;
     for(int y=max(0,j-radius);y<=min(H-1,j+radius);y++)
       for(int x=max(0,i-radius);x<=min(W-1,i+radius);x++){
         size_t t=size_t(y)*W+x;auto b=guide[t];
         if(b.land<.95f||abs(a.wet-b.wet)>.3f)continue;
         float w=exp(-(.36f-.21f*a.wet)*((x-i)*(x-i)+(y-j)*(y-j))-28*sq(a.logDist-b.logDist));
         V c{src[3*t],src[3*t+1],src[3*t+2]};
         mean+=c*w;second+=sq(luma(c))*w;uncertainty+=b.second*w;total+=w;
       }
     mean=mean*(1/total);
     float variance=max(1e-14f,second/total-sq(luma(mean)));
     float blend=min(.90f+.07f*a.wet,uncertainty/(total*variance));
     V c=mix(V{src[3*k],src[3*k+1],src[3*k+2]},mean,blend);
     out[3*k]=c.x;out[3*k+1]=c.y;out[3*k+2]=c.z;
   }
 }
 // Stars as points of light, dimmed by the air and hidden by clouds and ground.
 int shown=0;
 if(!stars.empty()){
   vector<V> seen(stars.size());vector<float> x(stars.size()),y(stars.size());
   #pragma omp parallel for schedule(dynamic,64) reduction(+:shown)
   for(size_t i=0;i<stars.size();i++){
     V d=stars[i].dir;float c=d.dot(F);if(c<.05f||d.z<-.01f)continue;
     x[i]=.5f*W+d.dot(right)/c/px;y[i]=.5f*H-d.dot(up)/c/px;if(x[i]<-4||y[i]<-4||x[i]>W+4||y[i]>H+4)continue;
     {V u;if(edge.on()&&above(d,u)<0)continue;if(!edge.on()&&!globes.empty()&&globe(d,u))continue;} // Behind the planet.
     Seen s;if(look(eye,d,far_,s,false))continue;
     float t=1;if(!deck.layers.empty())t=deck.march(eye,d,1e9,.5f,1).through;if(falling)t*=damp.march(eye,d,1e9,.5f).through;
     V L,T;veil.find(x[i],y[i],1e7,L,T);seen[i]=stars[i].light*T*(t/(px*px*c*c*c));shown++;
   }
   for(size_t i=0;i<stars.size();i++){
     if(seen[i].top()<=0)continue;int cx=floor(x[i]),cy=floor(y[i]);float all=0;
     auto w=[&](int a,int b){return exp(-(sq(a+.5f-x[i])+sq(b+.5f-y[i]))/.55f);};
     for(int b=cy-2;b<=cy+2;b++){for(int a=cx-2;a<=cx+2;a++)all+=w(a,b);}
     for(int b=max(0,cy-2);b<=min(H-1,cy+2);b++)for(int a=max(0,cx-2);a<=min(W-1,cx+2);a++){V c=seen[i]*(w(a,b)/all);size_t k=(size_t(b)*W+a)*3;out[k]+=c.x;out[k+1]+=c.y;out[k+2]+=c.z;}
   }
 }
 heaven.storm.draw(out,3,W,H,eye,F,right,up,px,[&](V d,float t,float x,float y){
   Seen s;if(ground.trace(eye,d,t*.998f)>0)return V{};if(t<300&&look(eye,d,t,s,false))return V{};
   float k=deck.layers.empty()?1:deck.march(eye,d,t,.5f,1).through;if(falling)k*=damp.march(eye,d,t,.5f).through;if(k<1e-5f)return V{};
   V L,T;veil.find(x,y,t,L,T);return T*k;});
 // Drops and flakes near the lens. Each one is a streak as long as it falls in 1/125 s.
 {
   auto &q=conf["drops"]; // Rate in mm/h, 1 for snow.
   if(q.size()==2&&q[0]>0){
     bool snow=q[1]>0;float rr,ss,most=0;damp.fall(eye,eye.z,rr,ss);for(auto &l:deck.layers)most=max(most,l.rain); // The camera may stand beside the shower.
     float rate=q[0]*sat((rr+ss)/max(1e-9f,most)),near=.8f,reach=snow?14.f:9.f,fov=2*atan(.5f*W*px*1.05f),tall=2*atan(.5f*H*px*1.1f);
     float slope=snow?2.55f*pow(max(.01f,rate),-.48f):4.1f*pow(max(.01f,rate),-.21f),least=snow?1.f:.8f; // Marshall and Palmer 1948, Gunn and Marshall 1958.
     double each=(snow?3800*pow(max(.01f,rate),-.87):8000.)/slope*exp(-slope*least),space=fov*tall*(reach*reach*reach-near*near*near)/3;
     int many=rate>.02f?min(3e6,each*space):0;Rng r{scramble(seed,4242)};V side=blow*(wind*.7f);
     V light=dome.on({0,0,1})*.5f+dome.on(-F)*.5f;for(size_t k=0;k<sources.size();k++)light+=atmosphere.beam(eye.z,sources[k].dir,sources[k].power)*(exp(-deck.shade(eye,k)-damp.toward(eye,sources[k].dir))*(snow?.5f:.15f));
     vector<float> depth(size_t(W/4+1)*(H/4+1));
     #pragma omp parallel for
     for(int j=0;j<=H/4;j++)for(int i=0;i<=W/4;i++){Seen s;depth[size_t(j)*(W/4+1)+i]=look(eye,aim(min(W-1,i*4)+.5f,min(H-1,j*4)+.5f),reach,s,false)?s.t:1e9f;}
     for(int i=0;i<many;i++){
       float D=min(least-log(max(1e-6f,r()))/slope,snow?6.f:5.5f)*(snow?1.8f:1.f),t=cbrt(mix(near*near*near,reach*reach*reach,r())),x=W*(1.05f*r()-.025f),y=H*(1.1f*r()-.05f);
       int at=clamp(int(y)/4,0,H/4)*(W/4+1)+clamp(int(x)/4,0,W/4);if(depth[at]<t)continue;
       float fast=snow?1.1f:9.65f-10.3f*exp(-.6f*D);V v=(side+V{(r()-.5f)*(snow?.8f:.1f),(r()-.5f)*(snow?.8f:.1f),-fast})*.008f; // Atlas et al. 1973.
       float dx=v.dot(right)/(t*px),dy=-v.dot(up)/(t*px),length=hypot(dx,dy),wide=D*.001f/(t*px),draw=max(1.f,wide+.0015f/px*.35f/t);
       float alpha=sat(wide/(length+wide))*min(1.f,wide/draw)*(snow?.85f:.75f);if(alpha<.002f)continue;
       int n=max(1,int(ceil(length/max(1.f,.5f*draw))));V glow=light*(snow?.95f:.9f+.5f*r());
       for(int c=0;c<n;c++){float cx=x+dx*(c+.5f)/n,cy=y+dy*(c+.5f)/n,R=.5f*draw+.5f;float share=min(1.f,alpha*(length+draw)/(n*draw));
         for(int b=floor(cy-R);b<=cy+R;b++)for(int a=floor(cx-R);a<=cx+R;a++){if(a<0||b<0||a>=W||b>=H)continue;
           float k=sat(R-hypot(a+.5f-cx,b+.5f-cy)+.3f)*share;size_t q=(size_t(b)*W+a)*3;out[q]=mix(out[q],glow.x,k);out[q+1]=mix(out[q+1],glow.y,k);out[q+2]=mix(out[q+2],glow.z,k);}}
     }
   }
 }
 double n=double(W)*H*spp;V sky=dome.on({0,0,1});
 for(size_t i=0;i<deck.layers.size();i++)printf("cover_%zu %.4f\n",i,deck.layers[i].found);
 if(!heaven.storm.lamps.empty())printf("flashes_to_ground %d\n",heaven.storm.struck);
 printf("ground_elevation %.2f\nground_fraction %.6f\nwater_fraction %.6f\nleaf_fraction %.6f\nsun_pixels %.2f\nmoon_visible %.4f\nstars_traced %d\ncloud_in_sky %.4f\nnearest_m %.3f\n",
   base,solid/n,wet/n,leafy/n,sunSeen/double(spp),moonAll?double(moonSeen)/moonAll:-1.,shown,n>solid?cloudy/(n-solid):0.,nearest);
 V b{};for(auto &s:sources)b+=atmosphere.beam(eye.z,s.dir,s.power)*max(0.f,s.dir.z);
 printf("star_tint %.6g %.6g %.6g\n",atmosphere.tint.x,atmosphere.tint.y,atmosphere.tint.z);
 printf("sky_light %.6g %.6g %.6g\nsun_light %.6g %.6g %.6g\n",sky.x,sky.y,sky.z,b.x,b.y,b.z);
 FILE *f=fopen(argv[2],"wb");if(!f)return 3;bool ok=fwrite(out.data(),4,out.size(),f)==out.size();return fclose(f)||!ok?4:0;
}
