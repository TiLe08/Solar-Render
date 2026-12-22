// Shape of rock below the resolution of height data. Pure functions for any height field.
//
// Height data smear a cliff into a smooth ramp. This gives it back what a cliff is made of: a sharp
// rim and foot, blocks and columns between joints, ledges of hard beds, and rubble at the foot.
// All of it is real geometry that casts shadows. All of it is invented, with plausible statistics.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
namespace rock{
struct Style{
 float joints=1;     // How strongly blocks and columns stand out.
 float beds=1;       // How strongly layers form ledges.
 float block=46;     // Width of the largest columns in m.
 float bed=17;       // Thickness of the thickest beds in m.
 float dip=.03f;     // Tilt of the beds, rise over run.
 float rubble=1;     // Amount of fallen blocks.
 float massive=0;    // 1 for thick sandstone or granite that breaks along tall upright joints, 0 for thin-bedded rock.
 uint32_t seed=7;
};
inline uint32_t mixed(uint32_t x){x^=x>>16;x*=0x7feb352d;x^=x>>15;x*=0x846ca68b;x^=x>>16;return x;}
inline uint32_t key(int i,int j,uint32_t s){return mixed(uint32_t(i)*0x9e3779b1u^mixed(uint32_t(j)*0x85ebca77u+s));}
inline float chance(uint32_t h){return (h>>8)*(1.f/16777216.f);}
inline float ease(float a,float b,float x){float t=std::clamp((x-a)/(b-a),0.f,1.f);return t*t*(3-2*t);}
inline float wave(double x,double y,uint32_t s){ // Smooth noise, -1 to 1.
 double X=std::floor(x),Y=std::floor(y);int i=int(X),j=int(Y);float u=float(x-X),v=float(y-Y);u=u*u*(3-2*u);v=v*v*(3-2*v);
 auto g=[&](int p,int q){return 2*chance(key(i+p,j+q,s))-1;};float a=g(0,0),b=g(1,0),c=g(0,1),d=g(1,1);
 return (a+(b-a)*u)*(1-v)+(c+(d-c)*u)*v;
}
inline float wave(double x,double y,double z,uint32_t s){
 double Z=std::floor(z);int k=int(Z);float w=float(z-Z);w=w*w*(3-2*w);float a=wave(x,y,s+uint32_t(k)*7919u),b=wave(x,y,s+uint32_t(k+1)*7919u);return a+(b-a)*w;
}
// Sum of ever finer waves, from length l down to the size of a pixel. Axes are turned between octaves.
inline float grain(double x,double y,double z,float l,float foot,int most,uint32_t s,float gain=.55f){
 float a=1,sum=0,all=0;
 for(int i=0;i<most;i++){
   float fade=std::clamp(l/(2.5f*foot)-1,0.f,1.f);all+=a;if(fade>0)sum+=a*fade*wave(x/l,y/l,z/l,s+i*31);
   a*=gain;l*=.47f;double t=x;x=.8*x-.6*y+3.1;y=.6*t+.8*y;t=y;y=.8*y-.6*z;z=.6*t+.8*z;}
 return sum/all;
}
// Irregular polygons between joints. id names the polygon, edge is 0 on the joint and grows inward.
struct Cell{uint32_t id;float edge,x,y;}; // x, y: from the point to the middle of the cell.
inline Cell polygon(double x0,double y0,uint32_t s){
 double X=std::floor(x0),Y=std::floor(y0);float x=float(x0-X),y=float(y0-Y),a=9,b=9;Cell c{0,0,0,0};
 for(int q=-1;q<=1;q++)for(int p=-1;p<=1;p++){
   uint32_t h=key(int(X)+p,int(Y)+q,s);float u=p+.1f+.8f*chance(h),v=q+.1f+.8f*chance(mixed(h+1)),d=(u-x)*(u-x)+(v-y)*(v-y);
   if(d<a){b=a;a=d;c.id=h;c.x=u-x;c.y=v-y;}else if(d<b)b=d;
 }
 c.edge=std::sqrt(b)-std::sqrt(a);return c;
}
// Steepen a smeared face. low and high are the lowest and highest ground within reach meters.
// pivot is the share of the height where the wall stands: low for a thin fin, whose top the data have worn down.
inline float unsmear(float z,float low,float high,float reach,float pivot=.5f){
 float tall=high-low,steep=ease(.85f,1.7f,tall/reach);if(steep<=0||tall<=0)return z;
 float t=std::clamp((z-low)/tall,0.f,1.f),g=t<pivot?pivot*std::pow(t/pivot,2.6f):1-(1-pivot)*std::pow((1-t)/(1-pivot),2.6f);
 return z+(low+tall*g-z)*steep;
}
// Ledges. Each bed keeps its bottom and top, so the mean height stays. Hard beds are walls, soft ones slopes.
inline float beds(float z,double x,double y,float slope,float cell,const Style &s){
 float h=z,lean=float(s.dip*(x-.6*y));float keep=s.beds*std::max(ease(.35f,.9f,slope),.8f*s.massive*ease(.22f,.42f,slope));if(keep<=0)return z;
 int k=0;
 for(float l=s.bed;l>cell*1.6f&&l>.35f;l*=.36f,k++){
   float a=(h+lean)/l+.55f*wave(x/(l*14),y/(l*14),s.seed+k)+.13f*wave(x/(l*2.3f),y/(l*2.3f),s.seed+k+40);
   float n=std::floor(a),f=a-n;uint32_t id=key(int(n),k,s.seed+91);
   float hard=chance(id)*(.65f+.35f*wave(x/(l*22),y/(l*22)+n*3.7f,s.seed+7)),lip=.25f+.5f*chance(mixed(id));
   // A tread, then a riser.
   float g=f<lip?f*(1-.80f*hard):lip*(1-.80f*hard)+(f-lip)*(1-lip*(1-.80f*hard))/(1-lip);
   h+=(g-f)*l*keep;
 }
 return h;
}
// Color of bare rock relative to its mean. Bedding, joints, patches, stains and grain at every scale,
// after the limestone of the Noto canyon scene (bodies/earth/zanclean). steep is 1 on a wall.
struct Tone{float light,warm;};
inline Tone tone(double x,double y,double z,float steep,float foot,const Style &s){
 float a=grain(x,y,z,34,foot,5,s.seed+300),b=grain(x,y,z,2.6f,foot,5,s.seed+310),g=grain(x,y,z,.3f,foot,4,s.seed+320),broad=grain(x,y,z*.6,190,foot,4,s.seed+330);
 double level=z+s.dip*(x-.6*y)+2.7*a+.25*b;
 auto band=[&](float l,uint32_t k){return std::clamp(l/(1.5f*foot)-1,0.f,1.f)*wave(level/l,.0021*x+.0017*y,s.seed+k);};
 float bedding=.55f*band(s.bed*.8f,340)+.45f*band(s.bed*.27f,341)+.4f*band(s.bed*.09f,342)+.3f*band(s.bed*.03f,343);
 float seam=std::clamp(s.bed*.05f/foot,0.f,1.f)*ease(.10f,0,std::abs(wave(level/(s.bed*.36),.7,s.seed+345)+.35f*b));
 // Dark varnish and dust run down the wall in streaks that start at a ledge.
 double along=x*.8+y*.6+1.5*b,across=y*.8-x*.6;
 float run=wave(along/3.1,across/3.1,z/70,s.seed+350)+.6f*wave(along/9.7,across/9.7,z/160,s.seed+351)+.5f*std::clamp(1.2f/foot-.5f,0.f,1.f)*wave(along/.9,across/.9,z/24,s.seed+352);
 float stain=steep*ease(.15f,.95f,run+.7f*broad+.35f*a);
 float light=.98f+.42f*a+.30f*b+.42f*g+.42f*broad+steep*(1-.72f*s.massive)*(.42f*bedding-.34f*seam)+.12f*(1-steep)*bedding;
 // Dark desert varnish coats whole panels of old faces. Fresh breaks are bright.
 float coat=s.massive*steep*ease(-.25f,.55f,wave(along/21,across/21,z/48,s.seed+353)+.28f*run+.45f*a);
 light*=(1-(.34f-.16f*s.massive)*stain)*(1-.52f*coat);
 return {std::clamp(light,.22f,1.9f),std::clamp(.7f*a+.5f*broad+.35f*b+.5f*steep*bedding-.9f*stain-.5f*coat,-1.f,1.f)};
}
// Angular blocks lying on a slope, height in m to add.
inline float rubble(double x,double y,float cell,float amount,const Style &s){
 float h=0;int k=0;
 for(float l=15;l>cell*2.2f&&l>.25f;l*=.5f,k++){
   Cell c=polygon(x/l+.3f*k,y/l,s.seed+200+k);if(chance(mixed(c.id+5))>amount*(.20f+.09f*k))continue;
   float w=.28f+.22f*chance(mixed(c.id+6)),a=6.2832f*chance(mixed(c.id+7)),u=-c.x,v=-c.y;
   float p=u*std::cos(a)+v*std::sin(a),q=v*std::cos(a)-u*std::sin(a);
   float d=1-std::max({std::abs(p)/w,std::abs(q)/(w*.8f),std::abs(p*.7f+q*.7f)/(w*.95f)});
   if(d>0)h=std::max(h,l*w*(std::min(1.f,d*4.5f)*(.55f+.3f*p/w)+.12f*d));
 }
 return h;
}
// Hard beds that look out of a slope of debris as low steps, in m to add. level: height above any fixed plane.
inline float ledge(double x,double y,double level,float cell,const Style &s){
 float h=0;level+=s.dip*(x-.6*y);int k=0;
 for(float l=s.bed*.62f;l>cell*3&&k<3;l*=.42f,k++){
   double a=level/l+.30*wave(x/75,y/75,s.seed+570+k)+.10*wave(x/13,y/13,s.seed+580+k)+.04*wave(x/3.7,y/3.7,s.seed+590+k),n=std::floor(a);float f=float(a-n),hard=chance(key(int(n),k,s.seed+595));
   float some=std::clamp(1.5f*wave(x/(6*l),y/(6*l),n*3.7,s.seed+596)+1.5f*hard-.45f,0.f,1.f);
   h=std::max(h,.36f*l*some*std::pow(1-f,1.4f)*ease(0,.05f,f));
 }
 return h;
}
// Buttresses and bays of a long wall, in m along its downhill direction. For the smooth face, before carve().
inline float buttress(double x,double y,float cell,const Style &s){
 float push=0,l=s.block*2.2f;
 for(int k=0;k<3&&l>cell*7;k++,l*=.45f){float n=wave(x/l+.3*wave(x/(2*l),y/(2*l),s.seed+470),y/l,s.seed+471+k);push+=l*.30f*s.joints*(.5f-1.9f*std::abs(n)*(1.4f-std::abs(n)));}
 return push;
}
// How far, in m, the rock at a point has broken back behind the smooth face through it. 0 is the untouched face.
// This is a function of all three coordinates, so a wall gets true ledges, overhangs, columns and open joints
// that no height field can hold. A renderer finds the smooth face first and walks on until the depth behind
// it exceeds carve(). Outward normal: smooth normal plus the gradient of carve(). foot is the pixel size in m.
inline constexpr float DEEPEST=.75f; // carve() stays below this share of block, times joints or beds, whichever is larger.
inline float layered(double x,double y,double z,float foot,const Style &s){
 double lean=z+s.dip*(x-.6*y);
 float bend=wave(x/70,y/70,z/90,s.seed+400),fine=wave(x/9,y/9,z/9,s.seed+401);
 double level=lean+3*bend+.35*fine,bx=x+5*bend+.5*fine,by=y+5*wave(x/60,y/60,s.seed+402)-.5*fine;
 float cut=0;
 // Large slabs have come off and left shallow alcoves with a sharp upper edge.
 float scar=wave(bx/(s.block*.8),by/(s.block*.8),level/(s.block*.9),s.seed+403);cut+=s.block*.075f*s.joints*ease(.05f,.45f,scar);
 int k=0;
 for(float l=s.block*.5f;l>foot*2.5f&&l>.12f&&k<6;l*=.40f,k++){
   // Joints end at a bed, so each story is broken differently. The widest ones run through several.
   float tall=l*(k?1.1f:2.6f);double up=level/tall+.8*wave(bx/(l*4),by/(l*4),s.seed+410+k);
   double floor=std::floor(up);float f=float(up-floor);uint32_t story=mixed(uint32_t(int(floor))*977u+s.seed+420+k);
   Cell c=polygon(bx/l,by/l,story);float a=chance(mixed(c.id+2)),b=chance(mixed(c.id+3)),e=chance(mixed(c.id+4));
   float fade=std::clamp(l/(foot*2.5f)-1,0.f,1.f),deep=k?.20f:.22f;
   // Each block has its own depth and its own tilt. Joints between blocks are open to a different degree.
   float part=deep*a+.16f*((b-.5f)*c.x+(e-.5f)*c.y)+.04f;
   part+=.24f*(.10f+.90f*b*b)*ease(.12f,0,c.edge)+.09f*e*ease(.07f,0,std::min(f,1-f));
   cut+=l*fade*s.joints*std::max(0.f,part);
 }
 k=0;
 for(float l=s.bed*.6f;l>foot*2.5f&&l>.06f&&k<6;l*=.36f,k++){
   double a=level/l+.25*wave(x/(l*9),y/(l*9),s.seed+430+k),n=std::floor(a);float f=float(a-n);uint32_t id=key(int(n),k,s.seed+440);
   float weak=chance(id);weak*=weak;float some=std::clamp(.75f+.9f*wave(x/(l*4),y/(l*4),n*3.7,s.seed+450),0.f,1.f);
   // Soft beds weather back below the hard bed above them, which leaves a small roof.
   cut+=std::clamp(l/(foot*2.5f)-1,0.f,1.f)*l*s.beds*some*(.26f*weak*ease(0,.35f,f)*ease(1,.93f,f)+.07f*ease(.08f,0,std::min(f,1-f)));
 }
 cut+=.05f+.05f*grain(x,y,z,1.1f,foot,6,s.seed+460,.62f);
 return std::max(0.f,cut);
}
// Thick rock without beds, such as the red cliffs of the Colorado Plateau. Upright joints cut it into columns that run
// from the foot to the rim. Slabs break off along them and leave tall hollows with a rounded upper edge. below: m under the rim,
// where thinner, harder beds step back like stairs. ox, oy: direction out of the wall. A column that has its middle in the open
// has fallen, or only a splinter of it would be left.
inline float upright(double x,double y,double z,float foot,const Style &s,float below,float ox,float oy){
 const float S=s.block;double level=z+s.dip*(x-.6*y);
 double sway=wave(x/90,y/90,z/260,s.seed+500),bx=x+.10*S*sway+.6*wave(x/11,y/11,z/19,s.seed+501),by=y+.10*S*wave(x/80,y/80,z/240,s.seed+502)+.6*wave(x/12,y/12,z/21,s.seed+503);
 float cut=0,k0=std::clamp(.8f*S/(foot*2.5f)-1,0.f,1.f);
 // Great columns.
 {float l=.85f*S;Cell c=polygon(bx/l,by/l,s.seed+510);float a=chance(mixed(c.id+2)),b=chance(mixed(c.id+3)),r=ease(.42f,0,c.edge);
  cut+=k0*l*s.joints*(.27f*a+.10f*r*r+.13f*(.25f+.75f*b)*ease(.09f,0,c.edge));}
 // Slabs and pillars, each story broken at its own height.
 float worn=ease(-.35f,.45f,wave(x/(1.4*S),y/(1.4*S),z/(1.8*S),s.seed+504));int k=0;
 for(float l=.36f*S;l>foot*2.2f&&l>.15f&&k<6;l*=.42f,k++){
   Cell c=polygon(bx/l+3.7*k,by/l,s.seed+520+k);float tall=l*(k?3.2f:5.5f),up=float(level/tall)+7*chance(mixed(c.id+9))+.5f*c.x*(chance(mixed(c.id+8))-.5f);
   float n=std::floor(up),f=up-n;uint32_t id=mixed(c.id+uint32_t(int(n))*7919u);float a=chance(id),b=chance(mixed(id+3)),e=chance(mixed(c.id+4)),fade=std::clamp(l/(foot*2.2f)-1,0.f,1.f);
   // The hollow behind a fallen slab ends in an arch.
   float arch=ease(1,.86f,f+1.1f*(c.x*c.x+c.y*c.y)*.35f),gone=a>.55f?(a-.55f)/.45f*arch:0;
   float strong=k==0?1.f:.25f+.75f*worn;
   cut+=fade*strong*l*s.joints*(.34f*gone+.10f*b+.12f*((b-.5f)*c.x+(e-.5f)*c.y)+.06f+.20f*(.15f+.85f*e*e)*ease(.10f,0,c.edge));
 }
 // Few weak seams between thick beds.
 {float l=.62f*S;double a=level/l+.10*wave(x/(3*l),y/(3*l),s.seed+530),n=std::floor(a);float f=float(a-n),some=std::clamp(-.15f+1.5f*wave(x/l,y/l,n*3.7,s.seed+531),0.f,1.f);
  float w=std::max(.02f,1.3f*foot/l);cut+=some*(.7f*ease(w,0,std::min(f,1-f))+.5f*chance(key(int(n),3,s.seed+532)));}
 // The rim: stairs of thinner beds, and corners rounded by weather.
 float cap=.75f*S,step=.15f*S;
 if(below<cap){double a=below/step+.30*wave(x/27,y/27,s.seed+540)+.10*wave(x/6,y/6,s.seed+542),n=std::floor(a);float f=float(a-n),r=std::clamp(1-float(n+.5f)*step/cap,0.f,1.f);
  cut+=.25f*S*r*std::sqrt(r)*(.75f+.45f*wave(x/23,y/23,n*2.3,s.seed+541))*s.beds; // Each bed stands back from the one below it.
  cut+=.05f*step*s.beds*ease(.55f,1,f)+(step>foot*5?.9f:0.f)*ease(.14f,0,f);} // Its soft foot is hollowed out.
 return std::max(0.f,cut+.05f+.10f*grain(x,y,z,2.4f,foot,7,s.seed+460,.62f));
}
inline float carve(double x,double y,double z,float foot,const Style &s,float below=1e9f,float ox=0,float oy=0){
 if(s.massive<=0)return layered(x,y,z,foot,s);
 float u=upright(x,y,z,foot,s,below,ox,oy);return s.massive>=1?u:u*s.massive+(1-s.massive)*layered(x,y,z,foot,s);
}
}
