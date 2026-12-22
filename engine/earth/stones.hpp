// Loose stones near the camera: the shapes of engine/rock/stones.hpp on the ground of a landscape.
#pragma once
#include "land.hpp"
#include "../rock/stones.hpp"
namespace pebbles{
using terra::P;using terra::ease;using terra::clip;
inline P in(V v){return {v.x,v.y,v.z};}
inline V out(P v){return {v.x,v.y,v.z};}
struct Bed{
 terra::Field field;uint32_t seed=0;float px=.001f;bool on=false;
 // share: part of the ground that stones cover where it is bare. az and half: the view in radians.
 void lay(const land::Ground &g,uint32_t s,float pixel,double share,double az,double half){
   seed=s;px=pixel;on=share>0;if(!on)return;const double kinds[4]={.42,.16,.34,.08};field.carve(kinds,seed+55,56);
   half=std::min(double(PI),half*1.25+.15);
   for(double a=.006;a<3;a*=1.4142){
     double b=a*1.4142,mid=std::sqrt(a*b),count=terra::census(a,b,share,true);if(a<.03)count=std::min(count,terra::census(.03,.0424,share,true)*std::pow(.0357/mid,2.9)*1.6);
     double far=std::min(mid/(1.4*px),mid<.012?8.:mid<.03?18.:900.),near=.9+1.6*b,area=half*(far*far-near*near);if(area<=0||count<=0)continue;
     long total=std::min(700000.,count*area*2.5);terra::Dice d{terra::stir(seed*7u+uint32_t(a*100000))};
     for(long i=0;i<total;i++){
       double t=az+(2*d()-1)*half,r=std::sqrt(near*near+(far*far-near*near)*d()),x=r*std::sin(t),y=r*std::cos(t),D=a+(b-a)*d()*d(),pick=d();
       land::Mix m=g.cover(x,y);if(m.water>.4f)continue;V n=g.normal(x,y,std::max(.05,.6*D));float slope=std::sqrt(1-n.z*n.z)/std::max(.05f,n.z);if(slope>1.1f)continue;
       // Clusters, more of them on bare or steep ground.
       double soil=sat(m.forest+m.grass+m.crop+.6f*m.shrub),patch=terra::waves(x/9,y/9,4,seed+61,.7);
       if(pick>clip((a<.04?.60:.40)+.55*patch+.5*(slope-.2))*(1-(a<.04?.25:.55)*soil))continue;
       double h=g.height(x,y);field.set(x,y,h-.25*D*std::min(1.f,slope),in(n),D,mix(.10f,.60f,std::pow(d(),1.1)),d,D/r<26*px);
     }
   }
   field.index();if(field.stones.empty())on=false;
 }
 terra::Seen hit(V o,V d,float far,bool any=false)const{return on?field.trace(o.x,o.y,o.z,in(d),far,any):terra::Seen{far};}
 // Albedo and shading normal. Grain, stains, soil at the foot, and dark crusts of whatever grows on rock.
 V look(const terra::Seen &h,V p,float foot,V rock,V soil,float grown,const land::Ground &g,V &n)const{
   const auto &s=field.stones[h.stone];terra::Dice d{terra::stir(s.key,77)};V c=rock*float(.45+.6*d());float w=float(.12*(d()-.5));c=c*V{1+w,1,1-w};
   P q=h.local*s.size,o{float(d()*50),float(d()*50),float(d()*50)};auto seen=[&](double size){return float(ease(1.6,5,size/foot));};
   float broad=terra::waves(h.local*1.9f+o,3,seed+7,.6f),spots=terra::waves(q*38.f+o,3,seed+8,.65f)*seen(.02),grain=terra::waves(q*240.f+o,2,seed+9,.8f)*seen(.0035);
   c=c*std::max(.25f,1+.13f*broad+.15f*spots+.22f*grain);
   float crust=float(ease(.25,.5,terra::waves(q*9.f+o,4,seed+15,.62f)+.35f*n.z-.45f+.45f*grown));c=mix(c,V{.030f,.027f,.030f}*(1+.5f*spots),.85f*crust*std::min(1.f,grown*1.3f));
   float pale=float(ease(.52,.62,terra::waves(q*17.f+o,3,seed+17,.6f)));c=mix(c,V{.17f,.15f,.12f}*(1+.3f*grain),.6f*pale*(1-crust)*std::min(1.f,grown));
   float low=float(clip(1-(p.z-g.height(p.x,p.y))/(.30*s.size)));c=mix(c,soil,low*low*(.7f+.3f*broad));
   P t{};auto bump=[&](P e,float k,int z){if(k>0)t=t+P{k*terra::wave(e,z),k*terra::wave(e,z+1),k*terra::wave(e,z+2)};};
   bump(h.local*11.f+o,.10f*seen(s.size*.12),1);bump(q*95.f+o,.15f*seen(.011),4);bump(q*310.f+o,.17f*seen(.0032),7);for(float l=s.size*.05f;l>.03f;l*=.45f)bump(q*(1/l)+o,.11f*seen(l),11);
   n=(n+out(t)).unit();return {std::max(.002f,c.x),std::max(.002f,c.y),std::max(.002f,c.z)};
 }
};
}
