// Bare soil from up close, and the small gullies that water cuts into slopes. Both are finer than any height data.
#pragma once
#include "../rock/erosion.hpp"
#include "land.hpp"
namespace soil{
// Gullies on a slope, in m, for the size classes that a grid can hold. sx and sy are the slope over some ten meters.
inline float gullies(float x,float y,float sx,float sy,float cell,uint32_t key){
 float steep=std::hypot(sx,sy);if(steep<.12f)return 0;double h=0;int i=0;
 double bend=.5*terra::wave(x/47.,y/47.,key+3);double ax=sx-bend*sy,ay=sy+bend*sx; // Water does not run ruler-straight.
 for(double size:{27.,12.,5.5,2.6}){i++;if(size<3*cell)break;h+=size*(i==1?.13:.19)*terra::gullies(x,y,size,ax,ay,key+i*17)*(.55+.6*terra::clip(.5+terra::waves(x/90,y/90,2,key+i)));}
 return float(h*terra::ease(1.7,1.0,steep)*terra::ease(.16,.40,steep));
}
struct Grain{V bump{};float tone=1;};
// Gravel and crumbs from 5 cm down to what a pixel can show. Each lies on the finer ones and shades the joint around it.
inline Grain gravel(float x,float y,float foot,uint32_t key){
 Grain g;float open=1;float rough=float(terra::clip(.5+.8*terra::waves(x/1.7,y/1.7,3,key+91,.6)));int turn=0;
 for(float size:{.052f,.027f,.014f,.0075f,.004f}){
   turn++;float seen=sat(size/(1.3f*foot)-.6f);if(seen<=0)break;
   double u=x/size/1.25,v=y/size/1.25;int64_t i=std::floor(u),j=std::floor(v);float share=(turn<3?.05f+.13f*rough:turn==3?.10f+.26f*rough:.22f+.42f*rough);
   float best=1e9f,tone=1;V tilt{};
   for(int q=-1;q<=1;q++)for(int p=-1;p<=1;p++){
     uint32_t h=terra::cell(i+p,j+q,key+turn*13);terra::Dice d{h};if(d()>share)continue;
     double a=u-(i+p+.2+.6*d()),b=v-(j+q+.2+.6*d()),w=6.283*d(),c=std::cos(w),s=std::sin(w),r=.16+.30*d()*d(),e=.5+.45*d(),t=std::atan2(b,a);r*=1+.17*std::sin(3*t+w*7)+.13*std::sin(5*t+w*11)+.08*std::sin(8*t+w*5); // Broken edges.
     double m=(a*c+b*s)/r,n=(b*c-a*s)/(r*e),k=std::pow(std::pow(std::abs(m),2.6)+std::pow(std::abs(n),2.6),1/2.6); // Rounded, but not round.
     if(k<best){best=k;tone=float(.55+.62*d());float f=float(k<1?std::pow(k,2.2)*1.05:0);double len=std::max(1e-6,std::hypot(m,n));m/=len;n/=len;tilt=V{float(m*c-n*s/e),float(m*s+n*c/e),0}*f+V{float(d()-.5),float(d()-.5),0}*.9f;}
   }
   if(best<1){g.bump+=tilt*(open*seen);g.tone*=mix(1,tone,open*seen);open*=1-seen;if(open<.05f)break;}
   else if(best<1.45f)g.tone*=mix(1,.55f+.45f*smooth((best-1)/.45f),open*seen);
 }
 return g;
}
}
