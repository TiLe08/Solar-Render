#pragma once
// What wind and water do to a surface below the grid of the height data.
// Every function answers for one point alone, so terrain can be made anywhere in any order.
#include "basics.hpp"
namespace terra{
// A cell holds 2.3 stripes: fewer would look like dimples.
struct Stripe{double crest,flank;}; // Cosine and sine of the phase, -1 to 1.
// Stripes across a given direction. Each jittered cell carries its own phase, and their weighted sum
// joins and forks like gullies or ripples. (ax, ay) is the unit vector across the stripes.
// The idea of blending striped cells for erosion goes back to C. John and R. S. Johansen. This is a separate implementation.
inline Stripe stripes(double x,double y,double ax,double ay,uint32_t key){
 double c=0,s=0,all=0;int64_t i=std::floor(x),j=std::floor(y);
 for(int q=-1;q<=1;q++)for(int p=-1;p<=1;p++){
   uint32_t h=cell(i+p,j+q,key);double u=x-(i+p+.15+.7*part(h)),v=y-(j+q+.15+.7*part(stir(h)));
   double r=u*u+v*v;if(r>=2.25)continue;
   double w=square(1-r/2.25);w*=w;double a=(u*ax+v*ay)*TAU*2.3+part(stir(h,5))*1.5;
   c+=w*std::cos(a);s+=w*std::sin(a);all+=w;
 }
 if(all<=0)return {0,0};
 double size=std::hypot(c,s),k=1/std::max(size,.5*all);return {c*k,s*k};
}
// One size class of gullies on a slope (sx, sy). Deepens the surface, mostly on steep ground. Height in units of the spacing.
inline double gullies(double x,double y,double size,double sx,double sy,uint32_t key){
 double steep=std::hypot(sx,sy);if(steep<.02)return 0;
 Stripe s=stripes(x/(size*2.3),y/(size*2.3),-sy/steep,sx/steep,key);
 // Sharp crests between round hollows.
 double ridge=s.crest>0?s.crest*(1.45-.45*s.crest):s.crest;
 return ridge*std::min(steep,1.1)*ease(.05,.40,steep);
}
// Ridges that wind makes, in units of their spacing. Steeper on the lee side.
inline double ripples(double x,double y,double size,double wx,double wy,uint32_t key){
 double bend=.35*wave(x/(size*9),y/(size*9),key+7);double ax=wx-bend*wy,ay=wy+bend*wx,k=1/std::hypot(ax,ay);
 Stripe s=stripes(x/(size*2.3),y/(size*2.3),ax*k,ay*k,key);
 double a=std::atan2(s.flank,s.crest)/TAU;a-=std::floor(a); // Position along one ripple.
 double h=a<.62?a/.62:(1-a)/.38;double clean=std::min(1.,std::hypot(s.crest,s.flank)*1.3);
 return (h*h*(3-2*h)-.5)*clean;
}
// Flat bedrock broken into plates. Returns height in units of the plate size, and how deep in a joint the point is.
struct Plate{double z,joint;uint32_t id;};
inline Plate pavement(double x,double y,double size,uint32_t key){
 x/=size;y/=size;double wx=.13*wave(x*1.9,y*1.9,key+3),wy=.13*wave(x*1.9+9,y*1.9,key+4);x+=wx;y+=wy;
 int64_t i=std::floor(x),j=std::floor(y);double best=9,next=9;uint32_t id=0;double bx=0,by=0;
 for(int q=-1;q<=1;q++)for(int p=-1;p<=1;p++){
   uint32_t h=cell(i+p,j+q,key);double u=x-(i+p+.12+.76*part(h)),v=y-(j+q+.12+.76*part(stir(h)));
   double r=u*u+v*v;if(r<best){next=best;best=r;id=h;bx=u;by=v;}else next=std::min(next,r);
 }
 double edge=(std::sqrt(next)-std::sqrt(best));Dice d{id};
 double top=.10*d()+(d()-.5)*.16*bx+(d()-.5)*.16*by;
 return {top*ease(0,.10,edge)-.07*(1-ease(.0,.09,edge)),1-ease(.02,.13,edge),id};
}
}
