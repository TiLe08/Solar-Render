#pragma once
// Impact craters below the grid of the height data, one size class at a time.
#include "basics.hpp"
namespace terra{
// Craters with diameters between size and half of it, as height in the unit of size.
// Counts at abundance 1 are those of a surface in equilibrium, where each new crater erases an old
// one: 0.1/D^2 craters larger than D per area, a line that small lunar craters follow (Xiao and
// Werner 2015). Most of them are therefore old and shallow. Craters are laid down from old to
// new, so that a young one cuts into its neighbors and buries them under its rim.
inline double craters(double x,double y,double size,double abundance,uint32_t key,double *fresh=nullptr){
 struct Hit{double age,a,b,radius;uint32_t id;};Hit hits[40];int n=0;
 const double pitch=size*1.6;int64_t i=std::floor(x/pitch),j=std::floor(y/pitch);
 for(int q=-1;q<=1;q++)for(int p=-1;p<=1;p++){
   uint32_t h=cell(i+p,j+q,key);Dice d{h};
   // Patches with more and with fewer impacts. Debris from large craters falls in clusters.
   double mean=.77*abundance*(.55+.9*square(d()+d())*.5),pass=std::exp(-mean),roll=d();int count=0;
   for(double sum=pass,term=pass;roll>sum&&count<4;){count++;term*=mean/count;sum+=term;}
   for(int k=0;k<count;k++){
     double cx=(i+p+d())*pitch,cy=(j+q+d())*pitch,u=d(),age=std::pow(d(),.45);uint32_t id=d.s;d();
     // Between half and full size, falling as the square of the diameter.
     double radius=.25*size/std::sqrt(1-.75*u),a=x-cx,b=y-cy;
     if(a*a+b*b<square(2.5*radius)&&n<40)hits[n++]={age,a,b,radius,id};
   }
 }
 std::sort(hits,hits+n,[](const Hit &a,const Hit &b){return a.age>b.age;});
 double z=0;
 for(int k=0;k<n;k++){
   auto [age,a,b,radius,id]=hits[k];double r=std::hypot(a,b)/radius,turn=std::atan2(b,a),e=part(stir(id,1))*TAU;
   // No outline is a perfect circle, and wear makes it less so.
   r*=1+(.025+.06*age)*std::sin(2*turn+e)+(.02+.03*age)*std::sin(3*turn+2.1*e)+.055*wave(a/radius*1.9+e,b/radius*1.9,id);
   if(r>2.4)continue;
   double wear=ease(.15,1.,age),depth=radius*lerp(.40,.035,wear),rim=radius*lerp(.072,.006,wear);
   double bowl=-depth+(depth+rim)*std::pow(std::min(r,1.),lerp(2.,3.,part(stir(id,3))));
   // Steep young walls slump into a flat floor.
   bowl=std::max(bowl,-depth*lerp(.82,1.,part(stir(id,4))));
   double apron=r>1?rim*std::pow(r,-3.)*ease(2.4,1.4,r)*(1+.5*(1-wear)*wave(std::cos(turn)*5+e,std::sin(turn)*5,id+7)):0;
   double soft=.025+.22*wear,inside=1-ease(1-soft,1+soft,r);
   z*=1-(1-.7*wear)*ease(1.5,.95,r);
   z+=lerp(apron,bowl,inside);
   if(fresh)*fresh=std::max(*fresh*(1-inside),(1-age)*ease(2.2,.9,r));
 }
 return z;
}
}
