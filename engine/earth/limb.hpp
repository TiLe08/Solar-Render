// The thin air at the edge of a gas giant, lit from behind. Seen from its moon when the star hides behind the planet.
#pragma once
#include "../weather/core.hpp"
namespace limb{
// Light that one scattering sends along rays just above the cloud tops. Bending of rays is left out: above the
// clouds it stays below half a degree. rise is the height of the star above the horizon at the lowest point of the ray.
struct Edge{
 static constexpr int NH=48,NE=96;static constexpr double LOW=-.13,HIGH=.04;
 double R=0,H=0,top=0;V gas{},haze;double hazeH=0; // km, and scattering per km at the cloud tops.
 vector<V> thin,thick;                            // Without the phase functions: gas and haze.
 bool on()const{return R>0;}
 void make(double radius,double scale,double bar,double hazeSlant,double star){
   R=radius;H=scale;hazeH=.8*H;top=14*H;
   // Rayleigh scattering of hydrogen with helium, 2.3e-6 per m at 1 bar, 260 K and 550 nm.
   auto ray=[&](double nm){return float(2.3e-3*bar*std::pow(550/nm,4.1));};gas={ray(610),ray(550),ray(465)};
   float b=hazeSlant/std::sqrt(2*PI*R*hazeH);haze={b*.94f,b,b*1.1f};
   thin.resize(NH*NE);thick.resize(NH*NE);
   #pragma omp parallel for schedule(dynamic)
   for(int k=0;k<NH*NE;k++){
     double h=top*sq((k/NE+.5)/NH),s0=LOW+(HIGH-LOW)*(k%NE)/(NE-1);V a{},b{};
     const int n=5;for(int j=0;j<n;j++){ // The star is wide. Take five slices of its disk.
       double u=(j-(n-1)/2.)*2/n,w=std::sqrt(1-u*u)/3.98;V p,q;trace(h,s0+u*star,p,q);a+=p*float(w);b+=q*float(w);
     }
     thin[k]=a;thick[k]=b;
   }
 }
 void trace(double h,double rise,V &a,V &b)const{
   const double far=std::sqrt(2*R*(12*H)),dx=far/110;double outG=0,outH=0;
   for(double x=-far+dx/2;x<far;x+=dx){ // From the eye toward the star.
     double z=h+x*x/(2*R),g=std::exp(-z/H),m=std::exp(-z/hazeH);outG+=g*dx;outH+=m*dx;
     if(z>13*H)continue;
     double tilt=x/R+rise,inG=0,inH=0,dy=far/45;bool shut=false;
     if(tilt<0&&z-tilt*tilt*R/2<0)continue; // Behind the cloud tops.
     for(double y=dy/2;y<2.2*far;y+=dy){double w=z+y*tilt+y*y/(2*R);if(w<0){shut=true;break;}if(w>13*H&&tilt+y/R>0)break;inG+=std::exp(-w/H)*dy;inH+=std::exp(-w/hazeH)*dy;}
     if(shut)continue;
     V t=gas*float(outG+inG)+haze*float(outH+inH);t={std::exp(-t.x),std::exp(-t.y),std::exp(-t.z)};
     a+=gas*t*float(g*dx);b+=haze*t*float(m*dx);
   }
 }
 // Radiance for a star that lights a white card with 1. height in km, c is the cosine between the ray and the star.
 V light(double height,double rise,float c)const{
   if(height<0||height>=top||rise<=LOW)return {};
   float u=std::clamp(std::sqrt(height/top)*NH-.5,0.,NH-1.001),v=std::clamp((rise-LOW)/(HIGH-LOW)*(NE-1),0.,NE-1.001);int i=u,j=v;u-=i;v-=j;
   auto get=[&](const vector<V> &a){return mix(mix(a[i*NE+j],a[i*NE+j+1],v),mix(a[(i+1)*NE+j],a[(i+1)*NE+j+1],v),u);};
   auto hg=[&](float g){return (1-g*g)/std::pow(1+g*g-2*g*c,1.5f);};
   return (get(thin)*(.75f*(1+c*c))+get(thick)*(.75f*hg(.82f)+.25f*hg(.2f)))*.25f;
 }
 // What is left of the star itself behind this air.
 V through(double height)const{
   if(height>=top)return {1,1,1};V t=gas*float(std::sqrt(2*PI*R*H)*std::exp(-height/H))+haze*float(std::sqrt(2*PI*R*hazeH)*std::exp(-height/hazeH));
   return {std::exp(-t.x),std::exp(-t.y),std::exp(-t.z)};
 }
};
}
