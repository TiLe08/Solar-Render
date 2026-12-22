#pragma once
// Local detail, with a continuous transition to the common floor model.
double altitude;
double landingPlain(double x,double y){
 double a=x-observer.x,b=y-observer.y;
 double r=hypot(a,b);
 if(r>75)return macroFloor(x,y);
 double plate=fb(x*.68,y*.59,4),pits=broken(x*.32,y*.27);
 double chips=broken(x*3.1,y*3.5);
 double h=altitude+.34*fb(x/9.,y/8.,4)+.142*pits+.18*plate;
 h+=.025*atan(9.*plate)+.057*chips+.018*fb(x*9.,y*11.,4);
 h+=smooth(r/12.)*(.46*fb(x/18.,y/13.,4)+.31*pits+.25*plate);
 h-=1.4*smooth((b-.29*a-12+5.*pits)/22.);
 if(r<27)return h;
 return mix(h,macroFloor(x,y),smooth((r-27)/48));
}
void position(double x,double y){
 observer={x,y,0};
 altitude=macroFloor(x,y);
 observer.z=landingPlain(x,y)+1.6;
}
