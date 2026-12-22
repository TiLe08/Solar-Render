#pragma once
// Shared Schwarzschild ray integration and linear-light buffers. Include after render.cpp.
namespace fall {
struct RGB{float x,y,z;
 operator V() const{return {x,y,z};}
 RGB(V a={}):x(a.x),y(a.y),z(a.z){}
};
struct Level{
 int w,h;
 vector<RGB> p;
 V at(int i,int j)const{return p[clamp(i,0,w-1)+clamp(j,0,h-1)*w];}
 V sample(double x,double y)const{
  int i=floor(x),j=floor(y);
  return mix(mix(at(i,j),at(i+1,j),x-i),mix(at(i,j+1),at(i+1,j+1),x-i),y-j);
 }
};
// Past directed null orbit. u = 1/r, u'' + u = 3u^2; phi=0 here.
inline double orbit(double r,double a){
 double u=1/r,v=(cos(a)-sqrt(2/r))/(r*sin(a));
 double phi=0;
 auto accel=[](double x){return x*(3*x-1);};
 for(int i=0;i<4500;i++){
  double h=.012/sqrt(max(1.,u*3));
  double k1=accel(u),k2=accel(u+.5*h*v),k3=accel(u+.5*h*v+.25*h*h*k1);
  double un=u+h*v+h*h*(k1+k2+k3)/6;
  double vn=v+h*(k1+2*k2+2*k3+accel(u+h*v+.5*h*h*k2))/6;
  if(un<=0){
   double t=u/(u-un);
   for(int j=0;j<3;j++){
    double s=1-t;
    t-=(s*s*((1+2*t)*u+t*h*v)+t*t*((3-2*t)*un-s*h*vn))/(h*vn);
   }
   return phi+h*t;
  }
  u=un;v=vn;phi+=h;
 }
 return 50;
}
}
