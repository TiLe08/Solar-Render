#pragma once
#define main solar_render_ground_main
#if __has_include("render.cpp")
#include "render.cpp"
#else
#include "../../render.cpp"
#endif
#undef main
#include <string>
#include <stdexcept>
#include <iostream>
#include "relief.hpp"
V cross3(V a,V b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
double gauss(double a){return abs(a)>7?0.:exp(-a*a);}
double norm2(V a){return a.dot(a);}
struct View {
    V eye,f,right,up;
    double field;
    void aim(V pos,double az,double el,double roll,double fov){
        eye=pos;f=direction(az,el);field=fov;
        V a=direction(az+90,0),b=cross3(a,f);
        right=a*cos(roll*rad)+b*sin(roll*rad);
        up=b*cos(roll*rad)-a*sin(roll*rad);
        px=2*tan(fov*rad*.5)/W;
    }
    V ray(double x,double y)const{return (f+right*((x-W*.5)*px)+up*((H*.5-y)*px)).unit();}
};
View cam;
Relief land;
struct Sphere {
    V center;double radius;
    bool interval(V o,V d,double &a,double &b)const{
        o=o-center;double t=-o.dot(d),det=radius*radius-norm2(o+d*t);
        if(det<=0)return false;
        a=max(0.,t-sqrt(det));b=t+sqrt(det);return b>a;
    }
};
double sagitta(double r,double x,double y){return (x*x+y*y)/(r+sqrt(max(0.,r*r-x*x-y*y)));}
void initialize(int w,int samples,int key){
    W=w;H=W*5/8;spp=samples;seed=key;
    for(int i=0;i<1024*1024;i++)lut[i]=2*rnd(i)-1;
}
template<class Shader> vector<V> integrate(Shader shade){
    vector<V> frame(W*H);
    #pragma omp parallel for schedule(dynamic,2)
    for(int j=0;j<H;j++)for(int i=0;i<W;i++){
        V sum{};
        for(int k=0;k<spp;k++){
            double x=(k+.5)/spp,y=fmod(.5+k*.61803398875,1.);
            if(spp>1){x=fmod(x+rnd(j*W+i),1.);y=fmod(y+rnd((j*W+i)^0xcd12a13),1.);}
            sum=sum+shade(cam.ray(i+x,j+y));
        }
        frame[j*W+i]=sum*(1./spp);
    }
    return frame;
}
