#include "../../engine/closeup/camera.hpp"
#include <cassert>
int main(){
    initialize(800,2,123);
    cam.aim({0,0,1},43,17,-32,69);
    assert(norm2(cam.ray(400,250)-direction(43,17))<1.e-22);
    assert(abs(cam.up.dot(cam.right))<1.e-12);
    assert(abs(acos(cam.f.dot(cam.ray(0,250)))/rad-34.5)<1.e-9);
    Sphere body{{0,0,0},2.};
    double near,far;
    assert(body.interval({0,-6,0},{0,1,0},near,far)&&near==4&&far==8);
    assert(!body.interval({0,-6,0},{1,0,0},near,far));
    land.build(5,32,0,0,[](double x,double y){return x==9?3.:0.;});
    double t=land.hit({-1,4,2},{1,0,0});
    assert(abs(t-(9.+2./3.))<1.e-6);
    assert(land.hit({0,5,4},{1,0,0})<0);
    assert(abs(land.hit({9,6,9},{0,0,-1})-6.)<1.e-6);
    // Compare against a brute force test of every triangular facet.
    land.build(4,16,0,0,[](double x,double y){return noise(x*.46,y*.64)*2.1;});
    for(int k=0;k<256;k++){
        V o{-1.+16*rnd(k),-1.+16*rnd(k+271),2.4};
        V d=direction(360*rnd(k+541),-80*rnd(k+1111));
        double exact=1.e10;
        auto point=[](int x,int y){return V{double(x),double(y),land.at(x,y)};};
        auto test=[&](V a,V b,V c){
            V e=b-a,f=c-a,p=cross3(d,f);double det=e.dot(p);
            if(abs(det)<1.e-14)return;
            V u=o-a,q=cross3(u,e);
            double alpha=u.dot(p)/det,beta=d.dot(q)/det,t=f.dot(q)/det;
            if(alpha>=0&&beta>=0&&alpha+beta<=1&&t>0)exact=min(t,exact);
        };
        for(int i=0;i<16;i++)for(int j=0;j<16;j++){
            test(point(i,j),point(i+1,j),point(i,j+1));
            test(point(i+1,j+1),point(i,j+1),point(i+1,j));
        }
        double got=land.hit(o,d);
        assert(exact==1.e10?got<0:abs(exact-got)<1.e-6);
    }
}
