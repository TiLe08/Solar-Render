// Independent full-grid projection test. No image, raster mask, or RNG sampling.
// Uses the same scene inputs as flood.cpp. Counts all vertices of sheet
// triangles that can lie between launch and the receiving water, including
// a conservative margin below the pool. Dry slots are intentionally retained.
#include "camera.hpp"
namespace noto {
int check(){
 setup();
 double x0=W,y0=H,x1=0,y1=0,d0=1e9,d1=0;
 int total=0,inside=0;
 for(int i=0;i<=2870;i++){
   double v=mix(leftBank,rightBank,i/2870.);
   double start=lip(v);
   for(int j=0;j<=394;j++){
     double u=start+j*1.99;
     double z=water(u,v);
     V r=V{u,-v,z}-camera;
     double depth=r.dot(forward);
     double x=W/2.+r.dot(right)/(depth*px);
     double y=H/2.-r.dot(top)/(depth*px);
     x0=min(x0,x);y0=min(y0,y);x1=max(x1,x);y1=max(y1,y);
     d0=min(d0,r.len());d1=max(d1,r.len());
     total++;if(depth>0&&x>=0&&x<W&&y>=0&&y<H)inside++;
     if(z<pool(u,v)-28)break;
   }
 }
 printf("{\"total\":%d,\"inside\":%d,\"extent_px\":[%.2f,%.2f,%.2f,%.2f],\"slant_distance_m\":[%.2f,%.2f]}\n",
    total,inside,x0,y0,x1,y1,d0,d1);
 return total==inside?0:1;
}
}
int main(){return noto::check();}
