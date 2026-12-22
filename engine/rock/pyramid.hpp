#pragma once
// Square height grids around the camera, each half as fine and twice as wide as the one inside it.
// Every grid also keeps the highest point of ever larger squares, so that a ray skips empty air.
// That makes thousands of rays per pixel row affordable: shadows, and light from the sky and the ground around.
#include "basics.hpp"
namespace terra{
struct Pyramid{
 struct Level{int n;double step,half;std::vector<float> z,extra;std::vector<uint8_t> rock;std::vector<std::vector<float>> top;std::vector<int> size;};
 std::vector<Level> levels; // Finest first.
 double reach=0;
 const Level &around(double x,double y)const{double r=std::max(std::abs(x),std::abs(y));for(auto &l:levels)if(r<l.half)return l;return levels.back();}
 static double flat(const Level &l,double x,double y){
   double u=std::clamp(x/l.step+l.n/2,0.,l.n-1.001),v=std::clamp(y/l.step+l.n/2,0.,l.n-1.001);int i=u,j=v;u-=i;v-=j;
   const float *p=&l.z[size_t(j)*l.n+i];return lerp(lerp(p[0],p[1],u),lerp(p[l.n],p[l.n+1],u),v);
 }
 // Smooth curve through the grid points, for normals and for finer levels.
 static double curve(const Level &l,double x,double y,double *gx=nullptr,double *gy=nullptr,bool extra=false){
   const std::vector<float> &grid=extra?l.extra:l.z;
   double u=std::clamp(x/l.step+l.n/2,1.,l.n-2.001),v=std::clamp(y/l.step+l.n/2,1.,l.n-2.001);int i=u,j=v;u-=i;v-=j;
   auto weigh=[](double t,double *w,double *d){
     w[0]=.5*t*(-1+t*(2-t));w[1]=1+.5*t*t*(3*t-5);w[2]=.5*t*(1+t*(4-3*t));w[3]=.5*t*t*(t-1);
     d[0]=.5*(-1+t*(4-3*t));d[1]=.5*t*(9*t-10);d[2]=.5*(1+t*(8-9*t));d[3]=.5*t*(3*t-2);};
   double a[4],da[4],b[4],db[4],z=0,X=0,Y=0;weigh(u,a,da);weigh(v,b,db);
   for(int q=0;q<4;q++){const float *p=&grid[size_t(j+q-1)*l.n+i-1];
     double s=a[0]*p[0]+a[1]*p[1]+a[2]*p[2]+a[3]*p[3],t=da[0]*p[0]+da[1]*p[1]+da[2]*p[2]+da[3]*p[3];z+=b[q]*s;X+=b[q]*t;Y+=db[q]*s;}
   if(gx){*gx=X/l.step;*gy=Y/l.step;}
   return z;
 }
 double height(double x,double y)const{return flat(around(x,y),x,y);}
 double rock(double x,double y)const{
   const Level &l=around(x,y);double u=std::clamp(x/l.step+l.n/2,0.,l.n-1.001),v=std::clamp(y/l.step+l.n/2,0.,l.n-1.001);int i=u,j=v;u-=i;v-=j;
   const uint8_t *p=&l.rock[size_t(j)*l.n+i];return lerp(lerp(p[0],p[1],u),lerp(p[l.n],p[l.n+1],u),v)/255.;
 }
 P normal(double x,double y,double foot)const{ // foot: the width of a pixel on the ground.
   size_t k=0;double r=std::max(std::abs(x),std::abs(y));while(k+1<levels.size()&&(r>=levels[k].half||levels[k].step<.6*foot))k++;
   double a,b;curve(levels[k],x,y,&a,&b);return P{float(-a),float(-b),1}.unit();
 }
 // Fill from coarse to fine. base(x, y) is the measured height. detail(level, coarser level or null, x, y, extra, rock)
 // starts with the invented relief of the coarser level and adds the sizes that this one can hold.
 // finish(x, y, step, z, rock) adds whole landforms, computed afresh for every grid so that their edges stay sharp.
 struct Plain{void operator()(double,double,double,double&,double&)const{}};
 template<class B,class D,class F=Plain> void build(double first,int n,double wide,B base,D detail,F finish={}){
   int count=1;for(double h=first*(n/2-1);h<wide;h*=2)count++;
   levels.resize(count);
   for(int k=count-1;k>=0;k--){
     Level &l=levels[k];l.n=n;l.step=first*std::pow(2.,k);l.half=l.step*(n/2-1);l.z.resize(size_t(n)*n);l.extra.resize(l.z.size());l.rock.resize(l.z.size());
     const Level *outer=k+1<count?&levels[k+1]:nullptr;
     #pragma omp parallel for schedule(dynamic,8)
     for(int j=0;j<n;j++)for(int i=0;i<n;i++){
       double x=(i-n/2)*l.step,y=(j-n/2)*l.step,more=outer?curve(*outer,x,y,nullptr,nullptr,true):0,rock=0;detail(l,outer,x,y,more,rock);
       double z=base(x,y)+more;finish(x,y,l.step,z,rock);double r=std::max(std::abs(x),std::abs(y))/l.half;
       if(outer&&r>.86)z=lerp(z,flat(*outer,x,y),ease(.86,.985,r)); // No step at the seam.
       size_t q=size_t(j)*n+i;l.z[q]=z;l.extra[q]=more;l.rock[q]=uint8_t(255*clip(rock)+.5);
     }
   }
   for(auto &l:levels)std::vector<float>().swap(l.extra);
   index();reach=levels.back().half*.999;
 }
 void index(){
   #pragma omp parallel for schedule(dynamic,1)
   for(int k=0;k<int(levels.size());k++){
     Level &l=levels[k];l.top.clear();l.size.clear();int m=l.n-1;
     while(m>=1){
       std::vector<float> t(size_t(m)*m);const std::vector<float> *below=l.top.empty()?nullptr:&l.top.back();int w=below?l.size.back():0;
       for(int j=0;j<m;j++)for(int i=0;i<m;i++){
         float v;
         if(!below){const float *p=&l.z[size_t(j)*l.n+i];v=std::max({p[0],p[1],p[l.n],p[l.n+1]});}
         else{int a=std::min(2*i+1,w-1),b=std::min(2*j+1,w-1);const auto &q=*below;v=std::max({q[size_t(2*j)*w+2*i],q[size_t(2*j)*w+a],q[size_t(b)*w+2*i],q[size_t(b)*w+a]});}
         t[size_t(j)*m+i]=v;
       }
       l.top.push_back(std::move(t));l.size.push_back(m);if(m==1)break;m=(m+1)/2;
     }
   }
 }
 // Distance along the ray to the ground, or -1. Coordinates are relative to the camera foot.
 double trace(double ox,double oy,double oz,double dx,double dy,double dz,double far,double t=0)const{
   auto K=[](double a){return std::abs(a)<1e-12?(a<0?-1e-12:1e-12):a;};
   const double qx=K(dx),qy=K(dy);double begin=std::max(std::abs(ox+qx*t),std::abs(oy+qy*t));
   for(const Level &l:levels){
     if(begin>=l.half)continue;
     double end=std::min({((qx>0?l.half:-l.half)-ox)/qx,((qy>0?l.half:-l.half)-oy)/qy,far});if(end<=t)continue;
     const double shift=l.step*(l.n/2);int k=std::min<int>(l.size.size()-1,4),guard=0;
     while(t<end&&guard++<20000){
       double wide=l.step*(1<<k),u=(ox+qx*t+shift)/wide,v=(oy+qy*t+shift)/wide;
       int m=l.size[k],i=std::clamp(int(std::floor(u+(qx>0?1e-7:-1e-7))),0,m-1),j=std::clamp(int(std::floor(v+(qy>0?1e-7:-1e-7))),0,m-1);
       double next=std::min({((i+(qx>0))*wide-shift-ox)/qx,((j+(qy>0))*wide-shift-oy)/qy,end});
       if(next<=t)next=t+std::max(1e-9*wide,t*1e-12)+1e-7*wide;
       if(oz+std::min(dz*t,dz*next)>l.top[k][size_t(j)*m+i]){
         t=next;if(k+1<int(l.size.size())&&((qx>0?i&1:!(i&1))||(qy>0?j&1:!(j&1))))k++;continue;}
       if(k){k--;continue;}
       // One square is a bilinear patch, so the gap along the ray is a parabola with an exact root.
       const float *p=&l.z[size_t(j)*l.n+i];double z0=p[0],a=p[1]-z0,b=p[l.n]-z0,c=p[l.n+1]-p[1]-b;
       double x0=(ox+qx*t+shift)/l.step-i,y0=(oy+qy*t+shift)/l.step-j,ex=qx/l.step,ey=qy/l.step;
       double A=-c*ex*ey,B=dz-a*ex-b*ey-c*(x0*ey+y0*ex),C=oz+dz*t-z0-a*x0-b*y0-c*x0*y0,span=next-t;
       if(C<=0)return t;
       double hit=-1;
       if(std::abs(A)<1e-14*std::max(1.,std::abs(B))){if(B<0)hit=-C/B;}
       else{double D=B*B-4*A*C;if(D>=0){double s=std::sqrt(D),q=-.5*(B+(B<0?-s:s)),r1=q/A,r2=q!=0?C/q:-1;if(r1>r2)std::swap(r1,r2);hit=r1>=0?r1:r2;}}
       if(hit>=0&&hit<=span*1.0000001)return t+hit;
       t=next;
     }
     if(t>=far)return -1;
   }
   return -1;
 }
};
}
