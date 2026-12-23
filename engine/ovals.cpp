// Aurora of a giant planet along each ray of a spacecraft camera. Maps around both poles give the light by place,
// two layers with different fall-off give it by height. See engine/ovals.py. Lengths in km.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
struct V{double x,y,z;V operator+(V o)const{return {x+o.x,y+o.y,z+o.z};}V operator*(double k)const{return {x*k,y*k,z*k};}double dot(V o)const{return x*o.x+y*o.y+z*o.z;}V unit()const{return *this*(1/sqrt(dot(*this)));}};
uint32_t mixed(uint32_t x){x^=x>>16;x*=0x7feb352d;x^=x>>15;x*=0x846ca68b;x^=x>>16;return x;}
double rnd(uint32_t x){return mixed(x)/4294967296.;}
int main(int argc,char **argv){
 if(argc!=3)return 1;string folder=argv[1];int W,H,spp,n;double px,a,c,reach,bottom,scale,haze,low[3],high[3];V eye,F,A,U;
 cin>>W>>H>>spp>>px>>a>>c;for(V *v:{&eye,&F,&A,&U})cin>>v->x>>v->y>>v->z;cin>>n>>reach>>bottom>>scale>>haze;for(double &v:low)cin>>v;for(double &v:high)cin>>v;if(!cin)return 2;
 vector<float> maps[2];const int m=128;vector<uint8_t> busy[2];
 for(int k=0;k<2;k++){maps[k].resize(size_t(n)*n*2);FILE *f=fopen((folder+"/map"+to_string(k)).c_str(),"rb");if(!f||fread(maps[k].data(),4,maps[k].size(),f)!=maps[k].size())return 3;fclose(f);
   float most=0;for(float v:maps[k])most=max(most,v);busy[k].assign(m*m,0);
   for(int j=0;j<n;j++)for(int i=0;i<n;i++)if(maps[k][(size_t(j)*n+i)*2]>1e-4f*most){int p=i*m/n,q=j*m/n;for(int y=max(0,q-1);y<=min(m-1,q+1);y++)for(int x=max(0,p-1);x<=min(m-1,p+1);x++)busy[k][y*m+x]=1;}}
 const double top=bottom+6*max(scale,haze*.8),deg=180/M_PI;
 // Light per km of height, integral 1. It sets in within a few dozen km and fades upward.
 auto layer=[&](double h,double s){double r=.22*s,b=bottom-r;if(h<b)return 0.;double g=1-exp(-(h-b)/r);return g*g*exp(-(h-bottom)/s)/(s*1.0);};
 double sum1=0,sum2=0;for(double h=0;h<top;h+=2){sum1+=2*layer(h,scale);sum2+=2*layer(h,haze);}
 vector<float> out(size_t(W)*H*3);
 #pragma omp parallel for schedule(dynamic,2)
 for(int j=0;j<H;j++)for(int i=0;i<W;i++){
   double L[3]{};uint32_t s=mixed(j*W+i);
   for(int q=0;q<spp;q++){
     V d=(F+A*((i+(q+rnd(s+q))/spp-.5*W)*px)+U*((.5*H-j-rnd(s+50+q))*px)).unit();
     auto meet=[&](double h,double &t0,double &t1){double A2=(a+h)*(a+h),C2=(c+h)*(c+h),e=(d.x*d.x+d.y*d.y)/A2+d.z*d.z/C2,b=(eye.x*d.x+eye.y*d.y)/A2+eye.z*d.z/C2,k=(eye.x*eye.x+eye.y*eye.y)/A2+eye.z*eye.z/C2-1,v=b*b-e*k;if(v<0)return false;v=sqrt(v);t0=(-b-v)/e;t1=(-b+v)/e;return true;};
     double t,end,g0,g1;if(!meet(top,t,end)||end<=0)continue;t=max(t,0.);if(meet(0,g0,g1)&&g0>0)end=min(end,g0);
     double fine=max(14.,t*px*.7);t+=fine*rnd(s+99+q);
     while(t<end){
       V p=eye+d*t;double flat=hypot(p.x,p.y),r=sqrt(flat*flat+p.z*p.z);int k=p.z<0;double colat=atan2(flat,abs(p.z))*deg,step=fine;
       if(colat>reach-2){t+=max(fine,(colat-reach+2)/deg*r*.5);continue;}
       double sn=p.z/r,cs=flat/r,ground=1/sqrt(cs*cs/(a*a)+sn*sn/(c*c)),h=r-ground;
       // Field lines lean: higher up the light stands closer to the equator than its foot.
       double foot=asin(min(1.,sin(colat/deg)*sqrt(ground/r)))*deg,x=foot*p.x/max(1e-9,flat),y=foot*p.y/max(1e-9,flat);
       double u=(x/reach+1)*.5*n-.5,v=(y/reach+1)*.5*n-.5;int I=clamp(int(u),0,n-2),J=clamp(int(v),0,n-2);
       if(!busy[k][size_t(J*m/n)*m+I*m/n])step=max(step,reach/deg*a*2/m*.4);
       else if(h>0){u-=I;v-=J;const float *e=&maps[k][(size_t(J)*n+I)*2],*w=e+size_t(n)*2;double f[2];for(int z=0;z<2;z++)f[z]=(e[z]*(1-u)+e[z+2]*u)*(1-v)+(w[z]*(1-u)+w[z+2]*u)*v;
         double one=f[0]*layer(h,scale)/sum1*step,two=f[1]*layer(h,haze)/sum2*step,mix=clamp((h-bottom)/(3*scale),0.,1.);for(int z=0;z<3;z++)L[z]+=(one+two)*(low[z]*(1-mix)+high[z]*mix);}
       t+=step;
     }
   }
   for(int z=0;z<3;z++)out[(size_t(j)*W+i)*3+z]=L[z]/spp;
 }
 FILE *f=fopen(argv[2],"wb");return !f||fwrite(out.data(),4,out.size(),f)!=out.size()||fclose(f);
}
