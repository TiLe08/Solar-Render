// Sunlight scattered by volcanic plumes of a moon without air, along each ray of a camera on its ground.
// The density of each plume comes as a table by height and distance from the vent. See engine/plume.py. Lengths in km.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
struct V{double x,y,z;V operator+(V o)const{return {x+o.x,y+o.y,z+o.z};}V operator-(V o)const{return {x-o.x,y-o.y,z-o.z};}V operator*(double k)const{return {x*k,y*k,z*k};}
 double dot(V o)const{return x*o.x+y*o.y+z*o.z;}double len()const{return sqrt(dot(*this));}V unit()const{return *this*(1/len());}V cross(V o)const{return {y*o.z-z*o.y,z*o.x-x*o.z,x*o.y-y*o.x};}};
uint32_t mixed(uint32_t x){x^=x>>16;x*=0x7feb352d;x^=x>>15;x*=0x846ca68b;x^=x>>16;return x;}
double rnd(uint32_t x){return mixed(x)/4294967296.;}
float lut[1<<18]; // 64 x 64 x 64 random values.
double corner(int i,int j,int k,uint32_t s){uint32_t q=s*2654435761u;return lut[(((i+(q>>8))&63)<<12)|(((j+(q>>14))&63)<<6)|((k+(q>>20))&63)];}
double noise(V p,uint32_t s){
 int i=floor(p.x),j=floor(p.y),k=floor(p.z);double f=p.x-i,g=p.y-j,h=p.z-k,sum=0;f=f*f*(3-2*f);g=g*g*(3-2*g);h=h*h*(3-2*h);
 for(int c=0;c<8;c++)sum+=corner(i+(c&1),j+((c>>1)&1),k+(c>>2),s)*((c&1)?f:1-f)*((c&2)?g:1-g)*((c&4)?h:1-h);return sum*2.6;
}
struct Plume{V at,e1,e2;double strength,high,wide,depth,forward,fine,albedo,streams,r,g,b;int nz,nt,table;};
int main(int argc,char **argv){
 if(argc!=3)return 1;string folder=argv[1];int W,H,spp,count,kinds;uint32_t seed;double px,R;V eye,F,A,U,sun;
 cin>>W>>H>>spp>>seed>>px>>R;for(V *v:{&eye,&F,&A,&U})cin>>v->x>>v->y>>v->z;
 cin>>sun.x>>sun.y>>sun.z>>kinds>>count;
 vector<vector<float>> tables(kinds);vector<Plume> all(count);
 for(int k=0;k<kinds;k++){size_t n;cin>>n;tables[k].resize(n);FILE *f=fopen((folder+"/table"+to_string(k)).c_str(),"rb");if(!f||fread(tables[k].data(),4,n,f)!=n)return 2;fclose(f);}
 for(auto &p:all){cin>>p.at.x>>p.at.y>>p.at.z>>p.strength>>p.high>>p.wide>>p.depth>>p.forward>>p.fine>>p.albedo>>p.streams>>p.r>>p.g>>p.b>>p.nz>>p.nt>>p.table;
   p.e1=p.at.cross({.3,.5,.81}).unit();p.e2=p.at.cross(p.e1);}
 for(int k=0;k<1<<18;k++)lut[k]=2*rnd(k)-1;
 vector<float> out(size_t(W)*H*4);
 #pragma omp parallel for schedule(dynamic,2)
 for(int j=0;j<H;j++)for(int i=0;i<W;i++){
   double sum[4]{};uint32_t s=mixed(mixed(j*W+i)+seed);
   for(int q=0;q<spp;q++){
     V d=(F+A*((i+(q+rnd(s+q))/spp-.5*W)*px)+U*((.5*H-j-rnd(s+50+q))*px)).unit();double c=d.dot(sun),L[3]{},T=0;
     double b=eye.dot(d),e2=eye.dot(eye),low=b*b-e2+R*R*.9999,ground=low>0&&b<0&&e2>R*R*1.0001?-b-sqrt(low):1e30;
     for(int k=0;k<count;k++){
       auto &p=all[k];double out2=b*b-e2+(R+p.high)*(R+p.high);if(out2<=0)continue;double end=min(ground,-b+sqrt(out2)),size=hypot(p.wide*R,p.high);
       V to=p.at*(R+p.high*.45)-eye;double m=d.dot(to),off=sqrt(max(0.,to.dot(to)-m*m));if(off>size)continue;
       double half=sqrt(size*size-off*off),a=max(0.,m-half),z=min(end,m+half);if(z<=a)continue;
       {// Narrow jets: only where the ray comes close to the axis.
         V n=d.cross(p.at),o=p.at*R-eye;double l=n.len(),reach=p.wide*(R+p.high);if(l>1e-6){if(abs(o.dot(n))/l>reach)continue;
           double near=o.cross(p.at).dot(n)/(l*l),w=reach/l;a=max(a,near-w);z=min(z,near+w);if(z<=a)continue;}
       }
       const int n=count>4?64:140;double step=(z-a)/n,lit=0,sumAll=0,shake=rnd(s+900+q*97+k);const float *grid=tables[p.table].data();
       for(int w=0;w<n;w++){
         V x=d*(a+(w+shake)*step)+eye;double r=x.len(),h=(r-R)/p.high;if(h<=0||h>=1)continue;
         double arc=acos(clamp(x.dot(p.at)/r,-1.,1.))/p.wide;if(arc>=1)continue;
         double zz=clamp(h*p.nz-.5,0.,p.nz-1.001),tt=clamp(arc*p.nt-.5,0.,p.nt-1.001);int I=zz,J=tt;zz-=I;tt-=J;const float *g=grid+size_t(I)*p.nt+J;
         double rho=(g[0]*(1-tt)+g[1]*tt)*(1-zz)+(g[p.nt]*(1-tt)+g[p.nt+1]*tt)*zz;if(rho*step*p.depth*p.strength<2e-7)continue;
         // Streams from uneven parts of the vent stay streams all the way up and come down as curtains.
         double u=x.dot(p.e1),v=x.dot(p.e2),l=max(1e-9,hypot(u,v)),soft=min(1.,arc*25);V y{u/l*3*soft+7,v/l*3*soft+7,arc*2.2-h*1.1+k*3.1};
         double rough=.55*noise(y,seed+k)+.42*noise({y.x*2.7+3,y.y*2.7,y.z*2.7},seed+k+100)+.34*noise({y.x*6.5+9,y.y*6.5,y.z*4.2},seed+k+200)+.22*noise({y.x*15+9,y.y*15,y.z*8},seed+k+300);
         rho*=exp(p.streams*1.3*rough*min(1.,arc*arc*30)-.3*p.streams*p.streams)*step*p.depth*p.strength;
         double along=x.dot(sun);sumAll+=rho;if(along>0||r*r-along*along>R*R)lit+=rho;
       }
       if(sumAll<1e-12)continue;
       double f=p.forward,phase=(1-p.fine)*(1-f*f)/pow(1+f*f-2*f*c,1.5)+p.fine*.75*(1+c*c),l=(1-exp(-sumAll))*lit/sumAll*phase*p.albedo/4;
       L[0]+=l*p.r;L[1]+=l*p.g;L[2]+=l*p.b;T+=sumAll;
     }
     for(int k=0;k<3;k++)sum[k]+=L[k];sum[3]+=exp(-T);
   }
   for(int k=0;k<4;k++)out[(size_t(j)*W+i)*4+k]=sum[k]/spp;
 }
 FILE *f=fopen(argv[2],"wb");return !f||fwrite(out.data(),4,out.size(),f)!=out.size()||fclose(f);
}
