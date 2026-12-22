// Aurora as light in the high air. Reads maps of the precipitation over the ground, follows the
// magnetic field upward from them and adds the emission along each ray of the camera.
// Settings come as numbers on standard input, see engine/aurora.py. Lengths in km.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
struct V{double x,y,z;V operator+(V o)const{return {x+o.x,y+o.y,z+o.z};}V operator*(double k)const{return {x*k,y*k,z*k};}double dot(V o)const{return x*o.x+y*o.y+z*o.z;}
 V unit()const{return *this*(1/sqrt(dot(*this)));}};
struct Map{int n;double half;vector<float> a;vector<uint8_t> busy;int m;};
vector<Map> maps;                    // Finest first.
double R,foot,lean,east,north;       // Radius, height of the maps, tilt of the field, magnetic north as a direction.
double low,stepH;int heights;vector<float> table; // Light per km and unit of flux: hard RGB, soft RGB by height.
uint32_t mixed(uint32_t x){x^=x>>16;x*=0x7feb352d;x^=x>>15;x*=0x846ca68b;x^=x>>16;return x;}
double rnd(uint32_t x){return mixed(x)/4294967296.;}
// Light from direction d, for an eye h0 km above the ground.
void look(V d,double h0,double start,float *out){
 double base=R+h0,top=R+low+stepH*(heights-1.001),b=base*d.z;
 auto reach=[&](double r){double q=b*b-base*base+r*r;return q<0?-1.:-b+sqrt(q);};
 if(b<0&&base*base-b*b<R*R)return; // The ground.
 double t=reach(R+low),end=reach(top);if(t<0)t=0;double sum[3]{};t+=start*.5;
 while(t<end){
   V p=d*t;double r=sqrt(p.x*p.x+p.y*p.y+(p.z+base)*(p.z+base)),h=r-R,flat=hypot(p.x,p.y);
   double way=atan2(flat,p.z+base)*R,ux=flat>1e-9?p.x/flat*way:0,uy=flat>1e-9?p.y/flat*way:0;
   double n=ux*east+uy*north+(h-foot)*lean,e=ux*north-uy*east;
   const Map *m=nullptr;for(auto &q:maps)if(max(abs(n),abs(e))<q.half*.995){m=&q;break;}
   double wide=max(m==&maps[0]?.35:.9,t*.0016),step=wide;
   if(m){
     int i=(e/m->half+1)*.5*m->m,j=(n/m->half+1)*.5*m->m;
     if(!m->busy[size_t(j)*m->m+i])step=max(step,m->half/m->m*1.2);
     else{
       double u=(e/m->half+1)*.5*m->n-.5,v=(n/m->half+1)*.5*m->n-.5;int I=clamp(int(u),0,m->n-2),J=clamp(int(v),0,m->n-2);u-=I;v-=J;
       const float *a=&m->a[(size_t(J)*m->n+I)*2],*c=a+size_t(m->n)*2;double q[2];
       for(int k=0;k<2;k++)q[k]=(a[k]*(1-u)+a[k+2]*u)*(1-v)+(c[k]*(1-u)+c[k+2]*u)*v;
       double y=clamp((h-low)/stepH,0.,heights-1.001);int Y=y;y-=Y;const float *s=&table[Y*6];
       for(int k=0;k<3;k++)sum[k]+=step*(q[0]*(s[k]*(1-y)+s[k+6]*y)+q[1]*(s[k+3]*(1-y)+s[k+9]*y));
     }
   }
   t+=step;
 }
 for(int k=0;k<3;k++)out[k]+=sum[k];
}
int main(int argc,char **argv){
 if(argc!=3)return 1;string folder=argv[1];
 int W,H,spp,dw,dh,count;double az,el,fov,eye;cin>>W>>H>>spp>>dw>>dh>>az>>el>>fov>>eye>>R>>foot>>lean>>east>>north>>low>>stepH>>heights>>count;
 auto read=[&](string name,vector<float> &a,size_t n){a.resize(n);FILE *f=fopen((folder+"/"+name).c_str(),"rb");if(!f||fread(a.data(),4,n,f)!=n)exit(2);fclose(f);};
 read("table",table,size_t(heights)*6);
 for(int k=0;k<count;k++){
   Map m;cin>>m.n>>m.half;read("map"+to_string(k),m.a,size_t(m.n)*m.n*2);m.m=128;m.busy.assign(m.m*m.m,0);
   for(int j=0;j<m.n;j++)for(int i=0;i<m.n;i++)if(m.a[(size_t(j)*m.n+i)*2]+m.a[(size_t(j)*m.n+i)*2+1]>2e-4){
     int a=i*m.m/m.n,b=j*m.m/m.n;for(int q=max(0,b-1);q<=min(m.m-1,b+1);q++)for(int p=max(0,a-1);p<=min(m.m-1,a+1);p++)m.busy[q*m.m+p]=1;}
   maps.push_back(move(m));
 }
 const double rad=M_PI/180;az*=rad;el*=rad;double px=2*tan(fov*rad/2)/W;
 V F{sin(az)*cos(el),cos(az)*cos(el),sin(el)},A{cos(az),-sin(az),0},U{-sin(az)*sin(el),-cos(az)*sin(el),cos(el)};
 vector<float> out(size_t(W)*H*3+size_t(dw)*dh*3);
 #pragma omp parallel for schedule(dynamic,2)
 for(int j=0;j<H;j++)for(int i=0;i<W;i++){
   float *o=&out[(size_t(j)*W+i)*3];uint32_t s=mixed(j*W+i);
   for(int q=0;q<spp;q++){double u=(q+rnd(s+q))/spp,v=rnd(s+77+q);look((F+A*((i+u-.5*W)*px)+U*((.5*H-j-v)*px)).unit(),eye,rnd(s+991+q),o);}
   for(int k=0;k<3;k++)o[k]/=spp;
 }
 #pragma omp parallel for schedule(dynamic,2)
 for(int j=0;j<dh;j++)for(int i=0;i<dw;i++){
   float *o=&out[(size_t(W)*H+size_t(j)*dw+i)*3];
   for(int q=0;q<4;q++){double a=2*M_PI*(i+(q&1)*.5+.25)/dw,b=M_PI*((j+(q>>1)*.5+.25)/dh-.5);look({sin(a)*cos(b),cos(a)*cos(b),sin(b)},eye,.5,o);}
   for(int k=0;k<3;k++)o[k]/=4;
 }
 FILE *f=fopen(argv[2],"wb");return !f||fwrite(out.data(),4,out.size(),f)!=out.size()||fclose(f);
}
