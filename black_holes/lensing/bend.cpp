#define main solar_main
#include "engine/render.cpp"
#undef main
#include "black_holes/last_sky/optics.hpp"
#include <cassert>
namespace giant {
using fall::RGB;
vector<RGB> pixels;
V spectra[6001];
double rg,ds,rs,hp,teff;
double r,thetaE,bcrit;
int L;
vector<RGB> surface;
double granules(V x){
 // Turbulently displaced cellular field. Narrower, cooler intergranular lanes.
 double a=vol(x*.72,4),b=vol(x*1.03+V{46,8,7},4);
 x=x+V{a,b,vol(x*1.22+V{6,3,44},4)}*.48;
 int i=floor(x.x),j=floor(x.y),k=floor(x.z);
 double p=5,q=5,h=0;
 for(int u=i-1;u<=i+1;u++)for(int v=j-1;v<=j+1;v++)for(int w=k-1;w<=k+1;w++){
   uint32_t id=hash32(712693u*u+3517u*v+371850233u*w);
   V d=x-V{u+.04+.92*rnd(id),v+.04+.92*rnd(id+1),w+.04+.92*rnd(id+2)};
   double f=d.dot(d);
   if(f<p){q=p;p=f;h=rnd(id+3)-.5;}else q=min(q,f);
 }
 double edge=sqrt(q)-sqrt(p);
 double lane=exp(-sq(edge/.124));
 return (.322-lane)*.103+.028*h+.033*a+.021*b+.026*vol(x*3.1,4)+.007*(.27-p);
}
void star(int dim){
 L=dim;surface.resize(L*L);
 const double size=rs/(12*hp);
 double mean=0,ms=0,n=0;
 #pragma omp parallel for reduction(+:mean,ms,n) schedule(dynamic,8)
 for(int j=0;j<L;j++) for(int i=0;i<L;i++){
  double x=(i+.5-.5*L)*(2.04/L),y=(j+.5-.5*L)*(2.04/L),d2=x*x+y*y;
  if(d2>1.035)continue;
  double mu=sqrt(max(0.,1-d2));
  V p={x,y,mu};
  double f=granules(p*size)+.014*vol(p*13.8,5)+.007*vol(p*6.,5);
  double optical=(sqrt(d2)-1)*rs/hp;
  double alpha=1-exp(-exp(clamp(-optical,-30.,20.)));
  double T=teff*pow(.5+.75*mu,.25)*(1.+(.5+.5*mu)*f);
  V c=spectra[clamp(int(T/sqrt(1-2/r)+.5)-2000,0,6000)]*alpha;
  surface[i+j*L]=c;
  if(mu>.98){mean+=c.y;ms+=c.y*c.y;n++;}
 }
 fprintf(stderr,"grid %d, mean G center %.4f, relative RMS %.4f\n",L,mean/n,sqrt(ms/n-sq(mean/n))/(mean/n));
}
V source(double x,double y){
 double f=L/2.04;
 x=x*f+.5*(L-1);y=y*f+.5*(L-1);
 if(x<0||y<0||x>=L-1||y>=L-1)return {};
 int i=x,j=y;const RGB *p=&surface[i+j*L];
 return mix(mix(p[0],p[1],x-i),mix(p[L],p[L+1],x-i),y-j);
}
const int N=32000;
struct Ray{double sn,cs,b;};
Ray gridR[N+1];
double da;
double phi(double a){
 // Inverse aberration: Solar Render uses a radial infaller. Angles here
 // are measured by the instantaneous local static tetrad.
 double v=sqrt(2/r);
 return fall::orbit(r,2*atan(tan(.5*a)*sqrt((1-v)/(1+v))));
}
void solve(double dist){
 r=dist/rg;
 thetaE=sqrt(4/r*ds/(ds+dist));
 bcrit=asin(sqrt(27.)*sqrt(1-2/r)/r);
 da=6*thetaE/N;
 #pragma omp parallel for
 for(int i=0;i<=N;i++){
  double a=da*i;
  if(a<.14*thetaE){gridR[i]={0.,0.,0.};continue;}
  double sweep=phi(a);
  gridR[i]={sin(sweep)*ds/rs,cos(sweep),r*sin(a)*rg/(rs*sqrt(1-2/r))};
 }
 double l=.9*thetaE,h=1.1*thetaE;
 for(int i=0;i<48;i++){
   double a=.5*(l+h);
   if(ds*sin(phi(a))+r*sin(a)*rg/sqrt(1-2/r)<0)l=a;else h=a;
 }
 fprintf(stderr,"D %.0f km, Einstein radius %.8f deg (thin %.8f), capture radius %.8f deg\n",dist,h/rad,thetaE/rad,bcrit/rad);
 assert(abs(h/thetaE-1)<.05);
}
double dx,dy,cz;
V shoot(double x,double y){
 double t=sqrt(x*x+y*y);
 double a=atan(t)/da;
 if(a<.141*thetaE/da||a>=N)return {};
 int i=a;const auto &p=gridR[i],&q=gridR[i+1];
 double u=x/t,v=y/t;
 // Resolve the centre offset along and across this ray plane. The outgoing
 // asymptote misses the origin by impact parameter b in stellar radii.
 double bx=dx*u+dy*v,by=dy*u-dx*v;
 double z=mix(p.sn,q.sn,a-i)*cz+mix(p.cs,q.cs,a-i)*bx+mix(p.b,q.b,a-i);
 if(z*z+by*by>1.034)return {};
 return source(z*u+by*v,z*v-by*u);
}
#include "print.hpp"
void frame(double fov,double cx,double cy,double x,double y,double expval){
 dx=x;dy=y;cz=sqrt(1-(dx*dx+dy*dy)*sq(rs/ds));
 double pix=2*tan(.5*rad*fov)/W;
 pixels.resize(W*H);
 #pragma omp parallel for schedule(dynamic,12)
 for(int j=0;j<H;j++)for(int i=0;i<W;i++){
  V c={};double X=i-W*.5+cx*W,Y=j-H*.5+cy*W;
  for(int s=0;s<spp;s++){
   double a=(s+.5)/spp,b=fmod(.5+s*.618033988749895,1.);
   if(spp>1){a=fmod(a+rnd(j*W+i),1.);b=fmod(b+rnd((j*W+i)^0xcd12a13),1.);}
   c=c+shoot((X+a)*pix,(Y+b)*pix);
  }
  pixels[j*W+i]=c*(1./spp);
 }
 printFrame(expval);
}
void readfile(const char* path,void* data,size_t n){
 auto f=fopen(path,"rb");if(!f||fread(data,sizeof(double),n,f)!=n){fprintf(stderr,"Cannot read %s\n",path);exit(2);}fclose(f);
}
}
int main(int argc,char** argv){
 using namespace giant;
 if(argc!=7){
  fprintf(stderr,"usage: bend WIDTH HEIGHT SPP DISTANCE_KM GRID CAMERA_FILE\n");
  return 1;
 }
 W=atoi(argv[1]);H=atoi(argv[2]);spp=atoi(argv[3]);
 int grid=atoi(argv[5]);
 double dist=atof(argv[4]);
 if(W<16||H<16||W>16384||H>16384||spp<1||spp>1024||grid<32||grid>16384)return 2;
 seed=127877;for(int i=0;i<1024*1024;i++)lut[i]=2*rnd(i)-1;
 double data[5];readfile("star.dat",data,5);
 rg=data[0];ds=data[1];rs=data[2];hp=data[3];teff=data[4];
 static_assert(sizeof(V)==3*sizeof(double));
 readfile("rgb.dat",spectra,6001*3);
 if(!(rg>0&&ds>rs&&rs>0&&hp>0&&dist>4000*rg))return 2;
 auto f=fopen(argv[6],"r");
 if(!f){perror(argv[6]);return 2;}
 solve(dist);star(grid);
 double fov,cx,cy,x,y,e;
 int count=0,fields;
 while((fields=fscanf(f,"%lf%lf%lf%lf%lf%lf",&fov,&cx,&cy,&x,&y,&e))!=EOF){
  if(fields!=6||!(fov>0&&fov<180&&e>0&&hypot(x,y)*rs<ds))return 2;
  frame(fov,cx,cy,x,y,e);
  count++;
 }
 fclose(f);
 return count>0&&fflush(stdout)==0&&!ferror(stdout)?0:2;
}
