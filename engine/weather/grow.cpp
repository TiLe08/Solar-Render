// Grows clouds from warm, moist air, so that their shapes come from the physics of convection and not from a noise function.
//
//   grow CASE NX NY NZ CELL_M MINUTES EVERY_MIN SEED OUT      CASE: fair, congestus, storm, calm-storm (weak wind: upright, with a round anvil)
//
// Moist air on a staggered grid, sound waves filtered out (anelastic). Heat and water ride along with the air,
// vapor condenses as soon as the air is saturated and gives off its heat, drops merge to rain after Kessler (1969).
// The storm starts from the sounding of Weisman and Klemp (1982). Sides are periodic, top and bottom closed.
// Writes the condensed water in g/kg as raw floats, one file per snapshot: OUT-MINUTES.f32
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>
using std::vector;using C=std::complex<float>;
static int nx,ny,nz;static float dx;
static inline size_t at(int i,int j,int k){return (size_t(k)*ny+j)*nx+i;}
static inline float mix(float a,float b,float t){return a+(b-a)*t;}
static inline float clamp(float x,float a,float b){return std::min(b,std::max(a,x));}
constexpr float G=9.81f,CP=1004,RD=287,LV=2.5e6f,LS=2.83e6f;
struct Base{vector<float> th,qv,pi,p,rho,rhow,u,v;} base;

static float saturated(float T,float p){ // Mixing ratio. Over ice when cold.
 float w=100*6.112f*std::exp(17.67f*(T-273.15f)/(T-29.65f)),i=100*6.112f*std::exp(22.46f*(T-273.15f)/(T-.53f)),f=clamp((T-238)/25,0,1),e=std::min(.5f*p,mix(i,w,f));
 return .622f*e/(p-e);
}
static float heat(float T){return mix(LS,LV,clamp((T-238)/25,0,1));}
// Split total water into vapor and cloud. tl: potential temperature the air would have with all cloud evaporated.
static inline float condense(float tl,float qt,int k,float &th){
 float pi=base.pi[k],T=tl*pi,L=heat(T);if(qt<=saturated(T,base.p[k])){th=tl;return 0;}
 float q=0;for(int n=0;n<4;n++){float t=tl*pi+L/CP*q,s=saturated(t,base.p[k]),slope=s*L/(461.5f*t*t);q=std::max(0.f,q-(q-(qt-s))/(1+slope*L/CP));}
 th=tl+L/(CP*pi)*q;return q;
}
// Fast Fourier transform of a line, length a power of two.
struct Fft{int n;vector<C> w;vector<int> r;
 Fft(int n):n(n),w(n/2),r(n){for(int i=0;i<n/2;i++)w[i]=std::polar(1.f,float(-2*M_PI*i/n));int b=0;while((1<<b)<n)b++;for(int i=0;i<n;i++){int x=0;for(int k=0;k<b;k++)if(i>>k&1)x|=1<<(b-1-k);r[i]=x;}}
 void go(C *a,bool back)const{for(int i=0;i<n;i++)if(i<r[i])std::swap(a[i],a[r[i]]);
   for(int l=2;l<=n;l*=2){int h=l/2,s=n/l;for(int i=0;i<n;i+=l)for(int j=0;j<h;j++){C t=back?std::conj(w[j*s]):w[j*s];C o=a[i+j+h];C v(o.real()*t.real()-o.imag()*t.imag(),o.real()*t.imag()+o.imag()*t.real());a[i+j+h]=a[i+j]-v;a[i+j]+=v;}}}
};
static void plane(vector<C> &a,const Fft &fx,const Fft &fy,bool back){
 #pragma omp parallel
 {vector<C> line(size_t(ny)*8);
 #pragma omp for
 for(int k=0;k<nz;k++){C *p=&a[at(0,0,k)];for(int j=0;j<ny;j++)fx.go(p+size_t(j)*nx,back);
   for(int i=0;i<nx;i+=8){for(int j=0;j<ny;j++)for(int q=0;q<8;q++)line[q*ny+j]=p[size_t(j)*nx+i+q];for(int q=0;q<8;q++)fy.go(&line[q*ny],back);for(int j=0;j<ny;j++)for(int q=0;q<8;q++)p[size_t(j)*nx+i+q]=line[q*ny+j];}}}
}
// Trilinear value at a place in cells. low and high receive the extremes of the eight neighbors.
static inline float sample(const vector<float> &f,float x,float y,float z,float *low=nullptr,float *high=nullptr){
 z=clamp(z,0,nz-1.001f);float X=std::floor(x),Y=std::floor(y);int k=int(z);float u=x-X,v=y-Y,w=z-k;int i=int(X)&(nx-1),j=int(Y)&(ny-1),I=(i+1)&(nx-1),J=(j+1)&(ny-1);
 const float *a=&f[at(0,j,k)],*b=&f[at(0,J,k)],*c=&f[at(0,j,k+1)],*d=&f[at(0,J,k+1)];
 float q[8]={a[i],a[I],b[i],b[I],c[i],c[I],d[i],d[I]};
 if(low){*low=q[0];*high=q[0];for(int n=1;n<8;n++){*low=std::min(*low,q[n]);*high=std::max(*high,q[n]);}}
 return mix(mix(mix(q[0],q[1],u),mix(q[2],q[3],u),v),mix(mix(q[4],q[5],u),mix(q[6],q[7],u),v),w);
}
static vector<float> U,V,W; // On the west, south and lower face of each cell.
static void wind(float x,float y,float z,float &a,float &b,float &c){a=sample(U,x+.5f,y,z);b=sample(V,x,y+.5f,z);c=z<-.5f?0:sample(W,x,y,z+.5f);}
// Carries fields along with the wind: back and forth, which cancels most of the smearing, then limited to old values.
static void carry(vector<vector<float>*> fields,float ox,float oy,float oz,float dt){
 size_t n=U.size();static vector<float> X,Y,Z;X.resize(n);Y.resize(n);Z.resize(n);float s=dt/dx;static vector<float> px,py,pz;px.resize(n);py.resize(n);pz.resize(n);
 #pragma omp parallel for
 for(int k=0;k<nz;k++)for(int j=0;j<ny;j++)for(int i=0;i<nx;i++){
   float x=i-ox,y=j-oy,z=k-oz,a,b,c,A,B,D;wind(x,y,z,a,b,c);wind(x-.5f*s*a,y-.5f*s*b,z-.5f*s*c,A,B,D);size_t q=at(i,j,k);
   X[q]=i-s*A;Y[q]=j-s*B;Z[q]=k-s*D;px[q]=i+s*A;py[q]=j+s*B;pz[q]=k+s*D;}
 for(auto *f:fields){static vector<float> g,h;g.resize(n);h.resize(n);
   #pragma omp parallel for
   for(int k=0;k<nz;k++)for(size_t q=at(0,0,k);q<at(0,0,k+1);q++)g[q]=sample(*f,X[q],Y[q],Z[q]);
   #pragma omp parallel for
   for(int k=0;k<nz;k++)for(size_t q=at(0,0,k);q<at(0,0,k+1);q++){float lo,hi,a=sample(g,px[q],py[q],pz[q]),e=.5f*((*f)[q]-a);sample(*f,X[q],Y[q],Z[q],&lo,&hi);h[q]=clamp(g[q]+e,lo,hi);}
   f->swap(h);}
}
int main(int argc,char **argv){
 if(argc<10){std::puts("grow CASE NX NY NZ CELL_M MINUTES EVERY_MIN SEED OUT");return 2;}
 std::string kind=argv[1];nx=atoi(argv[2]);ny=atoi(argv[3]);nz=atoi(argv[4]);dx=atof(argv[5]);float total=60*atof(argv[6]),every=60*atof(argv[7]);uint32_t seed=atoi(argv[8]);std::string out=argv[9];
 bool calm=kind=="calm-storm",storm=calm||kind=="storm",tall=kind=="congestus";if((nx&(nx-1))||(ny&(ny-1))||nx<8||(!storm&&!tall&&kind!="fair")){std::puts("NX and NY must be powers of two. CASE is fair, congestus, storm or calm-storm");return 2;}
 size_t n=size_t(nx)*ny*nz;auto &b=base;b.th.resize(nz);b.qv=b.pi=b.p=b.rho=b.u=b.v=b.th;b.rhow.resize(nz+1);
 float pi=std::pow(.99f,.2857f),wide=nx*dx,lid=tall?.62f*nz*dx:.60f*nz*dx;
 for(int k=0;k<nz;k++){ // The still air.
   float z=(k+.5f)*dx,th,rh;
   if(storm){constexpr float top=11500;th=z<top?300+43*std::pow(z/top,1.25f):343*std::exp(G*(z-top)/(CP*213.f));rh=z<top?1-.75f*std::pow(z/top,1.25f):.25f;b.u[k]=9*std::tanh(z/5000)-3+.0028f*std::max(0.f,z-7000);b.v[k]=4*std::exp(-z/1500);if(calm){b.u[k]=2*std::tanh(z/5000)+.0006f*std::max(0.f,z-7000);b.v[k]*=.3f;}}
   else{th=298+std::max(0.f,std::min(z,lid)-600)*.0042f+std::max(0.f,z-lid)*.011f;rh=0;b.u[k]=(tall?.0009f:.0006f)*(z-1200);}
   pi-=(k?1.f:.5f)*dx*G/(CP*th);b.th[k]=th;b.pi[k]=pi;b.p[k]=1e5f*std::pow(pi,CP/RD);float T=th*pi,s=saturated(T,b.p[k]);
   if(storm)b.qv[k]=std::min(.0138f,rh*s);
   else b.qv[k]=z<600?.0138f:s*(z<lid?mix(.72f,tall?.55f:.60f,(z-600)/(lid-600)):.30f);
   b.rho[k]=b.p[k]/(RD*T);}
 for(int k=0;k<=nz;k++)b.rhow[k]=.5f*(b.rho[std::max(0,k-1)]+b.rho[std::min(nz-1,k)]);
 vector<float> tl(n),qt(n),qr(n,0.f),qc(n,0.f),B(n);U.resize(n);V.resize(n);W.assign(n,0.f);
 auto dice=[&](size_t q){uint32_t h=uint32_t(q)*0x9e3779b1u+seed*77777u;h^=h>>15;h*=0x85ebca77u;h^=h>>13;h*=0xc2b2ae3du;h^=h>>16;return h/4294967296.f-.5f;};
 for(int k=0;k<nz;k++)for(int j=0;j<ny;j++)for(int i=0;i<nx;i++){size_t q=at(i,j,k);float z=(k+.5f)*dx;tl[q]=b.th[k];qt[q]=b.qv[k];U[q]=b.u[k];V[q]=b.v[k];
   if(z<(storm?1500:800)){tl[q]+=(storm?.12f:.05f)*dice(q);qt[q]+=1e-4f*dice(q+n);}}
 for(int m=0;m<(storm?500:400);m++){ // Weak eddies that are already there, so that nothing rises smooth and round.
   float c[8];for(int t=0;t<8;t++)c[t]=dice(m*131+t*7+5);float r=(storm?12000:nx*dx)*(.03f+.05f*(c[3]+.5f)),X=storm?.29f*nx*dx+14000*c[0]:(c[0]+.5f)*nx*dx,Y=storm?.5f*ny*dx+14000*c[1]:(c[1]+.5f)*ny*dx,Z=(c[2]+.5f)*.7f*nz*dx,amp=(storm?5.f:2.2f)/r;int s=2*r/dx+1,x0=X/dx,y0=Y/dx,z0=Z/dx;
   for(int k=std::max(0,z0-s);k<std::min(nz,z0+s);k++)for(int j=y0-s;j<=y0+s;j++)for(int i=x0-s;i<=x0+s;i++){float x=i*dx-X,y=j*dx-Y,z=(k+.5f)*dx-Z,g=amp*std::exp(-(x*x+y*y+z*z)/(r*r));size_t q=at(i&(nx-1),j&(ny-1),k);
     U[q]+=g*(c[5]*z-c[6]*y)*2;V[q]+=g*(c[6]*x-c[4]*z)*2;W[q]+=g*(c[4]*y-c[5]*x)*2;}}
 if(storm)for(int m=0;m<7;m++){ // Warm bubbles. The first is the largest, the others feed the line of younger towers.
   float X=nx*dx*(m?.27f-.018f*m+.03f*dice(m*31):.30f),Y=ny*dx*(.5f+(m?.16f*dice(m*57):0)),r=m?1500+900*dice(m*91):3000,amp=m?1.6f:2.6f;
   for(int k=0;k<nz;k++)for(int j=0;j<ny;j++)for(int i=0;i<nx;i++){float z=(k+.5f)*dx,d=std::sqrt(std::pow((i*dx-X)/r,2)+std::pow((j*dx-Y)/(r*1.3f),2)+std::pow((z-1300)/1300,2));if(d<1){float c=std::cos(.5f*M_PI*d);tl[at(i,j,k)]+=amp*c*c;}}}
 Fft fx(nx),fy(ny);vector<C> phi(n);float time=0,shot=every;int step=0;
 while(time<total+1){
   float fast=1;
   #pragma omp parallel for reduction(max:fast)
   for(size_t q=0;q<n;q++)fast=std::max({fast,std::abs(U[q]),std::abs(V[q]),std::abs(W[q])});
   float dt=clamp(1.6f*dx/fast,.2f,storm?6:8);
   // Heat and water of the ground, water changes, buoyancy.
   // A cloud needs a warm place that feeds it. Thermals rise there one after another, each a little beside the last.
   vector<float> warm(size_t(nx)*ny,0.f);
   for(int m=0;m<26;m++){float from=m*.03f*total,on=clamp((time-from)/60,0,1)*clamp((from+(.12f+.25f*(dice(m*17+5)+.5f))*total-time)/120,0,1);if(on<=0)continue;
     float a=6.283f*(dice(m*17+1)+.5f),e=.20f*wide*(dice(m*17+2)+.5f),X=wide*(storm?.28f:.40f)+(storm?.30f:1.f)*e*std::cos(a),Y=ny*dx*.5f+(storm?.45f:1.f)*e*std::sin(a),r=(storm?.55f:1.f)*wide*(.04f+.05f*(dice(m*17+3)+.5f))*(1-1.5f*e/wide);
     for(int j=0;j<ny;j++)for(int i=0;i<nx;i++)warm[size_t(j)*nx+i]+=on*std::exp(-(std::pow(i*dx-X,2.f)+std::pow(j*dx-Y,2.f))/(r*r));}
   int deep=std::max(2,int(150/dx));float flux=storm?.55f:tall?.55f:.30f,wet=storm?4e-4f:tall?5e-4f:3e-4f;
   #pragma omp parallel for
   for(int k=0;k<nz;k++){float pik=b.pi[k];for(size_t q=at(0,0,k);q<at(0,0,k+1);q++){
     if(k<deep){float r=(1+.5f*dice(q+step/20*n))*warm[q-at(0,0,k)];tl[q]+=flux*r*dt/(deep*dx);qt[q]+=wet*r*dt/(deep*dx);}
     float th;float c=condense(tl[q],qt[q],k,th),T=th*pik,L=heat(T);
     float ice=clamp((258-T)/20,0,1),make=c>.0012f?(.0012f*(1-.93f*ice)*(c-.0012f)+(1-.8f*ice)*2.2f*c*std::pow(std::max(0.f,qr[q]*b.rho[k]),.875f))*dt:0;make=std::min(make,.5f*c);
     float dry=std::max(0.f,saturated(T,b.p[k])-(qt[q]-c)),lose=c>0?0:std::min(qr[q],dt*dry*.6f*std::pow(std::max(0.f,qr[q]*b.rho[k]),.55f));
     qt[q]+=lose-make;qr[q]+=make-lose;tl[q]+=L/(CP*pik)*(make-lose);c-=make;th=condense(tl[q],qt[q],k,T)*0+T;qc[q]=c;
     B[q]=G*((th-b.th[k])/b.th[k]+.61f*(qt[q]-c-b.qv[k])-c-qr[q]);}}
   // Rain falls.
   {vector<float> old=qr;
   for(auto *f:{&tl,&qt,&U,&V,&W}){vector<float> g=*f; // Eddies smaller than a cell smear.
     #pragma omp parallel for
     for(int k=1;k<nz-1;k++)for(int j=0;j<ny;j++)for(int i=0;i<nx;i++){size_t q=at(i,j,k),l=size_t(nx)*ny;(*f)[q]+=.010f*(g[at((i+1)&(nx-1),j,k)]+g[at((i-1)&(nx-1),j,k)]+g[at(i,(j+1)&(ny-1),k)]+g[at(i,(j-1)&(ny-1),k)]-4*g[q])+.006f*(g[q+l]+g[q-l]-2*g[q]);}}
   #pragma omp parallel for
   for(int k=0;k<nz;k++)for(size_t q=at(0,0,k);q<at(0,0,k+1);q++){auto drop=[&](int k,size_t q){float r=std::max(0.f,old[q])*b.rho[k];return r*std::min(9.f,14.2f*std::pow(r,.1364f)*std::sqrt(b.rho[0]/b.rho[k]));};
     float in=k+1<nz?drop(k+1,q+size_t(nx)*ny):0,go=drop(k,q);qr[q]=std::max(0.f,old[q]+dt/dx*(in-go)/b.rho[k]);}}
   #pragma omp parallel for
   for(int k=0;k<nz;k++){float z=(k+.5f)*dx,edge=.80f*nz*dx,damp=z>edge?dt*.03f*std::pow((z-edge)/(nz*dx-edge),2.f):0,hold=k==0?dt*.004f:0;for(size_t q=at(0,0,k);q<at(0,0,k+1);q++){
     W[q]=k?(W[q]+dt*.5f*(B[q]+B[q-size_t(nx)*ny]))/(1+damp):0;U[q]-=(U[q]-b.u[k])*(damp+hold);V[q]-=(V[q]-b.v[k])*(damp+hold);tl[q]-=(tl[q]-b.th[k])*damp;}}
   auto settle=[&]{ // Pressure: nothing may pile up.
     #pragma omp parallel for
     for(int k=0;k<nz;k++)for(int j=0;j<ny;j++)for(int i=0;i<nx;i++){size_t q=at(i,j,k);float up=k+1<nz?W[q+size_t(nx)*ny]*b.rhow[k+1]:0,lo=k?W[q]*b.rhow[k]:0;
       phi[q]=(b.rho[k]*(U[at((i+1)&(nx-1),j,k)]-U[q]+V[at(i,(j+1)&(ny-1),k)]-V[q])+up-lo)*dx;}
     plane(phi,fx,fy,false);
     #pragma omp parallel
     {vector<float> c(nz);vector<C> d(nz);
     #pragma omp for
     for(int j=0;j<ny;j++)for(int i=0;i<nx;i++){float l=2*std::cos(2*M_PI*i/nx)+2*std::cos(2*M_PI*j/ny)-4;
       for(int k=0;k<nz;k++){float lo=k?b.rhow[k]:0,hi=k+1<nz?b.rhow[k+1]:0,m=b.rho[k]*l-lo-hi;C r=phi[at(i,j,k)];if(!i&&!j&&!k){m=1;hi=0;r=0;}float s=1/(m-(k?lo*c[k-1]:0));c[k]=hi*s;d[k]=(r-(k?d[k-1]*lo:C{}))*s;}
       for(int k=nz-2;k>=0;k--)d[k]-=c[k]*d[k+1];
       for(int k=0;k<nz;k++)phi[at(i,j,k)]=d[k];}}
     plane(phi,fx,fy,true);float s=1.f/(nx*ny)/dx;
     #pragma omp parallel for
     for(int k=0;k<nz;k++)for(int j=0;j<ny;j++)for(int i=0;i<nx;i++){size_t q=at(i,j,k);float p=phi[q].real();U[q]-=s*(p-phi[at((i-1)&(nx-1),j,k)].real());V[q]-=s*(p-phi[at(i,(j-1)&(ny-1),k)].real());W[q]=k?W[q]-s*(p-phi[q-size_t(nx)*ny].real()):0;}};
   settle();
   vector<float> u=U,v=V,w=W;carry({&tl,&qt,&qr},0,0,0,dt);carry({&u},.5f,0,0,dt);carry({&v},0,.5f,0,dt);carry({&w},0,0,.5f,dt);U.swap(u);V.swap(v);W.swap(w);settle();
   time+=dt;step++;
   if(step%20==0){float most=0,up=0,rain=0;int high=0,low=nz;for(size_t q=0;q<n;q++){most=std::max(most,qc[q]);up=std::max(up,W[q]);rain=std::max(rain,qr[q]);if(qc[q]>1e-5f){int k=q/(size_t(nx)*ny);high=std::max(high,k);low=std::min(low,k);}}
     std::printf("%6.1f min  step %d  dt %.1f s  updraft %.1f m/s  cloud %.2f g/kg from %.0f to %.0f m  rain %.2f g/kg\n",time/60,step,dt,up,most*1e3f,low*dx,high*dx,rain*1e3f);std::fflush(stdout);}
   if(time>=shot){char name[600];for(int t=0;t<2;t++){std::snprintf(name,sizeof name,"%s-%03d%s.f32",out.c_str(),int(shot/60+.5f),t?"-rain":"");FILE *f=std::fopen(name,"wb");if(!f)return 1;vector<float> g(n);auto &a=t?qr:qc;for(size_t q=0;q<n;q++)g[q]=1e3f*a[q];std::fwrite(g.data(),4,n,f);std::fclose(f);}shot+=every;}
 }
}
