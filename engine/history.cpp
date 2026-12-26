// The impact history of a small body, crater by crater from the oldest to the youngest. Lengths in km.
// Reads corners with their normals and local spacing, and a list of craters sorted by age. Writes the height of
// each corner and how fresh its ground is. Every number here that shapes a crater is explained in guides/asteroids.md.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>
using namespace std;
struct V{double x,y,z;V operator-(V o)const{return {x-o.x,y-o.y,z-o.z};}V operator*(double k)const{return {x*k,y*k,z*k};}
 double dot(V o)const{return x*o.x+y*o.y+z*o.z;}V cross(V o)const{return {y*o.z-z*o.y,z*o.x-x*o.z,x*o.y-y*o.x};}};
struct Corner{float x,y,z,nx,ny,nz,spacing;};
struct Crater{float x,y,z,radius,wear,id;};
uint32_t stir(uint32_t x){x^=x>>16;x*=0x7feb352d;x^=x>>15;x*=0x846ca68b;x^=x>>16;return x;}
double part(uint32_t k){return stir(k)/4294967296.;}
double ease(double a,double b,double x){x=clamp((x-a)/(b-a),0.,1.);return x*x*(3-2*x);}
double mix(double a,double b,double t){return a+(b-a)*t;}
double lattice(int64_t i,int64_t j,int64_t k,uint32_t s){return part(uint32_t(i*73856093)^uint32_t(j*19349663)^uint32_t(k*83492791)^s*2654435761u)*2-1;}
double noise(V p,uint32_t s){
 int64_t i=floor(p.x),j=floor(p.y),k=floor(p.z);double a=p.x-i,b=p.y-j,c=p.z-k,out=0;
 auto f=[](double t){return t*t*t*(t*(t*6-15)+10);};a=f(a);b=f(b);c=f(c);
 for(int q=0;q<8;q++)out+=(q&1?a:1-a)*(q&2?b:1-b)*(q&4?c:1-c)*lattice(i+(q&1),j+(q>>1&1),k+(q>>2),s);
 return out;
}
int main(int argc,char **argv){
 if(argc!=6&&argc!=9)return 1;
 // How much deeper, higher at the rim and more worn than in rock. 1 is rock.
 const double deeper=argc>6?atof(argv[6]):1,higher=argc>6?atof(argv[7]):1,older=argc>6?atof(argv[8]):1;

 size_t n=atoll(argv[4]),m=atoll(argv[5]);
 vector<Corner> p(n);vector<Crater> all(m);vector<float> z(n),fresh(n);
 FILE *f=fopen(argv[1],"rb");if(!f||fread(p.data(),sizeof(Corner),n,f)!=n||fread(z.data(),4,n,f)!=n)return 2;fclose(f);
 f=fopen(argv[2],"rb");if(!f||fread(all.data(),sizeof(Crater),m,f)!=m)return 3;fclose(f);
 // Corners sorted into cubes, at three sizes, so that small and large craters both find theirs quickly.
 struct Grid{double wide;vector<uint32_t> start,item;uint32_t mask;};vector<Grid> grids;
 double least=1e9,most=0;for(auto &c:all){least=min(least,double(c.radius));most=max(most,double(c.radius));}
 auto slot=[](int64_t i,int64_t j,int64_t k,uint32_t mask){return stir(uint32_t(i*73856093)^uint32_t(j*19349663)^uint32_t(k*83492791))&mask;};
 for(double w=2.5*least;m;w*=4){
   Grid g{w,{},vector<uint32_t>(n),(1u<<22)-1};g.start.assign(size_t(g.mask)+2,0);vector<uint32_t> at(n);
   #pragma omp parallel for
   for(size_t i=0;i<n;i++)at[i]=slot(floor(p[i].x/w),floor(p[i].y/w),floor(p[i].z/w),g.mask);
   for(auto a:at)g.start[a+1]++;
   for(size_t i=1;i<g.start.size();i++)g.start[i]+=g.start[i-1];
   auto next=g.start;for(size_t i=0;i<n;i++)g.item[next[at[i]]++]=i;
   grids.push_back(move(g));if(w>2.5*most)break;
 }
 struct Near{uint32_t i;double a,b,r;};vector<Near> near;vector<uint32_t> seen;
 for(auto &c:all){
   const double R=c.radius,wear=c.wear*older,reach=2.6*R;const uint32_t id=uint32_t(c.id);V o{c.x,c.y,c.z};
   const Grid *g=&grids[0];for(auto &q:grids){g=&q;if(q.wide>=reach)break;}
   near.clear();seen.clear();V up{0,0,0};double best=1e30,step=1;
   int64_t lo[3]={int64_t(floor((o.x-reach)/g->wide)),int64_t(floor((o.y-reach)/g->wide)),int64_t(floor((o.z-reach)/g->wide))},
           hi[3]={int64_t(floor((o.x+reach)/g->wide)),int64_t(floor((o.y+reach)/g->wide)),int64_t(floor((o.z+reach)/g->wide))};
   for(int64_t i=lo[0];i<=hi[0];i++)for(int64_t j=lo[1];j<=hi[1];j++)for(int64_t k=lo[2];k<=hi[2];k++){
     uint32_t s=slot(i,j,k,g->mask);if(find(seen.begin(),seen.end(),s)!=seen.end())continue;seen.push_back(s);
     for(uint32_t a=g->start[s];a<g->start[s+1];a++){
       const Corner &q=p[g->item[a]];V d=V{q.x,q.y,q.z}-o;double r=d.dot(d);
       if(r<reach*reach){near.push_back({g->item[a],0,0,r});if(r<best){best=r;up={q.nx,q.ny,q.nz};step=q.spacing;}}
     }
   }
   if(near.size()<12||R<1.3*step)continue;
   double t=part(id)*6.2832;V x=abs(up.z)<.8?up.cross({0,0,1}):up.cross({1,0,0});x=x*(1/sqrt(x.dot(x)));V y=up.cross(x);
   V e{x.x*cos(t)+y.x*sin(t),x.y*cos(t)+y.y*sin(t),x.z*cos(t)+y.z*sin(t)};y=up.cross(e);x=e;
   // One in eight came in at a grazing angle and is oblong. No outline is a circle.
   double oblong=part(id+1)<.12?mix(1.15,1.5,part(id+2)):mix(1.,1.1,part(id+2)),turn[6],much[6];
   for(int k=0;k<6;k++){turn[k]=part(id+10+k)*6.2832;much[k]=(.012+.03*part(id+20+k))*(1+.8*wear)/(1+.25*k);}
   size_t keep=0;
   for(auto &q:near){
     V d=V{p[q.i].x,p[q.i].y,p[q.i].z}-o;q.a=d.dot(x)/R/oblong;q.b=d.dot(y)/R*sqrt(oblong);
     if(d.dot(V{p[q.i].nx,p[q.i].ny,p[q.i].nz})>1.5*R)continue; // The far side of a thin part.
     double h=d.dot(up)/R,r=sqrt(q.a*q.a+q.b*q.b+.25*h*h),w=atan2(q.b,q.a),out=0;
     for(int k=0;k<6;k++)out+=much[k]*sin((k+2)*w+turn[k]);
     q.r=r*(1+out);if(q.r<2.5)near[keep++]=q;
   }
   near.resize(keep);if(keep<12)continue;
   // The slope that the crater was dug into: a plane through the ground around it.
   double s[9]={0},b[3]={0};
   for(auto &q:near)if(q.r<1.8){double v[3]={1,q.a,q.b};for(int i=0;i<3;i++){b[i]+=v[i]*z[q.i];for(int j=0;j<3;j++)s[i*3+j]+=v[i]*v[j];}}
   for(int i=0;i<3;i++)s[i*4]+=1e-6;
   auto det=[](const double *a){return a[0]*(a[4]*a[8]-a[5]*a[7])-a[1]*(a[3]*a[8]-a[5]*a[6])+a[2]*(a[3]*a[7]-a[4]*a[6]);};
   double D=det(s),plane[3];if(abs(D)<1e-9)continue;
   for(int k=0;k<3;k++){double a[9];copy(s,s+9,a);for(int i=0;i<3;i++)a[i*3+k]=b[i];plane[k]=det(a)/D;}
   // Depth and rim of a young crater in units of its radius, and what wear leaves of them.
   double deep=deeper*.31*mix(.8,1.2,part(id+3))*pow(1-wear,.8)+.012,rim=higher*.075*mix(.7,1.3,part(id+4))*pow(1-wear,1.4)+.002;
   double floor_=mix(.80,1.,part(id+5)),bend=mix(2.,2.7,part(id+6))+.6*wear,soft=.025+.30*wear,young=ease(.45,.0,wear);
   for(auto &q:near){
     double r=q.r,w=atan2(q.b,q.a);V u{q.a,q.b,0};
     double lump=noise(u*3.1-V{part(id+7)*99,part(id+8)*99,0},id+31),grit=noise(u*7.7-V{part(id+8)*99,part(id+9)*99,0},id+32);
     double streak=noise(V{cos(w)*4.5,sin(w)*4.5,r*.7}-V{part(id+9)*99,0,0},id+33);
     double bowl=-deep+(deep+rim)*pow(min(r,1.),bend);
     bowl=max(bowl,-deep*floor_*(1+.06*lump));
     // Walls slide in lobes, floors collect the debris.
     bowl+=deep*(1-wear)*(.055*lump+.05*streak)*ease(.25,.7,r)*ease(1.05,.85,r)+deep*.018*(lump+grit)*(1-wear);
     double apron=rim*pow(max(r,1.),-3.2)*ease(2.5,1.4,r)*(1+.45*lump+.35*grit)+.022*(1-wear)*(1-wear)*streak*ease(.95,1.2,r)*ease(2.4,1.3,r);
     double inside=1-ease(1-soft,1+soft,r),wipe=ease(1.75,.95,r);
     double old=z[q.i],level=plane[0]+plane[1]*q.a+plane[2]*q.b;
     z[q.i]=level+(old-level)*(1-wipe)+R*mix(apron,bowl,inside);
     double bright=young*(inside*.8+(1-inside)*ease(2.5,1.,r)*clamp(.55+.9*streak,0.,1.));
     fresh[q.i]=max(fresh[q.i]*(1-wipe),bright);
   }
 }
 f=fopen(argv[3],"wb");return !f||fwrite(z.data(),4,n,f)!=n||fwrite(fresh.data(),4,n,f)!=n||fclose(f);
}
