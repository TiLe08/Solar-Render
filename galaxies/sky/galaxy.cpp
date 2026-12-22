// Diffuse sky from any point in or outside a spiral galaxy: starlight, dust and glowing gas,
// integrated along every line of sight. Lengths in kpc. Output in stars of tenth magnitude
// per square degree, linear RGB, on a galactic longitude and latitude grid.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>
using namespace std;
constexpr double PI=3.141592653589793;
struct V{
 double x,y,z;
 V operator+(V v)const{return {x+v.x,y+v.y,z+v.z};}
 V operator-(V v)const{return {x-v.x,y-v.y,z-v.z};}
 V operator*(double k)const{return {x*k,y*k,z*k};}
 V operator*(V k)const{return {x*k.x,y*k.y,z*k.z};}
 double dot(V v)const{return x*v.x+y*v.y+z*v.z;}
};
double sq(double x){return x*x;}
double num(){double a;if(scanf("%lf",&a)!=1)exit(4);return a;}
V vec(){double a=num(),b=num(),c=num();return {a,b,c};}
double cell(int x,int y,int z){
 uint32_t h=uint32_t(x)*0x8da6b343u^uint32_t(y)*0xd8163841u^uint32_t(z)*0xcb1ab31fu;
 h^=h>>15;h*=0x2c1b3c6du;h^=h>>12;h*=0x297a2d39u;h^=h>>15;return h/4294967295.;
}
double noise(V p){
 int i=int(floor(p.x)),j=int(floor(p.y)),k=int(floor(p.z));
 double u=p.x-i,v=p.y-j,w=p.z-k;u=u*u*(3-2*u);v=v*v*(3-2*v);w=w*w*(3-2*w);
 auto m=[](double a,double b,double t){return a+(b-a)*t;};
 return m(m(m(cell(i,j,k),cell(i+1,j,k),u),m(cell(i,j+1,k),cell(i+1,j+1,k),u),v),
          m(m(cell(i,j,k+1),cell(i+1,j,k+1),u),m(cell(i,j+1,k+1),cell(i+1,j+1,k+1),u),v),w)*2-1;
}
// Turbulence. Octaves smaller than one pixel at this distance are left out.
double turb(V p,int n,double finest){
 double s=0,a=.55,f=1;
 for(int i=0;i<n && f*finest<1.2;i++){s+=a*noise(p*f+V{i*7.3,i*3.1,i*5.7});a*=.56;f*=2.1;}
 return s;
}
struct Galaxy{
 V center,x,y,z;            // Axes of the disk in the common frame.
 double length,old,young,thick,bulge,halo; // Disk scale length, columns at the center in Lsun/pc2, totals in Lsun.
 double dust,ring,pitch,phase; // Extinction in mag/kpc at the center, radius of a star-forming ring, arm shape.
 V cold,cyoung,cthick,cbulge,chalo;
 double reach;int chart=-1;
};
V gas{1.,.09,.5};           // Hydrogen light, H alpha with H beta, in linear sRGB.
V redden{.80,1.,1.27};      // Extinction at 610, 550 and 465 nm relative to V (Cardelli et al. 1989).
double farShare(double s,double mean,double width){ // Light of stars too faint to be drawn one by one.
 double limit=9-5*log10(max(1e-6,s)*100);
 return .5*erfc((limit-mean)/width/sqrt(2.));
}
struct Local{V light;double dust;};
// Light and dust measured on a real galaxy, face-on. Each level of detail halves the size.
struct Texel{float r,g,b,t;};
struct Level{int n;vector<Texel> cells;};
struct Ball{double x,y,r;};
struct Chart{
 double radius=0,reach=1.6;vector<Level> levels;vector<Ball> balls;double coarse=0;
 double cell()const{return 2*radius/levels[0].n;}
 Texel tap(int k,double x,double y)const{
   const Level &l=levels[k];double u=(x/radius+1)*.5*l.n-.5,v=(y/radius+1)*.5*l.n-.5;
   int i=int(floor(u)),j=int(floor(v));if(i<-1||j<-1||i>=l.n||j>=l.n)return {};
   float a=u-i,b=v-j;
   auto get=[&](int i,int j){return i<0||j<0||i>=l.n||j>=l.n?Texel{}:l.cells[size_t(j)*l.n+i];}; // Dark beyond the map.
   Texel q[2]={get(i,j),get(i+1,j)},w[2]={get(i,j+1),get(i+1,j+1)};
   float c0=(1-a)*(1-b),c1=a*(1-b),c2=(1-a)*b,c3=a*b;
   return {q[0].r*c0+q[1].r*c1+w[0].r*c2+w[1].r*c3,q[0].g*c0+q[1].g*c1+w[0].g*c2+w[1].g*c3,
           q[0].b*c0+q[1].b*c1+w[0].b*c2+w[1].b*c3,q[0].t*c0+q[1].t*c1+w[0].t*c2+w[1].t*c3};
 }
 Texel at(double x,double y,double size)const{
   double k=clamp(log2(max(size/cell(),1.)),0.,levels.size()-1.001);int i=int(k);float f=k-i;
   Texel a=tap(i,x,y),b=tap(i+1,x,y);
   return {a.r+(b.r-a.r)*f,a.g+(b.g-a.g)*f,a.b+(b.b-a.b)*f,a.t+(b.t-a.t)*f};
 }
};
vector<Chart> charts;
double layer(double z,double h){double c=cosh(min(20.,z/h));return .5/(h*c*c);}
Local measured(const Chart &c,V p,double pixel){
 double h=fabs(p.z);
 // Gas does not lie flat: clouds stand above and below the middle, and lean.
 double x=p.x,y=p.y,mid=0,tall=.12;
 if(h<1.2){
   // Stars that explode lift dust out of the plane here and there, up to a kiloparsec in edge-on galaxies.
   tall=.10*exp(1.5*noise(V{p.x*1.5,p.y*1.5,2.2})+1.1*noise(V{p.x*4.5,p.y*4.5,6.6}));
   mid=.055*noise(V{p.x*1.3,p.y*1.3,4.4})+.008*noise(V{p.x*6.7,p.y*6.7,9.1});
   V q=p*V{3.5,3.5,5};double lean=clamp(p.z-mid,-.4,.4);x+=.9*lean*noise(q);y+=.9*lean*noise(q+V{7.7,3.1,9.2});
 }
 double thick=.28,round=0,far=1;
 for(auto &b:c.balls){
   double d2=sq(p.x-b.x)+sq(p.y-b.y),d=sqrt(d2);if(d>4*b.r)continue;
   double share=1/(1+pow(1.4*d/b.r,5));
   if(share>round){round=share;thick=.62*sqrt(d2+sq(.38*b.r));far=1.55*b.r;}
 }
 if(h>1.7&&round<.002)return {{},0};
 Texel m=c.at(x,y,max(pixel,.5)),s=c.at(p.x,p.y,max(pixel,max(.5,1.6*h)));
 auto old=[&](float fine,float wide){return min<double>(fine,.85*wide);};
 // Smooth light of old stars, and what stands out of it: young stars and gas in a thin layer.
 V sum{};double dust=0;
 double disk=layer(h,.28)*(1-round)+(round>0&&h<far?round*.75/thick*pow(1+sq(h/thick),-2.5)*sq(1-sq(h/far)):0); // A round cloud of stars, slightly flattened.
 if(h<1.2){
   Texel f=c.at(p.x,p.y,pixel),w=c.at(x,y,max(pixel,.09));
   Texel e=c.at(p.x,p.y,max(pixel,h));
   V calm{old(f.r,m.r),old(f.g,m.g),old(f.b,m.b)},haze{old(e.r,m.r),old(e.g,m.g),old(e.b,m.b)},broad{old(w.r,m.r),old(w.g,m.g),old(w.b,m.b)};
   V young{f.r-calm.x,f.g-calm.y,f.b-calm.z},wide{w.r-broad.x,w.g-broad.y,w.b-broad.z};
   // Knots and thin filaments are as thick as they are wide, not columns through the whole layer.
   double loose=layer(p.z-.6*mid,.085),tight=layer(p.z-mid,.014);
   // Away from the middle the layer only holds what is wide enough to reach there.
   Texel v=c.at(x,y,max(pixel,1.4*fabs(p.z-mid)));
   auto split=[&](double a,double b,double soft){return min(max(0.,soft),max(0.,b))*loose+(max(0.,a)-min(max(0.,a),max(0.,b)))*tight;};
   sum=haze*disk+V{split(young.x,wide.x,v.r-old(v.r,m.r)),split(young.y,wide.y,v.g-old(v.g,m.g)),split(young.z,wide.z,v.b-old(v.b,m.b))};
   double even=min(f.t,w.t);
   dust=1.086*(even*layer(p.z-.6*mid,tall)+(f.t-even)*layer(p.z-mid,.04));
   // Starlight scattered by the dust: albedo 0.6 in green (Weingartner & Draine 2001), lit by the disk around it.
   double lit=.6*.921*dust*.9/(1+.5*w.t);
   sum=sum+V{m.r*.95,m.g,m.b*1.05}*lit;
 }else sum=V{s.r,s.g,s.b}*(.85*disk);
 return {sum*.001,dust};
}
Local sample(const Galaxy &g,V p,double pixel){
 if(g.chart>=0)return measured(charts[g.chart],p,pixel);
 double R=hypot(p.x,p.y),h=fabs(p.z);
 V sum{};double dust=0;
 double disk=exp(-R/g.length)*(R>5.2*g.length?exp(-sq((R/g.length-5.2)/.6)):1);
 if(h<4)sum=sum+g.cthick*(g.thick*exp(-R/(g.length*.8))*exp(-h/.9)/1800);
 if(h<2.2){
   double arm=1;
   if(h<.8){
     double a=atan2(p.y,p.x),lane=0,crest=0;
     double wobble=.24*noise(V{p.x*.33,p.y*.33,3.3})+.11*noise(V{p.x*.9,p.y*.9,8.1})+.05*noise(V{p.x*2.7,p.y*2.7,1.1});
     double w=(a-g.phase-log(max(R,.3)/8.2)/tan(g.pitch)+wobble)*4;
     crest=exp(1.9*(cos(w)-1));lane=exp(2.6*(cos(w+.6)-1));
     if(g.ring>0){double q=exp(-sq((R-g.ring)/(.13*g.ring)));crest=.35*crest+1.1*q;lane=.35*lane+1.1*q;}
     double inner=1/(1+exp(-(R-3.0)/.35));  // Arms begin at the end of the bar.
     if(g.ring<=0){lane=.25+(lane-.25)*inner;crest=.2+(crest-.2)*inner;}
     arm=(.3+1.9*crest)*(.25+.75*inner);
     double clump=turb(p*V{1.6,1.6,3.2},6,pixel*1.6);
     double young=g.young*disk*exp(-h/.085)/170*arm*exp(3.2*clump-.75);
     sum=sum+g.cyoung*young;
     double cloud=turb(p*V{1.9,1.9,4.2}+V{31,17,5},8,pixel*1.9);
     double layer=.135*(1+.6*noise(V{p.x*.9,p.y*.9,1.7}));
     dust=g.dust*exp(-R/(1.35*g.length))*exp(-h/layer)*(.3+1.5*lane)*exp(5.2*cloud-1.35)*(.15+.85*inner);
     double knot=turb(p*V{5,5,9}+V{3,71,9},5,pixel*5);
     if(knot>.33)sum=sum+gas*(1.9*young*sq((knot-.33)*7));
   }
   sum=sum+g.cold*(g.old*disk*exp(-h/.3)/600*(.82+.18*arm));
 }
 double r=sqrt(R*R+h*h);
 if(r<4.5){
   // Boxy bar, 27 degrees from the line to the Sun (Dwek et al. 1995, model G2).
   double u=p.x*.891-p.y*.454,v=p.x*.454+p.y*.891;
   double s=pow(sq(sq(u/1.58)+sq(v/.62))+sq(sq(p.z/.43)),.25);
   sum=sum+g.cbulge*(g.bulge/8.6e9*exp(-.5*s*s));
 }
 sum=sum+g.chalo*(g.halo*3.3e-11*pow(1+sq(r/1.2),-1.7)*sq(max(0.,1-sq(r/g.reach))));
 return {sum,dust};
}
double fade(double t){t=clamp((t-.55)/.45,0.,1.);return t*t*(3-2*t);}
struct Nebula{V center;double radius,power,shell,filament,teal,dark;V color;int seed;double scale;};
Local cloud(const Nebula &n,V q,double pixel){ // q in units of the radius.
 double r=sqrt(q.dot(q));if(r>=1)return {{},0};
 V o{n.seed*13.7,n.seed*5.1,n.seed*9.3},w=q*1.9+o;
 V bend{turb(w,4,pixel*1.9),turb(w+V{9,4,1},4,pixel*1.9),turb(w+V{2,8,5},4,pixel*1.9)};
 V flow=w+bend*.9;
 double a=turb(flow*1.5,8,pixel*2.9),ridge=pow(max(0.,1-fabs(turb(flow*2.2+V{4,4,4},7,pixel*4.2))*3.2),4);
 double density,soot=0,core;
 if(n.shell>0){
   double shape=r-.70-.10*bend.x;
   density=exp(-sq(shape/(.07+.2*(1-n.shell))))+.10*exp(-2.5*r*r);
   core=exp(-3.2*r*r*r*r);
   density*=(1-n.filament)*exp(1.3*a)+n.filament*3*ridge;
 }else{
   // The outline follows large folds of the gas, so that no sphere shows.
   double fold=r+.62*turb(q*1.35+o+bend*.35,3,pixel*1.35)+.10*a;
   double body=1-clamp((fold-.18)/.52,0.,1.);body=body*body*(3-2*body);
   // Young stars have blown a cavity whose wall shines.
   V hole{.13*cos(n.seed*2.),.13*sin(n.seed*2.),.08};
   double c=sqrt((q-hole).dot(q-hole))+.22*bend.y+.08*a;
   double wall=exp(-sq((c-.21)/.075)),empty=1/(1+exp((.16-c)/.025));
   density=body*((1-n.filament)*exp(3.4*a)+n.filament*3.2*ridge)*(.12+.88*empty)*(.35+2.2*wall+.9*exp(-9*c*c));
   core=exp(-9*c*c);
   double lane=turb(flow*1.15+V{40,2,7},7,pixel*2.2);
   soot=n.dark*7*exp(8*lane-1.9)*(1-clamp((fold-.35)/.6,0.,1.));
 }
 density*=1-fade(r);
 V tone{n.color.x*(1-.72*n.teal*core),n.color.y+n.teal*.8*core,n.color.z+n.teal*.5*core};
 return {tone*(density*density),soot*(1-fade(r))};
}
int main(int argc,char**argv){
 if(argc!=2)return 1;
 int W=int(num()),H=int(num());V eye=vec(),axis=vec();double cone=num();
 // A camera instead of the whole sky: right and up, half width as a tangent, samples per pixel.
 double lens=num();int spp=int(num());V right=vec(),up=vec();double mean=num(),width=num();
 int count=int(num());vector<Galaxy> galaxies(count);
 for(auto &g:galaxies){
   g.center=vec();g.x=vec();g.y=vec();g.z=vec();
   g.length=num();g.old=num();g.young=num();g.thick=num();g.bulge=num();g.halo=num();
   g.dust=num();g.ring=num();g.pitch=num();g.phase=num();
   g.cold=vec();g.cyoung=vec();g.cthick=vec();g.cbulge=vec();g.chalo=vec();
   g.reach=max(18.,6.5*g.length);
   int side=int(num());
   if(side){
     Chart c;c.radius=num();double top=num(),soft=num(),dark=num();int balls=int(num());
     while(balls--){double x=num(),y=num(),r=num();c.balls.push_back({x,y,r});c.reach=max(c.reach,1.9*r);}
     char path[4096];if(scanf("%4095s",path)!=1)return 4;
     vector<uint8_t> raw(size_t(side)*side*4);FILE *f=fopen(path,"rb");
     if(!f||fread(raw.data(),1,raw.size(),f)!=raw.size())return 5;
     fclose(f);
     float table[256];for(int i=0;i<256;i++)table[i]=soft*sinh(i/255.*asinh(top/soft));
     Level l;l.n=side;l.cells.resize(size_t(side)*side);
     for(size_t i=0;i<l.cells.size();i++)l.cells[i]={table[raw[i*4]],table[raw[i*4+1]],table[raw[i*4+2]],float(raw[i*4+3]*dark/255)};
     c.levels.push_back(move(l));
     while(c.levels.back().n>8){
       const Level &a=c.levels.back();Level b;b.n=a.n/2;b.cells.resize(size_t(b.n)*b.n);
       for(int j=0;j<b.n;j++)for(int i=0;i<b.n;i++){
         const Texel *q=&a.cells[size_t(2*j)*a.n+2*i],*w=q+a.n;
         b.cells[size_t(j)*b.n+i]={(q[0].r+q[1].r+w[0].r+w[1].r)/4,(q[0].g+q[1].g+w[0].g+w[1].g)/4,(q[0].b+q[1].b+w[0].b+w[1].b)/4,(q[0].t+q[1].t+w[0].t+w[1].t)/4};
       }
       c.levels.push_back(move(b));
     }
     for(auto &b:c.balls)c.reach=max(c.reach,1.6*b.r);
     g.chart=charts.size();g.reach=c.radius*1.02;charts.push_back(move(c));
   }
 }
 sort(galaxies.begin(),galaxies.end(),[&](auto &a,auto &b){V u=a.center-eye,v=b.center-eye;return u.dot(u)>v.dot(v);});
 count=int(num());vector<Nebula> nebulas(count);
 for(auto &n:nebulas){
   n.center=vec();n.radius=num();n.power=num();n.shell=num();n.filament=num();n.teal=num();n.dark=num();n.color=vec();n.seed=int(num());
   double sum=0;int k=28;
   for(int a=0;a<k;a++)for(int b=0;b<k;b++)for(int c=0;c<k;c++){
     V e=cloud(n,V{(a+.5)/k*2-1,(b+.5)/k*2-1,(c+.5)/k*2-1},.05).light;sum+=.2126*e.x+.7152*e.y+.0722*e.z;
   }
   // power: luminance of the whole nebula in solar luminosities, spread over its volume in pc3.
   n.scale=n.power/max(1e-9,sum*pow(2*n.radius*1000/k,3));
 }
 vector<float> out(size_t(W)*H*3);
 #pragma omp parallel for schedule(dynamic,4)
 for(int j=0;j<H;j++)for(int i=0;i<W;i++){
  V all{};
  for(int shot=0;shot<spp;shot++){
   double b=((j+.5)/H-.5)*PI,l=(i+.5)/W*2*PI,grain=2*PI/W;
   V d{cos(b)*cos(l),cos(b)*sin(l),sin(b)};
   if(lens>0){
     double u=(i+cell(i,j,900+shot)-.5*W)*2*lens/W,v=(.5*H-j-cell(i,j,400+shot))*2*lens/W;
     d=axis+right*u+up*v;d=d*(1/sqrt(d.dot(d)));grain=2*lens/W;
   }else if(d.dot(axis)<cone)continue; // Outside the camera's view.
   V col{};
   for(auto &g:galaxies){
     V o=eye-g.center;double B=o.dot(d),disc=B*B-o.dot(o)+sq(g.reach);
     if(disc<=0||-B+sqrt(disc)<=0)continue;
     double s=max(0.,-B-sqrt(disc)),end=-B+sqrt(disc);
     V local{o.dot(g.x),o.dot(g.y),o.dot(g.z)},ray{d.dot(g.x),d.dot(g.y),d.dot(g.z)};
     V light{},tau{};
     if(g.chart>=0){
       // Only the slab that holds stars.
       double z=charts[g.chart].reach;
       double p=local.z,q=ray.z;if(fabs(q)<1e-9)q=1e-9;
       double a=(-z-p)/q,b=(z-p)/q;s=max(s,min(a,b));end=min(end,max(a,b));if(s>=end)continue;
     }
     double jitter=.5+.5*cell(i,j,77+shot);
     bool first=true;
     while(s<end){
       double pixel=max(1e-4,s*grain);
       V p=local+ray*s;
       double h=fabs(p.z);
       double step=min(.09+.30*max(0.,h-.25),.012+.055*s);
       step=max(step,min(1.,pixel*.35));
       // Never jump over the thin disk.
       if(p.z*ray.z<0 && h>.6)step=min(max(step,.05),max(.05,(h-.5)/fabs(ray.z)));
       if(h>4&&hypot(p.x,p.y)>5)step=max(step,.5);
       if(g.chart>=0){
         // Fine through the thin layer of gas, coarse above it. Seen edge-on, the way inside is long.
         double steep=max(fabs(ray.z),.06);
         step=h<.13?max(.008/steep,.4*pixel):h<.3?max(.025/steep*(.35+h/.15),.4*pixel):max(.12,.35*(h-.2)/steep);
         if(p.z*ray.z<0&&h>.3)step=min(step,(h-.25)/fabs(ray.z));
         step=clamp(step,.004,1.5);
       }
       step=min(step,end-s+1e-6);
       if(first){step*=jitter;first=false;}
       double at=s+.5*step;
       Local q=sample(g,local+ray*at,pixel);
       double a=q.dust*step*.921/2;
       tau=tau+redden*a;
       double pc=step*1000*farShare(at,mean,width);
       light=light+V{q.light.x*exp(-tau.x),q.light.y*exp(-tau.y),q.light.z*exp(-tau.z)}*pc;
       tau=tau+redden*a;
       s+=step;
       if(tau.x>9)break;
     }
     col=V{col.x*exp(-tau.x),col.y*exp(-tau.y),col.z*exp(-tau.z)}+light*3.5625;
   }
   for(auto &n:nebulas){
     V o=(eye-n.center)*(1/n.radius);double B=o.dot(d),disc=B*B-o.dot(o)+1;
     if(disc<=0||-B+sqrt(disc)<=0)continue;
     double lo=max(0.,-B-sqrt(disc)),hi=-B+sqrt(disc);int steps=200;double ds=(hi-lo)/steps;
     V light{},tau{};
     for(int k=0;k<steps;k++){
       double at=lo+(k+cell(i,j,k))*ds;
       Local q=cloud(n,o+d*at,max(1e-3,at*grain));
       tau=tau+redden*(q.dust*ds*2.2);
       light=light+V{q.light.x*exp(-tau.x),q.light.y*exp(-tau.y),q.light.z*exp(-tau.z)}*(ds*n.radius*1000*n.scale);
     }
     col=V{col.x*exp(-tau.x),col.y*exp(-tau.y),col.z*exp(-tau.z)}+light*3.5625;
   }
   all=all+col*(1./spp);
  }
   size_t k=(size_t(j)*W+i)*3;out[k]=all.x;out[k+1]=all.y;out[k+2]=all.z;
 }
 FILE *f=fopen(argv[1],"wb");if(!f)return 3;
 bool ok=fwrite(out.data(),4,out.size(),f)==out.size();fclose(f);return ok?0:4;
}
