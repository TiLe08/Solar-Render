#pragma once
// The ground of scenes with a "surface" setting. Included by render.cpp, whose light, sky and models it shares.
// Measured heights first, then relief that wind, water or impacts would leave below their grid,
// then stones. Light comes from the Sun, from the whole sky and from one bounce off the ground around.
#include "rock/pyramid.hpp"
#include "rock/erosion.hpp"
#include "rock/craters.hpp"
#include "rock/landforms.hpp"
#include "rock/stones.hpp"
#include "rock/relief.hpp"
namespace ground{
using terra::P;using terra::ease;using terra::clip;
struct Style{bool on=false,air=false;int n=1025;
 double gullies=0,ripples=0,bedrock=0,mountains=0,wind=0,dust=0,share=0,opposition=0,cliffs=0,lineae=0,chaos=0,slabs=0,dunes=0,liquid=0,least=0,most=0,kinds[terra::KINDS]{};V sight{},toward{};double glow=0,even=1;int cover=0;double wide=0;vector<uint8_t> mapped;vector<V> palette;vector<double> grid;} style;
terra::Pyramid pyramid;terra::Lineae lineae;terra::Field field;rock::Style strata;bool walls=false; // walls: something steep enough is near.
V dome[64*24],domeUp{},around{};double zero=0; // Height of the ground at the camera, m.
P narrow(V v){return {float(v.x),float(v.y),float(v.z)};}
V widen(P p){return {p.x,p.y,p.z};}
V widen(V v){return v;}
int read(){
 if(readnum()==0)return 0;
 style.on=true;style.n=readnum();style.air=readnum()>0;
 style.gullies=readnum();style.ripples=readnum();style.bedrock=readnum();style.mountains=readnum();style.wind=readnum()*rad;
 style.dust=readnum();style.share=readnum();style.opposition=readnum();style.cliffs=readnum();
 style.lineae=readnum();style.chaos=readnum();style.slabs=readnum();style.dunes=readnum();style.liquid=readnum();style.least=readnum();style.most=readnum();style.sight=readv();style.glow=readnum();style.toward=readv();for(double &k:style.kinds)k=readnum();
 int colors=readnum();for(int i=0;i<colors;i++)style.palette.push_back(readv());
 for(size_t i=0;i<levels.size();i++)style.grid.push_back(readnum());
 style.cover=readnum();if(style.cover){style.wide=readnum();for(int i=0;i<style.cover*style.cover;i++)style.mapped.push_back(readnum());}
 return 0;
}
// Measured height with smooth slopes: a quadratic B-spline has no creases along the grid.
double measured(const Level &l,double x,double y){
 double u=clamp(x/l.step+l.n/2,1.,l.n-2.01),v=clamp(y/l.step+l.n/2,1.,l.n-2.01);int i=u+.5,j=v+.5;double f=u-i,g=v-j;
 double a[3]={.5*sq(.5-f),.75-f*f,.5*sq(.5+f)},b[3]={.5*sq(.5-g),.75-g*g,.5*sq(.5+g)},z=0;
 for(int q=0;q<3;q++){const Cell *p=&l.cells[size_t(j+q-1)*l.n+i-1];z+=b[q]*(a[0]*p[0].z+a[1]*p[1].z+a[2]*p[2].z);}
 return z;
}
double base0(double x,double y){
 double z=0,r=max(abs(x),abs(y));
 for(size_t k=0;k<levels.size();k++){
   bool last=k+1==levels.size();if(!last&&r>=levels[k].edge)continue;
   z=measured(levels[k],x,y);if(!last&&r>.8*levels[k].edge)z=mix(z,measured(levels[k+1],x,y),smooth((r/levels[k].edge-.8)*5));break;
 }
 return z-(x*x+y*y)/(2*R)-zero;
}
// How much of a place was measured, 0 to 1. Some height maps are small islands in unknown country.
double mapped(double x,double y){
 if(levels.empty())return 0;const int n=style.cover;if(!n)return 1;
 double u=(x/style.wide+1)*.5*(n-1),v=(y/style.wide+1)*.5*(n-1);if(u<0||v<0||u>=n-1||v>=n-1)return 0;
 int i=u,j=v;u-=i;v-=j;const uint8_t *p=&style.mapped[size_t(j)*n+i];return (mix(mix(p[0],p[1],u),mix(p[n],p[n+1],u),v))/9.;
}
// Finest wavelength that the measured grid can hold at a distance from the camera.
double known(double x,double y){
 if(levels.empty())return 1e9;
 double r=max(abs(x),abs(y));
 if(style.cover){double m=mapped(x,y);if(m<.98)return m<=.02?1e9:200*pow(1e7/200,1-m);} // The rest grows in over the border.
 for(size_t k=0;k<levels.size();k++)if(r<levels[k].edge||k+1==levels.size()){
   double a=2.4*max(style.grid[k],levels[k].step);if(k+1==levels.size())return a;
   return mix(a,2.4*max(style.grid[k+1],levels[k+1].step),smooth((r/levels[k].edge-.6)*2.5));}
 return 1e9;
}
bool scouting=false; // Looking for a place to stand, one size at a time.
void shape(const terra::Pyramid::Level &l,const terra::Pyramid::Level *outer,double x,double y,double &z,double &rock){
 const double X=x+offx,Y=y+offy,s=l.step,size=6*s,limit=known(x,y),open=levels.empty()?1:style.cover?1-mapped(x,y):0;
 double gx=0,gy=0;if(outer)terra::Pyramid::curve(*outer,x,y,&gx,&gy);
 double steep=hypot(gx,gy);const uint32_t key=seed*31u+uint32_t(lround(log2(s)*8))*977u;
 double miss=ease(1.25,.55,size/limit);
 // Rolling country, or mountains, where nobody has measured anything.
 // The widest grid also carries every wave that is too long for its share.
 if(open>0)for(double S=size;S<12500;S*=2){
   const uint32_t k=seed*31u+uint32_t(lround(log2(S/6)*8))*977u;
   if(S>150)z+=open*S*(.006*rough)*terra::wave(X/S,Y/S,k)*(S>1500?1500/S:1);
   if(style.mountains>0&&S>250){
     double far=ease(1500,9000,hypot(x,y)),w=1-abs(terra::wave(X/S+3.7,Y/S+1.9,k+5));
     z+=open*style.mountains*far*pow(S/12000,1.15)*(w*w-.45)*1.1;
   }
   if(outer||scouting)break;
 }
 double hard=max(ease(.58,.85,steep),.0);
 if(size<=min(limit*1.25,open>.5?900.:1e9)){
   // Ordinary roughness. Loose soil is smoother than rock at every size, and creeps smooth below the size of a hill.
   // Crumbly soil comes in patches. Between them it is packed or blown smooth.
   double crumbly=size>4?0:clip(.5+.75*terra::waves(X/9,Y/9,3,seed+941,.6));
   double soil=size>4?.0085:.0085+(.026*ease(4,.12,size)+(style.air?.030:.048)*ease(1.1,.3,size))*(.55+.9*crumbly),a=(soil+.030*steep*ease(.1,.6,steep)*(style.air?1:.32)+.045*hard)*rough*(style.dunes>0&&size>1?.3:1);
   double n=terra::wave(X/size,Y/size,key);if(hard>0)n=mix(n,1-2*abs(terra::wave(X/size*1.1+5,Y/size*1.1,key+2)),hard*.8);
   z+=size*a*miss*n;
   if(style.gullies>0&&size>1.5)z+=size*style.gullies*miss*.115*terra::gullies(X,Y,size*.9,gx,gy,key+11)*(size<10?.6:1);
 }
 // Craters below the grid of the map. Wind fills the small ones.
 double wide=16*s;
 if(craters>0&&wide<limit*2.2&&wide<3000&&wide>(style.air?6:.35)){
   double soft=ease(.9,.35,steep)*ease(2.2,1.3,wide/limit);
   // Steps and small impacts wipe out the smallest ones first.
   z+=soft*terra::craters(X,Y,wide,craters*(style.air?.6:ease(.2,60,wide)*.6+.4),key+23)*(style.air?.55:mix(.6,1,ease(1,40,wide)));
 }
 if(outer){ // Bedrock shows in patches, the same ones at every level.
   double patch=terra::waves(X/38,Y/38,4,seed+901,.6)+.5*terra::wave(X/7,Y/7,seed+907);
   rock=style.bedrock>0?ease(.95-1.5*style.bedrock,1.35-1.5*style.bedrock,patch)*ease(.7,.3,steep):0;
   const double plate=.75;
   if(rock>0&&s<plate/9&&s>=plate/18)z+=rock*plate*terra::pavement(X,Y,plate,seed+911).z*.75;
   rock=max(rock,hard);
   if(style.ripples>0){
     double wx=sin(style.wind),wy=cos(style.wind),calm=ease(.45,.15,steep)*(1-.92*rock);
     double sand=ease(.95-1.3*style.ripples,1.5-1.3*style.ripples,terra::waves(X/26+9,Y/26,3,seed+921,.55))*calm;
     if(sand>0&&s<=.17&&s>.085)z+=sand*2.4*.085*terra::ripples(X,Y,2.4,wx,wy,seed+931);
     double small=ease(.2,.9,sand+.45*terra::wave(X/3.1,Y/3.1,seed+933))*calm;
     if(small>0&&s<=(style.dunes>0?.017:.0156)&&s>.0078)z+=small*.13*.075*terra::ripples(X,Y,.13,wx,wy,seed+937);
   }
   if(s<.05&&s>=.0039){ // Clods.
     double c=terra::wave(X/size*.8,Y/size*.8,key+41);z+=size*.13*rough*(1-.8*rock)*(style.air?.6:1)*max(0.,c-.12);
   }
 }
}
// Whole landforms, laid over measured heights only where these say nothing about that size.
double landform(double x,double y,double step,double z,double &rock){
 double X=x+offx,Y=y+offy;
 if(style.chaos>0||style.lineae>0){
   double limit=known(x,y);terra::Block b;b.x=X;b.y=Y;if(style.chaos>0)b=terra::chaos(X,Y,3800,style.chaos,seed+611,step);
   if(style.lineae>0)z+=lineae.at(b.x,b.y,step,limit).z*b.old;
   if(style.chaos>0)z+=b.z*ease(1.25,.55,900/limit);
 }
 if(style.dunes>0)z+=style.dunes*terra::dunes(X,Y,27*style.dunes,sin(style.wind),cos(style.wind),seed+621)*(1-mapped(x,y));
 if(style.slabs>0){
   double weak=ease(2.2,1.,step);auto s=terra::slabs(X,Y,style.slabs,seed+631,step);z+=s.z*weak;rock=max(rock,s.rock*weak);
 }
 return z;
}
double shore=0; // Height of the sea at the camera.
double level(double x,double y){return shore-(x*x+y*y)/(2*R);} // Of the sea.
bool flooded(double x,double y,double z){double s=pyramid.around(x,y).step;return style.liquid>0&&z<=level(x,y)+.0015+s*s/(4*R);}
void raise(double az,double hfov,V key){
 double first=style.n>=2049?.004:.008;
 if(style.lineae>0)lineae.make(offx,offy,60000,style.lineae,seed+601);
 if(levels.empty()){ // Nobody measured this ground, so stand on a rise with an open view instead of in a hollow.
   auto tall=[&](double x,double y){double z=0,rock=0;for(double s=first;s<6000;s*=2)if(s*16>150){terra::Pyramid::Level l;l.step=s;shape(l,nullptr,x,y,z,rock);}return landform(x,y,style.chaos>0?10:40,z,rock);};
   scouting=true;double best=-1e9,bx=0,by=0;terra::Dice d{terra::stir(seed+5)};
   if(style.liquid>0){ // Stand on a beach: liquid ahead, land beside and behind.
     #pragma omp parallel for schedule(dynamic,16)
     for(int i=0;i<6000;i++){
       terra::Dice e{terra::stir(seed+9,i)};double x=(e()-.5)*24000,y=(e()-.5)*24000,s0=tall(x,y)-style.liquid,score=0;
       for(double q:{9.,16.,30.,70.,180.,500.,1500.,4000.})for(double turn:{-.38,0.,.38}){double a=az*rad+turn,h=tall(x+q*sin(a),y+q*cos(a))-s0;
         score+=q<12?(h>0?1:-1):q<=20?0:q<=600?(h<0?1:-1.2):(turn==0?(h<0?1:-1):h>0?1.4:0);}
       #pragma omp critical
       if(score>best){best=score;bx=x;by=y;}}
   }else if(style.chaos>0){ // Stand near the edge of a block, with the rubble below and ahead.
     #pragma omp parallel for schedule(dynamic,16)
     for(int i=0;i<8000;i++){
       terra::Dice e{terra::stir(seed+9,i)};double x=(e()-.5)*16000,y=(e()-.5)*16000,s0=tall(x,y),score=0;
       for(double turn:{-.35,0.,.35}){double a=az*rad+turn;auto drop=[&](double q){return s0-tall(x+q*sin(a),y+q*cos(a));};
         score+=clamp(1-abs(drop(12))/3,-1.,1.)+clamp(drop(90)/70,-1.,1.2)+clamp(drop(300)/90,-1.,1.2)+.7*clamp(drop(900)/90,-1.,1.);}
       double most=-1;for(double turn:{-.55,-.28,0.,.28,.55})for(double q:{40.,110.,250.,600.,1400.})most=max(most,(tall(x+q*sin(az*rad+turn),y+q*cos(az*rad+turn))-s0-1.6)/q);
       score-=9*max(0.,most-.03);
       #pragma omp critical
       if(score>best){best=score;bx=x;by=y;}}
   }else
   for(int i=0;i<(style.dunes>0?300:40);i++){
     double x=i?(d()-.5)*5000:0,y=i?(d()-.5)*5000:0,z=tall(x,y),most=-1e9;
     for(int k=0;k<8;k++)for(double q:{250.,1100.})most=max(most,(tall(x+q*sin(k*PI/4),y+q*cos(k*PI/4))-z)/q);
     if(style.dunes>0)most=-z;if(-most>best){best=-most;bx=x;by=y;}}
   offx+=bx;offy+=by;scouting=false;
 }
 double none=0;
 zero=0;zero=base0(0,0);if(style.chaos>0||style.lineae>0||style.dunes>0)zero+=landform(0,0,1,0,none);double wide=levels.empty()?60000:levels.back().edge/1.001;
 auto finish=[](double x,double y,double step,double &z,double &rock){z=landform(x,y,step,z,rock);};
 pyramid.build(first,style.n,wide,base0,shape,finish);
 if(levels.empty()&&style.liquid<=0&&(style.dunes>0||style.chaos>0||style.lineae>0)){
   // A few steps to the side often clear the view of a hump in front of the lens.
   double best=-1e9,bx=0,by=0;terra::Dice d{terra::stir(seed+17)};
   for(int i=0;i<4000;i++){
     double x=i?(d()-.5)*240:0,y=i?(d()-.5)*240:0,h=pyramid.height(x,y)+1.6,most=-1,near=0;
     for(double turn:{-.45,-.22,0.,.22,.45})for(double q:{2.5,5.,9.,16.,28.,50.,90.,160.,300.}){double a=az*rad+turn,e=(pyramid.height(x+q*sin(a),y+q*cos(a))-h)/q;if(q>8)most=max(most,e+.12*(turn!=0?-abs(turn):0));else near=max(near,abs(e*q+1.6)/q-.35);}
     double score=-most-near-.0004*hypot(x,y);if(score>best){best=score;bx=x;by=y;}}
   offx+=bx;offy+=by;pyramid.build(first,style.n,wide,base0,shape,finish);
 }
 if(style.liquid>0){
   // Now that every bump is known, step to the water's edge, and let the liquid fill what lies lower.
   if(levels.empty()){
     double best=-1e9,bx=0,by=0;terra::Dice d{terra::stir(seed+13)};
     for(int i=0;i<20000;i++){
       double x=(d()-.5)*1200,y=(d()-.5)*1200,s0=pyramid.height(x,y)-style.liquid,score=0;
       for(double q:{3.,6.,11.,18.,35.,90.,300.,900.,2500.,7000.})for(double turn:{-.38,0.,.38}){
         double a=az*rad+turn,h=pyramid.height(x+q*sin(a),y+q*cos(a))-s0;score+=q<7?(h>0?1.5:-1.5):q<12?.5*(turn>0?(h>0):(h<0)):q<1000?(h<0?1:-1):turn==0?(h<0?.5:-.5):h>0?1.2:0;}
       if(score>best){best=score;bx=x;by=y;}}
     offx+=bx;offy+=by;pyramid.build(first,style.n,wide,base0,shape,finish);
   }
   shore=pyramid.height(0,0)-style.liquid;
   for(auto &l:pyramid.levels){
     #pragma omp parallel for
     for(int j=0;j<l.n;j++)for(int i=0;i<l.n;i++){float &z=l.z[size_t(j)*l.n+i];double s=level((i-l.n/2)*l.step,(j-l.n/2)*l.step);if(z<s){z=s;l.rock[size_t(j)*l.n+i]=0;}}}
   pyramid.index();
 }reach=pyramid.reach;
 strata.seed=seed+77;strata.beds=style.air?1.25f:.35f;strata.joints=.8f;if(!style.air){strata.block=60;strata.bed=26;}
 if(style.cliffs>0)for(auto &l:pyramid.levels)if(l.step>2||&l==&pyramid.levels.back())for(int j=4;j<l.n-4&&!walls;j+=4)for(int i=4;i<l.n-4;i+=4){
   const float *p=&l.z[size_t(j)*l.n+i];if(hypot(p[1]-p[-1],p[l.n]-p[-l.n])>.8*l.step){walls=true;break;}}
}
struct Wall{V out;double steep=0,lean=1;};
Wall wall(double x,double y);
double facet(double x,double y,double e){return hypot(pyramid.height(x+e,y)-pyramid.height(x-e,y),pyramid.height(x,y+e)-pyramid.height(x,y-e))/(2*e);}
// Set models on their feet: lean each one with the slope under it, then press the soil to its soles.
void park(const vector<V> &anchors){
 for(size_t a=0;a<anchors.size()&&anchors[a].x<1e8;){
   size_t b=a;V at=anchors[a];while(b<anchors.size()&&anchors[b].x==at.x&&anchors[b].y==at.y)b++;
   double low=1e9,wide=0;auto corners=[&](size_t i,auto use){auto &f=models.faces[i];use(f.a);use(f.a+f.e1);use(f.a+f.e2);};
   for(size_t i=a;i<b;i++)corners(i,[&](V p){low=min(low,p.z);wide=max(wide,hypot(p.x-at.x,p.y-at.y));});
   // One sole for every patch as wide as a hand. x, y from the anchor, z above the plain.
   std::map<pair<int,int>,V> soles;
   for(size_t i=a;i<b;i++)corners(i,[&](V p){if(p.z>low+.05)return;V q=p-V{at.x,at.y,0};auto k=make_pair(int(floor(q.x/.12)),int(floor(q.y/.12)));auto it=soles.find(k);if(it==soles.end()||q.z<it->second.z)soles[k]=q;});
   double xx=1e-3,xy=0,yy=1e-3,xh=0,yh=0,mx=0,my=0,mh=0,n=soles.size();
   auto lie=[&](V q){return pyramid.height(at.x+q.x,at.y+q.y);};
   for(auto &[k,q]:soles){mx+=q.x/n;my+=q.y/n;mh+=lie(q)/n;}
   for(auto &[k,q]:soles){double x=q.x-mx,y=q.y-my,h=lie(q)-mh;xx+=x*x;xy+=x*y;yy+=y*y;xh+=x*h;yh+=y*h;}
   double det=xx*yy-xy*xy,gx=(xh*yy-yh*xy)/det,gy=(yh*xx-xh*xy)/det,g=hypot(gx,gy);if(g>.45){gx*=.45/g;gy*=.45/g;}
   if(wide<.05||n<3)gx=gy=0;
   V up=V{-gx,-gy,1}.unit(),axis=V{gy,-gx,0};double c=up.z,sn=sqrt(max(0.,1-c*c));if(sn>1e-9)axis=axis.unit();
   auto turn=[&](V v){V w{axis.y*v.z-axis.z*v.y,axis.z*v.x-axis.x*v.z,axis.x*v.y-axis.y*v.x};return sn>1e-9?v*c+w*sn+axis*(axis.dot(v)*(1-c)):v;};
   double lift=0;for(auto &[k,q]:soles){V t=turn(q);lift+=(lie(t)-t.z)/n;}
   lift-=.012;
   for(size_t i=a;i<b;i++){auto &f=models.faces[i];V p=turn(f.a-V{at.x,at.y,0});f.a=p+V{at.x,at.y,lift};f.e1=turn(f.e1);f.e2=turn(f.e2);
     if(f.id>=0&&f.id<int(models.skins.size()))for(int k=0;k<3;k++){float *m=models.skins[f.id].normal+3*k;V q=turn(V{m[0],m[1],m[2]});m[0]=q.x;m[1]=q.y;m[2]=q.z;}}
   for(auto &l:pyramid.levels)if(l.step<.13)for(auto &[k,q]:soles){
     V t=turn(q);double x=at.x+t.x,y=at.y+t.y,z=t.z+lift+.012,far=.30;if(max(abs(x),abs(y))+far>=l.half)continue;
     for(int j=ceil((y-far)/l.step)+l.n/2;j<=floor((y+far)/l.step)+l.n/2;j++)for(int i=ceil((x-far)/l.step)+l.n/2;i<=floor((x+far)/l.step)+l.n/2;i++){
       float &h=l.z[size_t(j)*l.n+i];double d=hypot((i-l.n/2)*l.step-x,(j-l.n/2)*l.step-y);h=mix(h,z,ease(far,.09,d)*.6);}
   }
   a=b;
 }
 pyramid.index();
}
// Stones by size class, each as far out as it is larger than a pixel and a half. Only in view, plus a margin for shadows.
void scatter(const function<bool(double,double,double)> &taken,double az,double hfov){
 if(style.share<=0&&boulders<=0)return;
 field.carve(style.kinds,seed+55,style.n>=2049?64:40);
 double half=min(PI,hfov*rad*.5*1.25+.12);const double top=style.air?3.:9.;
 vector<vector<terra::Stone>> made;
 for(double a=.004;a<30;a*=1.4142){
   double b=a*1.4142,mid=sqrt(a*b),count=mid<top?terra::census(max(a,.004),b,style.share,style.air):0;
   // Under a centimeter or two the landing site counts end. Gravel goes on with a gentler law.
   if(a<.03)count=min(count,terra::census(.03,.0424,style.share,style.air)*pow(.0357/mid,style.air?3.3:2.6)*(style.air?1.6:1.3));
   if(boulders>0&&a>=3)count+=boulders*.00026*1.0*(pow(a/10,-2.9)-pow(b/10,-2.9)); // Census of Bennu, DellaGiustina et al. 2019.
   // Sorted by running water: one size rules, and the counts fall off on both sides of it.
   if(style.most>0){double m=log(mid/sqrt(style.least*style.most))/(.42*log(style.most/style.least));count=style.share*exp(-.5*m*m)*.3466/(.42*log(style.most/style.least)*2.507)/(.7*mid*mid)+(mid<style.least?.06*style.share/(.7*mid*mid):0);if(mid>1.6*style.most)count=0;}
   if(count<=0)continue;
   double far=min({mid/(1.3*px),mid<.03?14.:4000.,reach*.6}),near=1.1+1.9*b,area=half*(far*far-near*near);if(area<=0)continue;
   long total=min(420000.,count*area*2.2+terra::part(terra::stir(seed+int(a*1000))));
   terra::Dice d{terra::stir(seed*7u+uint32_t(a*100000))};
   for(long i=0;i<total;i++){
     double t=az*rad+(2*d()-1)*half,r=sqrt(mix(near*near,far*far,d())),x=r*sin(t),y=r*cos(t),D=mix(a,b,sq(d())),pick=d();
     double X=x+offx,Y=y+offy,patch=terra::waves(X/11,Y/11,4,seed+61,.7)+.6*terra::wave(X/1.7,Y/1.7,seed+67)*ease(.5,.1,mid);
     double S=facet(x,y,max(.6*D,.05)),sand=0;
     double keep=clamp(.36+.95*patch,mid<.022?.30:.03,1.)*(1+.9*ease(.35,.6,S)*ease(.95,.7,S))*ease(1.15,.8,S)*(1-sand);
     if(style.slabs>0)keep*=pyramid.rock(x,y)>.5?mix(.22,1,ease(.12,.4,mid)):1.7; // Chips gather in the joints and on the soil.
     if(pick>keep||(taken&&taken(x,y,D*.5)))continue;
     if(style.liquid>0&&pyramid.height(x,y)<level(x,y)+.12*D)continue;
     if(walls&&wall(x,y).steep>.04)continue; // Nothing rests on a broken wall.
     double e=D*.4,h=pyramid.height(x,y);P up=P{float(pyramid.height(x-e,y)-pyramid.height(x+e,y)),float(pyramid.height(x,y-e)-pyramid.height(x,y+e)),float(2*e)}.unit();
     double low=min({h,pyramid.height(x-e,y),pyramid.height(x+e,y),pyramid.height(x,y-e),pyramid.height(x,y+e)});
     field.set(x,y,mix(h,low,.6),up,D,mix(D>1.5?.24:.06,.62,pow(d(),1.2)),d,D/r<26*px);
   }
 }
 // Soil banks up against stones that have lain for long.
 for(auto &l:pyramid.levels)if(l.step<.13){
   for(auto &s:field.stones){
     if(s.size<l.step*4||s.size>40*l.step*8)continue;double w=s.size*2.1;if(max(abs(s.x),abs(s.y))+w>=l.half)continue;
     if(terra::part(terra::stir(s.key,9))<.3)continue;double tall=s.size*.16*(style.most>0?-1.3:1)*terra::part(terra::stir(s.key,10)); // A current scours a hollow instead.
     int i0=ceil((s.x-w)/l.step)+l.n/2,i1=floor((s.x+w)/l.step)+l.n/2,j0=ceil((s.y-w)/l.step)+l.n/2,j1=floor((s.y+w)/l.step)+l.n/2;
     for(int j=j0;j<=j1;j++)for(int i=i0;i<=i1;i++){
       double x=(i-l.n/2)*l.step-s.x,y=(j-l.n/2)*l.step-s.y,q=hypot(x,y)/s.size;if(q>=2.1)continue;
       l.z[size_t(j)*l.n+i]+=tall*ease(2.1,.7,q)*(1+.5*terra::wave(x/s.size*1.7,y/s.size*1.7,s.key));
     }
   }
 }
 pyramid.index();field.index();
}
bool thick(){return overcast&&!ambient;}
// Light under a deep scattering atmosphere over dark ground, close to 1 + 1.9 cos(zenith angle), as in
// Milne's problem. The flux on level ground stays at beam.
V under(V d){
 double g=style.glow>0?1+style.glow*(3*pow(.5+.5*d.dot(style.toward),4)+2*exp(-9*(1-d.dot(style.toward)))):1; // Haze throws light forward, so the Sun's side is brighter.
 return beam*((1+1.9*max(0.,d.z))*g/2.267/style.even);}
V skyward(V d){
 if(d.z<0)return around;
 double u=(atan2(d.x,d.y)/(2*PI)+1)*64,v=clamp(sqrt(d.z)*24-.5,0.,22.999);int i=u,j=v;u-=i;v-=j;
 return mix(mix(dome[j*64+i%64],dome[j*64+(i+1)%64],u),mix(dome[(j+1)*64+i%64],dome[(j+1)*64+(i+1)%64],u),v);
}
// Color of the sky without the Sun and other bodies, seen through all of the air.
V air(V d,V col,double t){
 if(aether.on)return t>0?veiled(d,t,col):col; // sky() has already put the computed air in front of the open sky.
 if(thick()){
   if(t<=0)return under(d);V far=under(V{d.x,d.y,max(0.,d.z)}),k=style.sight.x>0?style.sight:V{sight,sight,sight};
   return {mix(far.x,col.x,exp(-t/k.x)),mix(far.y,col.y,exp(-t/k.y)),mix(far.z,col.z,exp(-t/k.z))};}
 if(haze<=0||overcast)return col;
 double m=max(0.,d.z),k=fb(d.x*8+d.y*6,m*47,6),g=exp(-m*12)*(.47+1.20*k+.68*fb(d.x*21,d.z*119,4));
 if(t<=0)return mix(col,hue*.23,sat(smooth(sun.z*8)*haze*(.08+.39*max(0.,g))));
 // Distant ground fades into the sky right above it.
 V flat=V{d.x,d.y,.012}.unit();return mix(skyward(flat),col,exp(-t*haze*2.0e-5));
}
void light(){
 if(thick()&&style.glow>0){double all=0;for(int j=0;j<24;j++)for(int i=0;i<64;i++){double z=sq((j+.5)/24),a=2*PI*i/64,q=sqrt(1-z*z);all+=under(V{q*sin(a),q*cos(a),z}).dot(beam)/beam.dot(beam)*(2.*j+1)/(24*24)*2*z/64;}style.even=all;}
 double keep=solarRad,pixel=px;solarRad=px=0;vector<SkyBody> bodies;bodies.swap(planets);
 for(int j=0;j<24;j++)for(int i=0;i<64;i++){
   double z=sq((j+.5)/24),a=2*PI*i/64,q=sqrt(1-z*z);V d{q*sin(a),q*cos(a),z};
   dome[j*64+i]=thick()?under(d):overcast?beam:air(d,sky(d,nullptr,false),-1);
   if(aether.on){auto c=aether.around(d.x,d.y,d.z);dome[j*64+i]={c.r,c.g,c.b};}
   double w=(2.*j+1)/(24*24)*2*z/64;domeUp=domeUp+dome[j*64+i]*w;
 }
 bodies.swap(planets);solarRad=keep;px=pixel;
 around=base*(domeUp+(overcast?V{}:beam*max(0.,sun.z))); // The mean lit ground.
}
// Broken walls, see rock::carve. The smooth ground is found first, then the ray walks on until it is inside the rock.
Wall wall(double x,double y){
 P n=pyramid.normal(x,y,max(6.,3*pyramid.around(x,y).step));Wall w;w.lean=sqrt(1-n.z*n.z)/max(.02f,n.z);w.out=V{n.x,n.y,0}.unit();
 // A coarse map smears a wall into a ramp, so there a gentler slope already means rock.
 double smear=style.air?ease(60,500,known(x,y)):0;double loose=style.lineae>0?.22:0; // Ridges of rubble stay ridges of rubble.
 w.steep=style.cliffs*ease(mix(.68,.42,smear)+loose,mix(1.15,.80,smear)+loose,w.lean);
 if(w.steep>0&&style.chaos>0){ // A crest is cut from one side only as deep as it is broad. Cut from both sides, it would leave an upright board.
   P m=pyramid.normal(x-6*w.out.x,y-6*w.out.y,max(6.,3*pyramid.around(x,y).step));w.steep*=ease(-.15,.25,(m.x*w.out.x+m.y*w.out.y)/max(.02f,m.z)/w.lean);}
 return w;
}
// Joints and beds waver a little, as if rock had crumbled along them. Ruler-straight ones look drawn.
double cut(V p,double foot,const Wall &w){
 double X=p.x+offx,Y=p.y+offy,Z=p.z+zero+(p.x*p.x+p.y*p.y)/(2*R),a=0,b=0;
 if(style.chaos>0||style.lineae>0){ // Ice has neither beds nor joints. It breaks in shells and splinters of every size.
   double c=0;int q=0;for(double l=26;l>max(3*foot,.10);l*=.52,q++){double n=rock::wave(X/l+.4*q,Y/l,Z/(l*(q%2?.55:.8)),seed+611+q);c+=l*.19*ease(3,6,l/foot)*(q%2?1.1-2.2*abs(n):1.6*max(-.1,n)+.2);}
   return w.steep*max(0.,c);
 }
 for(double l=1.7,k=.26;l>max(2*foot,.12);l*=.4,k*=.45){a+=k*rock::wave(X/l,Y/l,Z/l,seed+601);b+=k*rock::wave(X/l,Y/l,Z/l,seed+607);}
 return w.steep*rock::carve(X+a,Y+b,Z+.8*a-.5*b,max(foot,.26),strata);
}
bool solid(V p,double foot,const Wall &w,double &c){c=w.steep>0?cut(p,foot,w):0;return p.z<pyramid.height(p.x+w.out.x*c,p.y+w.out.y*c);}
double find(V o,V d,double far,double foot,double spread,double skip=0){
 double t=pyramid.trace(o.x,o.y,o.z,d.x,d.y,d.z,far,skip);if(!walls)return t;
 // Steps of uneven length, so that grazing rays leave no rings.
 terra::Dice dice{terra::stir(uint32_t(fabs(d.x+o.x)*7.3e6)*7919u^uint32_t(fabs(d.y+o.y)*7.3e6)*104729u^uint32_t(fabs(d.z+o.z)*7.3e6))};
 for(int turn=0;turn<24&&t>=0;turn++){
   V p=o+d*t;Wall w=wall(p.x,p.y);double f=foot+spread*t,before=t;if(w.steep<=0||f>12)return t;
   bool left=false;
   for(int i=0;i<170;i++){
     p=o+d*t;w=wall(p.x,p.y);double over=p.z-pyramid.height(p.x,p.y),c;if(over>0&&i){left=true;break;}
     if(solid(p,f,w,c)){
       double a=before,b=t;if(i)for(int s=0;s<6;s++){double m=.5*(a+b),e;V q=o+d*m;if(solid(q,f,wall(q.x,q.y),e))b=m;else a=m;}
       return i?a:t;}
     before=t;t+=max(max(f,.04)*(1+.04*i),.22*(c+over/max(.5,w.lean)))*(.6+.8*dice());if(t>far)return -1;
   }
   if(!left)return t;
   t=pyramid.trace(o.x,o.y,o.z,d.x,d.y,d.z,far,t);
 }
 return t;
}
V wallNormal(V p,double foot,const Wall &w){
 V n=widen(pyramid.normal(p.x,p.y,max(4.,3*pyramid.around(p.x,p.y).step)));double e=max(.004,.7*foot),c=cut(p,foot,w);
 return (n+V{cut(p+V{e,0,0},foot,w)-c,cut(p+V{0,e,0},foot,w)-c,cut(p+V{0,0,e},foot,w)-c}*(1/e)).unit();
}
bool shaded(V p,V to,double foot=0){
 if(models.blocks(p,to))return true;
 if((foot>0?find(p,to,1e9,foot,0):pyramid.trace(p.x,p.y,p.z,to.x,to.y,to.z,1e9))>=0)return true;
 return field.trace(p.x,p.y,p.z,narrow(to),1e6,true).stone>=0;
}
V tint(double x,double y){V m=sampleGrid<true>(x,y);double v=m.dot({.26,.62,.12});return mix(white,m*(1/max(.03,v)),.46)*(.64+.36*v);}
// Share of the light that rough, dark ground sends to the eye. Lunar-Lambert mixture, brighter with the Sun behind the camera.
double reflect(V n,V to,V d,double dark){
 double i=n.dot(to);if(i<=0)return 0;double e=max(.03,-n.dot(d)),c=-d.dot(to);
 double surge=1+style.opposition*(.55/(1+tan(min(1.5,.5*acos(clamp(c,-1.,1.))))/.09)+.35*pow(max(0.,c),3));
 return mix(i,2*i/(i+e),dark)*surge/(1+.35*dark);
}
struct Dust{V color;double cover;};
V soil(double x,double y,double z,double foot,V n,double rock,V &bump){
 const double X=x+offx,Y=y+offy;V c=base*tint(x,y);double pitted=0;
 auto seen=[&](double size){return ease(1.6,5,size/foot);}; // Nothing finer than a pixel.
 double broad=terra::waves(X/60,Y/60,3,seed+71,.6)*seen(30),mid=terra::waves(X/4.3,Y/4.3,3,seed+73,.6)*seen(2),fine=terra::waves(X/.21,Y/.21,3,seed+79,.65)*seen(.10),grain=terra::waves(X/.013,Y/.013,2,seed+83,.8)*seen(.009);
 if(style.lineae>0){ // Salty, reddish ice along the ridges, and dark lag in the rubble.
   double p=pyramid.around(x,y).step;terra::Block b;b.x=X;b.y=Y;if(style.chaos>0)b=terra::chaos(X,Y,3800,style.chaos,seed+611,p);
   double stain=lineae.at(b.x,b.y,max(p,foot*.5)).stain*b.old+.75*(1-b.plain);
   stain*=clip(.72+.35*mid+.35*broad)*(1-.35*ease(.90,.70,n.z));c=c*mix(V{1,1,1},V{.60,.42,.28},clip(stain));
 }
 if(style.dunes>0){ // Dark organic sand on the dunes, paler firm ground in the corridors.
   double h=terra::dunes(X,Y,27*style.dunes,sin(style.wind),cos(style.wind),seed+621);c=c*mix(V{1.65,1.6,1.55},V{1,1,1},ease(.0,.10,h+.03*mid+.02*broad));
   // Coarse grains collect on the crests of ripples.
   double wx=sin(style.wind),wy=cos(style.wind),sort=.16*seen(.07)*terra::ripples(X,Y,.13,wx,wy,seed+937)+.13*seen(1.2)*terra::ripples(X,Y,2.4,wx,wy,seed+931);c=c*(1-sort*ease(.05,.2,h));}
 double wideP=terra::waves(X/700,Y/700,4,seed+69,.6)*seen(300);
 double grit=terra::waves(X/.055,Y/.055,2,seed+81,.8)*seen(.035),vast=terra::waves(X/2600,Y/2600,4,seed+67,.6)*seen(900);
 double v=1+.12*vast+.11*wideP+.11*broad+.09*mid+.09*fine+.11*grit+.20*grain;
 V loose=c*v;
 // Dark sand collects in hollows, bright dust on what is left alone.
 double sand=style.dust*ease(-.1,.9,terra::waves(X/17+4,Y/17,3,seed+89,.6)+.4*mid);sand=max(sand,style.dust*ease(.15,.8,vast+.5*wideP));loose=mix(loose,loose*V{.62,.68,.76},.8*sand);
 // Beds crop out on slopes of worlds with wind. The lower the slope, the more debris hides them.
 if(style.air&&style.bedrock>0){
   double S=sqrt(max(0.,1-n.z*n.z))/max(.2,n.z),out=ease(.10,.42,S+.10*broad+.08*wideP)*(1-rock);
   if(out>0){double level=z+.04*X-.02*Y+6*terra::wave(X/400,Y/400,seed+95),bed=terra::wave(level/23,X/3000,seed+99)*seen(20)+.8*terra::wave(level/6.5,X/1200,seed+100)*seen(6)+.5*terra::wave(level/1.9,X/400,seed+102)*seen(1.8);
     loose=loose*max(.4,1+.34*out*bed);}
 }
 if(rock>0){
   double level=z+.05*X-.03*Y+2*terra::wave(X/90,Y/90,seed+97),bed=terra::wave(level/3.1,X/400,seed+101)*seen(3)+.7*terra::wave(level/.8,X/150,seed+103)*seen(.8);
   double stain=terra::waves(X/1.3,(Y+z)/1.3,4,seed+107,.6)*seen(.6);
   V stone=mix(c,V{1,1,1}*c.dot({.3,.5,.2}),style.air?.12:0)*((style.air?.88:1.02)+.16*bed+.16*stain+.6*(v-1));
   double lie=style.air?ease(.72,.97,n.z+.12*mid)*.72:.5;
   if(style.slabs>0){ // Bare lava swept clean, a little different from plate to plate. Dark grit stays in the joints.
     double p=pyramid.around(x,y).step;auto s=terra::slabs(X,Y,style.slabs,seed+631,p);
     stone=stone*(1.55*(1+.16*(terra::part(s.id)-.5)*seen(.7))*(1-.35*s.crack));loose=loose*.62;
     // Pits left by gas, and scaly weathering.
     double some=ease(.0,.7,terra::waves(X/.9,Y/.9,2,seed+640)),pit=some*(.5*ease(.38,.7,terra::wave(X/.019,Y/.019,seed+641))*seen(.018)+.8*ease(.32,.6,terra::wave(X/.008,Y/.008,seed+643))*seen(.007)),scale=terra::waves(X/.33,Y/.33,4,seed+645,.7)*seen(.15);
     stone=stone*(1-.42*min(1.,pit))*(1+.16*scale);pitted=pit*rock;
     lie=clip(.10+.42*ease(-.1,.8,mid+.6*scale+.3*broad+.35*grit));}

   loose=mix(loose,mix(stone,loose,lie),rock);
 }
 // Finer tilt than the grid holds.
 double step=pyramid.around(x,y).step;double a=0,b=0,s=4*step;
 if(pitted>0){a+=.8*pitted*terra::wave(X/.016,Y/.016,seed+647);b+=.8*pitted*terra::wave(X/.016+7,Y/.016,seed+647);}
 for(int k=0;k<5&&s>2.*foot;k++,s*=.5){double w=(.17+.12*rock)*rough*seen(s);if(s<.006)w*=2.2;a+=w*terra::wave(X/s,Y/s,seed+109+k);b+=w*terra::wave(X/s+17.3,Y/s+5.1,seed+113+k);}
 bump={a,b,0};
 return {max(.001,loose.x),max(.001,loose.y),max(.001,loose.z)};
}
// A calm sea of liquid methane: nearly black from above, a mirror of the haze toward the horizon.
V sea(V p,V d,double foot){
 double X=p.x+offx,Y=p.y+offy,a=0,b=0;
 for(double l=9,k=.0035;l>.25;l*=.52){double w=k*ease(1.2,4,l/foot);a+=w*terra::wave(X/l,Y/l*1.6,seed+701);b+=w*terra::wave(X/l+9,Y/l*1.6,seed+702);}
 double gust=ease(-.1,.5,terra::waves(X/160,Y/900,3,seed+703));V n=V{a*(.35+gust),b*(.35+gust),1}.unit();
 double c=max(.001,-n.dot(d)),f=.0141+.9859*pow(1-c,5);V q=(d+n*(2*c)).unit();q.z=max(q.z,.0005);q=q.unit();
 V o=p+V{0,0,max(.002,.3*foot)},col=skyward(q);double g=pyramid.trace(o.x,o.y,o.z,q.x,q.y,q.z,60000);auto s=field.trace(o.x,o.y,o.z,narrow(q),g>0?g:200.);
 if(s.stone>=0||g>=0){double t=s.stone>=0?s.t:g;V e=o+q*t;if(s.stone>=0||!flooded(e.x,e.y,e.z)){V m=s.stone>=0?widen(s.normal):widen(pyramid.normal(e.x,e.y,.02*t));
   V tone=s.stone>=0&&!style.palette.empty()?style.palette[0]:base*tint(e.x,e.y);col=air(q,tone*domeUp*(.55+.45*m.z),t);}}
 return col*f+base*domeUp*(.10*(1-f));
}
V stoneColor(const terra::Seen &h,V p,double foot,V &n){
 const auto &s=field.stones[h.stone];terra::Dice d{terra::stir(s.key,77)};
 V c=style.palette.empty()?base:style.palette[min<int>(style.palette.size()-1,d()*style.palette.size())];c=c*(.72+.56*d());
 P q=h.local*s.size;P o{float(d()*50),float(d()*50),float(d()*50)};
 auto seen=[&](double size){return float(ease(1.6,5,size/foot));};
 float broad=terra::waves(h.local*1.9f+o,3,seed+7,.6f),spots=terra::waves(q*38.f+o,3,seed+8,.65f)*seen(.02),grain=terra::waves(q*240.f+o,2,seed+9,.8f)*seen(.0035);
 c=c*max(.25,1+.13*broad+.15*spots+.22*grain);
 // Dust lies on top faces and in the lee. Rubbed edges stay bare.
 V dirt=base*tint(p.x,p.y);double lie=ease(.45,.98,n.z+.20*broad+.12*spots)*(style.air?.88:.55)*(.45+.55*d());
 double foot0=clip(1-(p.z-pyramid.height(p.x,p.y))/(.35*s.size));lie=max(lie,.75*foot0*foot0*(.6+.4*broad));
 c=mix(c,dirt,clip(lie));
 P e1=q*95.f+o,e2=q*310.f+o;float w1=.15f*seen(.011),w2=.17f*seen(.0032),w0=.10f*seen(s.size*.12);P e0=h.local*11.f+o;
 V t{w0*terra::wave(e0,1)+w1*terra::wave(e1,2)+w2*terra::wave(e2,3),w0*terra::wave(e0,4)+w1*terra::wave(e1,5)+w2*terra::wave(e2,6),w0*terra::wave(e0,7)+w1*terra::wave(e1,8)+w2*terra::wave(e2,9)};
 // Every size between the shape of a large boulder and its grain.
 for(float l=s.size*.05f;l>.03f;l*=.45f){float w=.11f*seen(l);if(w<=0)break;P e=q*(1/l)+o;t=t+V{w*terra::wave(e,11),w*terra::wave(e,12),w*terra::wave(e,13)};c=c*(1+.8f*w*terra::wave(e,14));}
 n=(n+t*(1-.55*clip(lie))).unit();
 return {max(.001,c.x),max(.001,c.y),max(.001,c.z)};
}
V color(V d,V key,DiskCount *counts,unsigned long long &seenGround,V behind){
 const V eyeAt{0,0,eye};
 double t=find(eyeAt,d,1e9,.002,px);
 auto hit=field.trace(0,0,eye,narrow(d),t>0?t:1e9);
 double near=hit.stone>=0?hit.t:t>0?t:1e20;auto solid=models.trace(eyeAt,d,near);
 if(neighbor>=0&&solid.index>=0&&models.faces[solid.index].id>=nearby)return neighborLight(solid,d,key,counts);
 bool foreground=near<1e19||solid.index>=0;seenGround+=foreground;
 V col{};
 if(!foreground||!planets.empty())col=sky(d,counts,foreground,behind);
 if(solid.index>=0){col=modelLight(solid.index,d,solid.t,overcast?V{0,0,1}:key);t=solid.t;}
 else if(foreground&&hit.stone<0&&style.liquid>0&&flooded(d.x*near,d.y*near,eye+d.z*near)){t=near;col=sea(eyeAt+d*t,d,t*px);}
 else if(foreground){
   t=near;V p=eyeAt+d*t;double foot=t*px;V n,smoothN,albedo;double dark=.55,rough0=0;Wall w;
   if(hit.stone>=0){n=smoothN=widen(hit.normal);albedo=stoneColor(hit,p,foot,n);dark=.35;}
   else{
     if(walls)w=wall(p.x,p.y);
     auto plain=[&]{
       V q{p.x,p.y,pyramid.height(p.x,p.y)},bump;n=widen(pyramid.normal(q.x,q.y,foot));smoothN=n;
       albedo=soil(q.x,q.y,q.z,foot/sqrt(max(.04,min(1.,-n.dot(d)*1.4))),n,pyramid.rock(q.x,q.y),bump);n=(n+bump).unit();return q;};
     if(w.steep>.02&&foot<12){ // Bare rock wall, which begins in patches where the slope grows steep.
       plain();V soilN=n,ground=albedo;double part=ease(.02,.45,w.steep);
       rough0=max(.004,foot);n=smoothN=wallNormal(p,rough0,w);double X=p.x+offx,Y=p.y+offy,Z=p.z+zero;
       // Broken faces are rough at every size that carve() leaves out.
       double hollow=0;{V t{};double l=max(2.6,12*foot),k=.17;for(int q=0;q<9&&l>1.6*foot;q++,l*=.47,k=min(.42,k*1.32)){double g=k*ease(1.6,3,l/foot);
         t=t+V{g*rock::wave(X/l,Y/l,Z/l,seed+500+q),g*rock::wave(X/l,Y/l,Z/l,seed+520+q),g*rock::wave(X/l,Y/l,Z/l,seed+540+q)};hollow+=.30*g*rock::wave(X/l,Y/l,Z/l,seed+560+q);}
         n=(n+t).unit();}
       rock::Tone tone=rock::tone(X,Y,Z,clip(w.steep*2),rough0,strata);if(style.chaos>0||style.lineae>0)tone={1.05f,0.f}; // No varnish on ice.
       V c=base*tint(p.x,p.y),bare=mix(c,white*c.dot({.3,.5,.2}),style.air?.22:0)*(style.air?.66:1.05)*(1+hollow);
       double much=style.air?1.25:.5,dirt=ease(.74,.95,smoothN.z+.4*hollow)*.85;bare=bare*(1+much*(tone.light-1))*V{1+.10*much*tone.warm,1,1-.10*much*tone.warm};
       albedo=mix(bare,c,max(dirt,1-clip(w.steep*2.5)));dark=.25;
       albedo=mix(ground,albedo,part);n=mix(soilN,n,part).unit();
     }else p=plain();
   }
   if(material==0)dark*=.45; // Bright ice scatters many times.
   if(n.dot(d)>-.02)n=(n-d*(n.dot(d)+.02)).unit();
   double lift=max(2e-4,t*1.5e-6)+(hit.stone>=0?.004*field.stones[hit.stone].size:0);if(rough0>0)lift=max(lift,1.5*rough0);V o=p+smoothN*lift;
   V in{};
   if(!overcast&&key.z>-.05){
     double f=reflect(n,key,d,dark);
     if(f>0&&smoothN.dot(key)>-.02&&!shaded(o,key,rough0))in=beam*(aether.on?f*aether.sunny(p.x,p.y):f);
   }
   // Light from every other direction: sky where it is open, lit ground where it is not.
   uint32_t seq=uint32_t(fabs(d.x)*4.1e6)*7919u^uint32_t(fabs(d.y)*4.1e6)*104729u^uint32_t(fabs(d.z)*4.1e6);terra::Dice dice{terra::stir(seq)};
   const int rays=spp==1?6:spp<=4?3:2;V sum{},a=(abs(n.z)<.8?V{n.y,-n.x,0}:V{0,n.z,-n.y}).unit(),b{n.y*a.z-n.z*a.y,n.z*a.x-n.x*a.z,n.x*a.y-n.y*a.x};
   for(int i=0;i<rays;i++){
     double u=(i+dice())/rays,w=2*PI*dice(),r=sqrt(u);V q=a*(r*cos(w))+b*(r*sin(w))+n*sqrt(1-u);if(q.dot(smoothN)<=0){sum=sum+albedo*domeUp*.3;continue;}
     double g=rough0>0?find(o,q,400,max(rough0,.12),.04):pyramid.trace(o.x,o.y,o.z,q.x,q.y,q.z,3000);auto s=field.trace(o.x,o.y,o.z,narrow(q),g>0?g:60.);
     if(s.stone<0&&g<0){sum=sum+skyward(q);continue;}
     double at=s.stone>=0?s.t:g;V e=o+q*at,m=s.stone>=0?widen(s.normal):widen(pyramid.normal(e.x,e.y,at*.05));
     V tone=s.stone>=0&&!style.palette.empty()?style.palette[0]*.6+base*.4:base*tint(e.x,e.y),lit=domeUp*(.35+.3*m.z);
     double c=m.dot(key);if(!overcast&&c>0&&!shaded(e+m*(1e-3+at*1e-3),key))lit=lit+beam*c;
     if(material==0&&!overcast)lit=lit+around*.15; // Light goes on bouncing between faces of bright ice.
     sum=sum+tone*lit;
   }
   in=in+sum*(1./rays);
   col=albedo*in;
   if(material==0&&!overcast){double shine=pow(sat(n.dot((key-d).unit())),60)*.05;if(in.x>.5*beam.x)col=col+beam*shine;}
 }
 col=air(d,col,foreground?t:-1);
 for(auto &f:features)if(f.kind==0)col=plume(col,d,foreground?t:1.e10,f);
 return col;
}
void start(){if(style.air)hue=hue*1.5;light();lens=color;dusty=reflect;natural=[](V p,V to){return shaded(p,to);};}
}
