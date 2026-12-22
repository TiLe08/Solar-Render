#pragma once
// The ground of scenes with a "surface" setting. Included by render.cpp, whose light, sky and models it shares.
// Measured heights first, then relief that wind, water or impacts would leave below their grid,
// then stones. Light comes from the Sun, from the whole sky and from one bounce off the ground around.
#include "rock/pyramid.hpp"
#include "rock/erosion.hpp"
#include "rock/stones.hpp"
namespace ground{
using terra::P;using terra::ease;using terra::clip;
struct Style{bool on=false,air=false;int n=1025;
 double gullies=0,ripples=0,bedrock=0,mountains=0,wind=0,dust=0,share=0,opposition=0,kinds[4]{};vector<V> palette;vector<double> grid;} style;
terra::Pyramid pyramid;terra::Field field;
V dome[64*24],domeUp{},around{};double zero=0; // Height of the ground at the camera, m.
P narrow(V v){return {float(v.x),float(v.y),float(v.z)};}
V widen(P p){return {p.x,p.y,p.z};}
V widen(V v){return v;}
int read(){
 if(readnum()==0)return 0;
 style.on=true;style.n=readnum();style.air=readnum()>0;
 style.gullies=readnum();style.ripples=readnum();style.bedrock=readnum();style.mountains=readnum();style.wind=readnum()*rad;
 style.dust=readnum();style.share=readnum();style.opposition=readnum();for(double &k:style.kinds)k=readnum();
 int colors=readnum();for(int i=0;i<colors;i++)style.palette.push_back(readv());
 for(size_t i=0;i<levels.size();i++)style.grid.push_back(readnum());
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
// Finest wavelength that the measured grid can hold at a distance from the camera.
double known(double r){
 if(levels.empty())return 1e9;
 for(size_t k=0;k<levels.size();k++)if(r<levels[k].edge||k+1==levels.size()){
   double a=2.4*max(style.grid[k],levels[k].step);if(k+1==levels.size())return a;
   return mix(a,2.4*max(style.grid[k+1],levels[k+1].step),smooth((r/levels[k].edge-.6)*2.5));}
 return 1e9;
}
void shape(const terra::Pyramid::Level &l,const terra::Pyramid::Level *outer,double x,double y,double &z,double &rock){
 const double X=x+offx,Y=y+offy,s=l.step,size=6*s,r=max(abs(x),abs(y)),limit=known(r);
 double gx=0,gy=0;if(outer)terra::Pyramid::curve(*outer,x,y,&gx,&gy);
 double steep=hypot(gx,gy);const uint32_t key=seed*31u+uint32_t(lround(log2(s)*8))*977u;
 double miss=ease(1.25,.55,size/limit);
 // Rolling country, or mountains, where nobody has measured anything.
 if(levels.empty()&&size<12000&&size>s){
   double big=size>400?1:pow(size/400,.12);
   if(size>150)z+=size*(.006*rough)*terra::wave(X/size,Y/size,key)*big;
   if(style.mountains>0&&size>250){
     double far=ease(1500,9000,hypot(x,y))*ease(12500,5000,size);
     double w=1-abs(terra::wave(X/size+3.7,Y/size+1.9,key+5));
     z+=style.mountains*far*min(1.,size/7000)*(w*w-.55)*.9;
   }
 }
 double hard=max(ease(.58,.85,steep),.0);
 if(size<=min(limit*1.25,levels.empty()?900.:1e9)){
   // Ordinary roughness. Loose soil is smoother than rock at every size, and creeps smooth below the size of a hill.
   double soil=size>4?.0085:.0085+.026*ease(4,.12,size),a=(soil+.030*steep*ease(.1,.6,steep)*(style.air?1:.45)+.045*hard)*rough;
   double n=terra::wave(X/size,Y/size,key);if(hard>0)n=mix(n,1-2*abs(terra::wave(X/size*1.1+5,Y/size*1.1,key+2)),hard*.8);
   z+=size*a*miss*n;
   if(style.gullies>0&&size>1.5)z+=size*style.gullies*miss*.115*terra::gullies(X,Y,size*.9,gx,gy,key+11)*(size<10?.6:1);
 }
 // Craters below the grid of the map. Wind fills the small ones.
 double wide=16*s;
 if(craters>0&&wide<limit*2.2&&wide<3000&&wide>(style.air?6:.35)){
   double soft=ease(.9,.35,steep)*ease(2.2,1.3,wide/limit);
   z+=soft*terra::craters(X,Y,wide,craters*(style.air?.6:1),key+23)*(style.air?.55:1);
 }
 if(outer){ // Bedrock shows in patches, the same ones at every level.
   double patch=terra::waves(X/38,Y/38,4,seed+901,.6)+.5*terra::wave(X/7,Y/7,seed+907);
   rock=style.bedrock>0?ease(.95-1.5*style.bedrock,1.35-1.5*style.bedrock,patch)*ease(.7,.3,steep):0;
   const double plate=.75;
   if(rock>0&&s<plate/9&&s>=plate/18)z+=rock*plate*terra::pavement(X,Y,plate,seed+911).z*1.1;
   rock=max(rock,hard);
   if(style.ripples>0){
     double wx=sin(style.wind),wy=cos(style.wind),calm=ease(.45,.15,steep)*(1-.92*rock);
     double sand=ease(.95-1.3*style.ripples,1.5-1.3*style.ripples,terra::waves(X/26+9,Y/26,3,seed+921,.55))*calm;
     if(sand>0&&s<=.17&&s>.085)z+=sand*2.4*.085*terra::ripples(X,Y,2.4,wx,wy,seed+931);
     double small=ease(.2,.9,sand+.45*terra::wave(X/3.1,Y/3.1,seed+933))*calm;
     if(small>0&&s<=.0156&&s>.0078)z+=small*.13*.075*terra::ripples(X,Y,.13,wx,wy,seed+937);
   }
   if(s<.03&&s>=.0078){ // Clods.
     double c=terra::wave(X/size*.8,Y/size*.8,key+41);z+=size*.05*rough*(1-.8*rock)*(style.air?.4:1)*max(0.,c-.15);
   }
 }
}
void raise(double az,double hfov,V key){
 zero=0;zero=base0(0,0);double wide=levels.empty()?60000:levels.back().edge/1.001;
 double first=style.n>=2049?.004:.008;
 pyramid.build(first,style.n,wide,base0,shape);reach=pyramid.reach;
}
double facet(double x,double y,double e){return hypot(pyramid.height(x+e,y)-pyramid.height(x-e,y),pyramid.height(x,y+e)-pyramid.height(x,y-e))/(2*e);}
// Stones by size class, each as far out as it is larger than a pixel and a half. Only in view, plus a margin for shadows.
void scatter(const function<bool(double,double,double)> &taken,double az,double hfov){
 if(style.share<=0&&boulders<=0)return;
 field.carve(style.kinds,seed+55,style.n>=2049?64:40);
 double half=min(PI,hfov*rad*.5*1.25+.12);const double top=style.air?3.:9.;
 vector<vector<terra::Stone>> made;
 for(double a=.004;a<30;a*=1.4142){
   double b=a*1.4142,mid=sqrt(a*b),count=mid<top?terra::census(max(a,.004),b,style.share,style.air):0;
   // Under a centimeter or two the landing site counts end. Gravel goes on with a gentler law.
   if(a<.03)count=min(count,terra::census(.03,.0424,style.share,style.air)*pow(.0357/mid,2.1));
   if(boulders>0&&a>=3)count+=boulders*.00026*1.0*(pow(a/10,-2.9)-pow(b/10,-2.9)); // Census of Bennu, DellaGiustina et al. 2019.
   if(count<=0)continue;
   double far=min({mid/(1.3*px),mid<.03?14.:4000.,reach*.6}),near=1.1+1.9*b,area=half*(far*far-near*near);if(area<=0)continue;
   long total=min(260000.,count*area*2.2+terra::part(terra::stir(seed+int(a*1000))));
   terra::Dice d{terra::stir(seed*7u+uint32_t(a*100000))};
   for(long i=0;i<total;i++){
     double t=az*rad+(2*d()-1)*half,r=sqrt(mix(near*near,far*far,d())),x=r*sin(t),y=r*cos(t),D=mix(a,b,sq(d())),pick=d();
     double X=x+offx,Y=y+offy,patch=terra::waves(X/11,Y/11,4,seed+61,.7)+.6*terra::wave(X/1.7,Y/1.7,seed+67)*ease(.5,.1,mid);
     double S=facet(x,y,max(.6*D,.05)),sand=0;
     double keep=clamp(.42+.62*patch,.02,1.)*(1+.9*ease(.35,.6,S)*ease(.95,.7,S))*ease(1.15,.8,S)*(1-sand);
     if(pick>keep||(taken&&taken(x,y,D*.5)))continue;
     double e=D*.4,h=pyramid.height(x,y);P up=P{float(pyramid.height(x-e,y)-pyramid.height(x+e,y)),float(pyramid.height(x,y-e)-pyramid.height(x,y+e)),float(2*e)}.unit();
     double low=min({h,pyramid.height(x-e,y),pyramid.height(x+e,y),pyramid.height(x,y-e),pyramid.height(x,y+e)});
     field.set(x,y,mix(h,low,.6),up,D,mix(.06,.62,pow(d(),1.2)),d,D/r<26*px);
   }
 }
 // Soil banks up against stones that have lain for long.
 for(auto &l:pyramid.levels)if(l.step<.13){
   for(auto &s:field.stones){
     if(s.size<l.step*4||s.size>40*l.step*8)continue;double w=s.size*2.1;if(max(abs(s.x),abs(s.y))+w>=l.half)continue;
     if(terra::part(terra::stir(s.key,9))<.3)continue;double tall=s.size*.16*terra::part(terra::stir(s.key,10));
     int i0=ceil((s.x-w)/l.step)+l.n/2,i1=floor((s.x+w)/l.step)+l.n/2,j0=ceil((s.y-w)/l.step)+l.n/2,j1=floor((s.y+w)/l.step)+l.n/2;
     for(int j=j0;j<=j1;j++)for(int i=i0;i<=i1;i++){
       double x=(i-l.n/2)*l.step-s.x,y=(j-l.n/2)*l.step-s.y,q=hypot(x,y)/s.size;if(q>=2.1)continue;
       l.z[size_t(j)*l.n+i]+=tall*ease(2.1,.7,q)*(1+.5*terra::wave(x/s.size*1.7,y/s.size*1.7,s.key));
     }
   }
 }
 pyramid.index();field.index();
}
V skyward(V d){
 if(d.z<0)return around;
 double u=(atan2(d.x,d.y)/(2*PI)+1)*64,v=clamp(sqrt(d.z)*24-.5,0.,22.999);int i=u,j=v;u-=i;v-=j;
 return mix(mix(dome[j*64+i%64],dome[j*64+(i+1)%64],u),mix(dome[(j+1)*64+i%64],dome[(j+1)*64+(i+1)%64],u),v);
}
// Color of the sky without the Sun and other bodies, seen through all of the air.
V air(V d,V col,double t){
 if(overcast&&!ambient)return t>0?mix(veil*.86,col,exp(-t/sight)):col;
 if(haze<=0||overcast)return col;
 double m=max(0.,d.z),k=fb(d.x*8+d.y*6,m*47,6),g=exp(-m*12)*(.47+1.20*k+.68*fb(d.x*21,d.z*119,4));
 if(t<=0)return mix(col,hue*.23,sat(smooth(sun.z*8)*haze*(.08+.39*max(0.,g))));
 // Distant ground fades into the sky right above it.
 V flat=V{d.x,d.y,.012}.unit();return mix(skyward(flat),col,exp(-t*haze*2.0e-5));
}
void light(){
 double keep=solarRad,pixel=px;solarRad=px=0;vector<SkyBody> bodies;bodies.swap(planets);
 for(int j=0;j<24;j++)for(int i=0;i<64;i++){
   double z=sq((j+.5)/24),a=2*PI*i/64,q=sqrt(1-z*z);V d{q*sin(a),q*cos(a),z};
   dome[j*64+i]=overcast?beam:air(d,sky(d,nullptr,false),-1);
   double w=(2.*j+1)/(24*24)*2*z/64;domeUp=domeUp+dome[j*64+i]*w;
 }
 bodies.swap(planets);solarRad=keep;px=pixel;
 around=base*(domeUp+(overcast?V{}:beam*max(0.,sun.z))); // The mean lit ground.
}
bool shaded(V p,V to,double skip=0){
 if(models.blocks(p,to))return true;
 if(pyramid.trace(p.x,p.y,p.z,to.x,to.y,to.z,1e9,skip)>=0)return true;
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
 const double X=x+offx,Y=y+offy;V c=base*tint(x,y);
 auto seen=[&](double size){return ease(1.6,5,size/foot);}; // Nothing finer than a pixel.
 double broad=terra::waves(X/60,Y/60,3,seed+71,.6)*seen(30),mid=terra::waves(X/4.3,Y/4.3,3,seed+73,.6)*seen(2),fine=terra::waves(X/.21,Y/.21,3,seed+79,.65)*seen(.10),grain=terra::waves(X/.013,Y/.013,2,seed+83,.8)*seen(.009);
 double wideP=terra::waves(X/700,Y/700,4,seed+69,.6)*seen(300);
 double v=1+.07*wideP+.09*broad+.10*mid+.12*fine+.20*grain;
 V loose=c*v;
 // Dark sand collects in hollows, bright dust on what is left alone.
 double sand=style.dust*ease(-.1,.9,terra::waves(X/17+4,Y/17,3,seed+89,.6)+.4*mid);loose=mix(loose,loose*V{.66,.72,.80},.75*sand*seen(6));
 if(rock>0){
   double level=z+.05*X-.03*Y+2*terra::wave(X/90,Y/90,seed+97),bed=terra::wave(level/3.1,X/400,seed+101)*seen(3)+.7*terra::wave(level/.8,X/150,seed+103)*seen(.8);
   double stain=terra::waves(X/1.3,(Y+z)/1.3,4,seed+107,.6)*seen(.6);
   V stone=mix(c,V{1,1,1}*c.dot({.3,.5,.2}),style.air?.30:0)*(1.02+.16*bed+.16*stain+.6*(v-1));
   double lie=style.air?ease(.72,.97,n.z+.12*mid)*.72:.5;
   loose=mix(loose,mix(stone,loose,lie),rock);
 }
 // Finer tilt than the grid holds.
 double step=pyramid.around(x,y).step;double a=0,b=0,s=4*step;
 for(int k=0;k<4&&s>2.5*foot;k++,s*=.5){double w=(.15+.12*rock)*rough*seen(s);if(s<.006)w*=2.2;a+=w*terra::wave(X/s,Y/s,seed+109+k);b+=w*terra::wave(X/s+17.3,Y/s+5.1,seed+113+k);}
 bump={a,b,0};
 return {max(.001,loose.x),max(.001,loose.y),max(.001,loose.z)};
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
 n=(n+t*(1-.55*clip(lie))).unit();
 return {max(.001,c.x),max(.001,c.y),max(.001,c.z)};
}
V color(V d,V key,DiskCount *counts,unsigned long long &seenGround,V behind){
 const V eyeAt{0,0,eye};
 double t=pyramid.trace(0,0,eye,d.x,d.y,d.z,1e9);
 auto hit=field.trace(0,0,eye,narrow(d),t>0?t:1e9);
 double near=hit.stone>=0?hit.t:t>0?t:1e20;auto solid=models.trace(eyeAt,d,near);
 if(neighbor>=0&&solid.index>=0&&models.faces[solid.index].id>=nearby)return neighborLight(solid,d,key,counts);
 bool foreground=near<1e19||solid.index>=0;seenGround+=foreground;
 V col{};
 if(!foreground||!planets.empty())col=sky(d,counts,foreground,behind);
 if(solid.index>=0){col=modelLight(solid.index,d,solid.t,overcast?V{0,0,1}:key);t=solid.t;}
 else if(foreground){
   t=near;V p=eyeAt+d*t;double foot=t*px;V n,smoothN,albedo;double dark=.55;
   if(hit.stone>=0){n=smoothN=widen(hit.normal);albedo=stoneColor(hit,p,foot,n);dark=.35;}
   else{
     p.z=pyramid.height(p.x,p.y);n=widen(pyramid.normal(p.x,p.y,foot));smoothN=n;V bump;
     double rock=pyramid.rock(p.x,p.y);albedo=soil(p.x,p.y,p.z,foot/max(.12,min(1.,-n.dot(d)*1.4)),n,rock,bump);n=(n+bump).unit();
   }
   if(material==0)dark*=.45; // Bright ice scatters many times.
   if(n.dot(d)>-.02)n=(n-d*(n.dot(d)+.02)).unit();
   double lift=max(2e-4,t*1.5e-6)+(hit.stone>=0?.004*field.stones[hit.stone].size:0);V o=p+smoothN*lift;
   V in{};
   if(!overcast&&key.z>-.05){
     double f=reflect(n,key,d,dark);
     if(f>0&&smoothN.dot(key)>-.02&&!shaded(o,key))in=beam*f;
   }
   // Light from every other direction: sky where it is open, lit ground where it is not.
   uint32_t seq=uint32_t(fabs(d.x)*4.1e6)*7919u^uint32_t(fabs(d.y)*4.1e6)*104729u^uint32_t(fabs(d.z)*4.1e6);terra::Dice dice{terra::stir(seq)};
   const int rays=spp==1?6:spp<=4?3:2;V sum{},a=(abs(n.z)<.8?V{n.y,-n.x,0}:V{0,n.z,-n.y}).unit(),b{n.y*a.z-n.z*a.y,n.z*a.x-n.x*a.z,n.x*a.y-n.y*a.x};
   for(int i=0;i<rays;i++){
     double u=(i+dice())/rays,w=2*PI*dice(),r=sqrt(u);V q=a*(r*cos(w))+b*(r*sin(w))+n*sqrt(1-u);if(q.dot(smoothN)<=0){sum=sum+albedo*domeUp*.3;continue;}
     double g=pyramid.trace(o.x,o.y,o.z,q.x,q.y,q.z,3000);auto s=field.trace(o.x,o.y,o.z,narrow(q),g>0?g:60.);
     if(s.stone<0&&g<0){sum=sum+skyward(q);continue;}
     double at=s.stone>=0?s.t:g;V e=o+q*at,m=s.stone>=0?widen(s.normal):widen(pyramid.normal(e.x,e.y,at*.05));
     V tone=s.stone>=0&&!style.palette.empty()?style.palette[0]*.6+base*.4:base*tint(e.x,e.y),lit=domeUp*(.35+.3*m.z);
     double c=m.dot(key);if(!overcast&&c>0&&!shaded(e+m*(1e-3+at*1e-3),key))lit=lit+beam*c;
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
void start(){if(style.air)hue=hue*1.5;light();lens=color;natural=[](V p,V to){return shaded(p,to);};}
}
