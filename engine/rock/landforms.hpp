#pragma once
// Whole landforms that no height map shows: the ridges and broken blocks of Europa, the thin lava
// slabs of Venus, the long dunes of Titan. Each one answers for a point, at the grid spacing asked for.
#include "erosion.hpp"
namespace terra{
// Polygons with straight borders. edge: distance to the nearest border, in units of the size.
struct Tile{double edge=9,x=0,y=0;uint32_t id=0;}; // (x, y) runs from the middle of the tile.
inline Tile tiles(double x,double y,uint32_t key,double loose=.8){
 int64_t i=std::floor(x),j=std::floor(y);Tile t;double best=9;double px[25],py[25];int n=0;
 for(int q=-2;q<=2;q++)for(int p=-2;p<=2;p++){
   uint32_t h=cell(i+p,j+q,key);double u=x-(i+p+.5+loose*(part(h)-.5)),v=y-(j+q+.5+loose*(part(stir(h))-.5)),r=u*u+v*v;
   px[n]=u;py[n++]=v;if(r<best){best=r;t.x=u;t.y=v;t.id=h;}}
 for(int k=0;k<n;k++){double dx=t.x-px[k],dy=t.y-py[k],l=std::hypot(dx,dy);if(l<1e-6)continue;
   // The other center lies at (dx, dy) from this one, so the border is half way.
   t.edge=std::min(t.edge,.5*l-(t.x*dx+t.y*dy)/l);}
 return t;
}
// Lines across a plain, oldest first. Younger ones cut through whatever is not wider than they are.
// Europa: ridges come in pairs with a trough between them, 100 to 300 m high and up to a few km wide,
// with slopes of 10 to 35 degrees. Bands are flat strips with many fine furrows.
struct Lineae{
 enum Form{RIDGES,BAND,TROUGH};
 struct Line{double cx,cy,bend,wide,tall,range;int size;Form form;uint32_t key;double stain;}; // An arc around (cx, cy).
 struct Seen{double z=0,stain=0;};
 std::vector<Line> lines;static constexpr int G=64,LAYERS=5;double half[LAYERS]{};std::vector<std::vector<uint16_t>> near;double ox=0,oy=0;
 static double gap(const Line &l,double x,double y,double &along){
   double u=x-l.cx,v=y-l.cy,r=std::hypot(u,v);along=std::atan2(v,u)*l.bend;return r-l.bend;}
 // (x, y): the middle, where the camera stands. share: part of the ground that lines of each size cover.
 void make(double x,double y,double far,double share,uint32_t key){
   ox=x;oy=y;Dice d{stir(key,3)};lines.clear();
   // Stress turned slowly while the lines formed, so they come in a few swarms of directions.
   double swarm[5];for(double &a:swarm)a=d()*TAU*.5;int size=0;
   for(double w=26;w<3300;w*=1.6,size++){
     double range=std::min(far,75*w),n=2*range*share*.20/w;int count=int(n)+(d()<n-int(n));
     while(count>0){
       double a=swarm[int(d()*5)]+.22*(d()+d()-1),off=(2*d()-1)*range,bend=(d()<.5?-1:1)*range*d(2.5,30);int same=std::min(count,d()<.35?1+int(d()*4):1);
       for(int k=0;k<same;k++,count--){
         Line l;l.wide=w*d(.8,1.35)*.5;double r=d();l.form=w>500&&r<.16?BAND:r<.30?TROUGH:RIDGES;if(l.form==BAND)l.wide*=1.8;
         l.tall=l.form==RIDGES?l.wide*d(.13,.36):l.form==BAND?std::min(60.,l.wide*d(.015,.05)):l.wide*d(.12,.25);l.tall=std::min(l.tall,310.);
         double at=off+k*w*d(1.0,1.5);l.cx=x-std::sin(a)*(at-bend);l.cy=y+std::cos(a)*(at-bend);l.bend=std::abs(bend);
         l.range=range;l.size=size;l.key=stir(key,uint32_t(lines.size())+71);l.stain=w>220?std::pow(d(),1.5):0;lines.push_back(l);}
     }
   }
   for(size_t i=lines.size();i>1;i--)std::swap(lines[i-1],lines[size_t(d()*i)]);
   near.assign(LAYERS,{});near.resize(size_t(LAYERS)*G*G);
   for(int k=0;k<LAYERS;k++){half[k]=far*1.05/std::pow(5,LAYERS-1-k);double c=2*half[k]/G;
     #pragma omp parallel for
     for(int j=0;j<G;j++)for(int i=0;i<G;i++)for(size_t q=0;q<lines.size();q++){
       double s,px=x-half[k]+(i+.5)*c,py=y-half[k]+(j+.5)*c;const Line &l=lines[q];
       if(std::abs(gap(l,px,py,s))<c*.72+l.wide*1.9&&std::hypot(px-x,py-y)<l.range+c)near[(size_t(k)*G+j)*G+i].push_back(q);}}
 }
 // step: the grid spacing, so that nothing narrower than a few points shows. known: narrowest feature that a map already holds.
 Seen at(double x,double y,double step,double known=1e9)const{
   Seen out;if(lines.empty())return out;double dx=x-ox,dy=y-oy,r=std::max(std::abs(dx),std::abs(dy));int k=0;while(k<LAYERS&&r>=half[k])k++;if(k==LAYERS)return out;
   int i=std::min(G-1.,(dx/half[k]+1)*G/2),j=std::min(G-1.,(dy/half[k]+1)*G/2);double sum[24]{};
   double far=std::hypot(dx,dy);
   for(uint16_t q:near[(size_t(k)*G+j)*G+i]){const Line &l=lines[q];
     double part=ease(5,10,l.wide/step)*ease(1,.7,far/l.range);if(part<=0)continue;
     double s,d=gap(l,x,y,s);if(std::abs(d)>l.wide*1.9)continue;
     d+=l.wide*(.20*wave(s/(l.wide*7),.5,l.key)+.07*wave(x/(l.wide*.7),y/(l.wide*.7),l.key+1)+.03*wave(x/(l.wide*.2),y/(l.wide*.2),l.key+2));
     double u=std::abs(d)/l.wide,z=0,full=ease(1.25,.9,u);if(u>1.7)continue;
     double side=ease(-.2,.2,d/l.wide),vary=1+.30*lerp(wave(s/(l.wide*5),9.5,l.key+4),wave(s/(l.wide*5),3.5,l.key+4),side);
     if(l.form==RIDGES){
       // Trough, crest at 0.36, then a straight flank of debris that runs out at the foot, and a shallow moat.
       double c=.36,in=u/c;z=u<c?.30+.70*std::pow(in,1.35):u<1?std::pow(1-(u-c)/(1-c),1.18):0;z-=.05*ease(.95,1.12,u)*ease(1.7,1.2,u);
       z=l.tall*(z*vary+(u<1?.10*(1-u)*wave(x/(l.wide*.13),y/(l.wide*.13),l.key+6):0));
       if(u<1)out.stain=std::max(out.stain*(1-full*.7),l.stain*part*(.45+.55*ease(.45,.1,u))*ease(1.1,.65,u));else if(l.stain>.45)out.stain=std::max(out.stain,l.stain*part*.55*ease(1.7,1.05,u));
     }else if(l.form==BAND){
       double furrow=0,a=.5;for(int f=0;f<3;f++,a*=.55){double e=d/l.wide*(9+9*f)+.6*wave(s/(l.wide*2),f*3.1,l.key+8);furrow+=a*(1-2*std::abs(wave(e,s/(l.wide*6),l.key+10+f)));}
       z=l.tall*(1.1*ease(1.05,.85,u)*lerp(.9,1,side)+1.0*furrow*ease(1.,.8,u));out.stain=lerp(out.stain,.35*l.stain,full*part);
     }else z=-l.tall*std::pow(std::max(0.,1-u),1.3)*2*vary+l.tall*.22*ease(.8,1.05,u)*ease(1.7,1.05,u);
     double cut=full*part*(l.form==TROUGH?.5:.93);for(int c=0;c<=l.size;c++)sum[c]*=1-cut;
     sum[l.size]+=z*part*ease(1.25,.55,l.wide*.7/known);
   }
   for(double z:sum)out.z+=z;
   // Where lines cross, their heights do not simply add up. No ridge on Europa is much taller than 300 m.
   out.z=out.z>0?330*std::tanh(out.z/330):130*std::tanh(out.z/130);return out;
 }
};
// Crust that broke into plates, which drifted and froze again in rubble. Blocks keep the old plain on top.
// In Conamara Chaos they stand 130 m high and are 4.8 km wide on average (arxiv.org/abs/2104.12033, counted from 2 km up).
struct Block{double z=0,plain=1,old=1,x=0,y=0;}; // plain: share of clean ice, old: of the old surface. (x, y): where that piece lay before.
inline Block chaos(double x,double y,double size,double share,uint32_t key,double step){
 Block b;b.x=x;b.y=y;
 double wx=x+size*.10*waves(x/(size*.45),y/(size*.45),3,key+1),wy=y+size*.10*waves(x/(size*.45)+7,y/(size*.45),3,key+2);
 double where=share>=1?1:ease(1.05-1.7*share,1.25-1.7*share,waves(x/(size*9),y/(size*9),3,key+3));if(where<=0)return b;
 Tile t=tiles(wx/size,wy/size,key);Dice d{t.id};double keep=d(),in=d(.05,.16),turn=(d()-.5)*.55,sx=(d()-.5)*.35,sy=(d()-.5)*.35,lift=d(70,190),tx=(d()-.5)*.045,ty=(d()-.5)*.045;
 double e=(t.edge-in)*size;if(keep>.62)e=-size*.3; // This one sank or crumbled.
 e+=11*waves(x/150,y/150,2,key+4)+2.2*waves(x/38,y/38,2,key+5)*ease(16,6,step); // Finer wiggles would hang down the cliff like folds of a curtain.
 // A coarse grid turns a sharp edge into a row of teeth, so far cliffs are rounder and wider.
 // A fresh cliff above, and at its foot a ramp of what fell from it, at the angle where rubble comes to rest.
 double sharp=.65*ease(5,1.5,step),wide=std::max(.30*(lift+14)+4,9*step),top=(1-sharp)*ease(0,wide,e)+sharp*clip(e/wide),heap=.50+.10*wave(x/210,y/210,key+6),rise=e<0?heap*std::max(0.,1+e/(heap*(lift+14)/.68)):heap+(1-heap)*top;
 double c=std::cos(turn),s=std::sin(turn),X=t.x*size,Y=t.y*size;
 // Rubble between the blocks: lumps of every size, lower than the plates.
 double lumps=0,a=1;for(double l=620;l>std::max(5*step,24.);l*=.55,a*=.60)lumps+=a*(.75-1.6*std::abs(wave(x/l+3.1,y/l,key+uint32_t(l))));
 double matrix=22*lumps-14*ease(60,0,-e);
 // Brash: lesser pieces, tipped and half drowned in the rubble.
 for(double l:{210.,74.,27.}){if(rise>.95||step>l/12)break;
   Tile q=tiles((x+.12*l*wave(x/l*2.3,y/l*2.3,key+41))/l,(y+.12*l*wave(x/l*2.3+7,y/l*2.3,key+42))/l,key+uint32_t(l),.95);Dice p{q.id};
   if(p()>.40)continue;double tall=l*p(.05,.17),a=p()*TAU,tip=p(.05,.30)*l*(q.x*std::cos(a)+q.y*std::sin(a)),rim=(q.edge-p(.10,.24))*l;
   double up=tall+tip;if(up>0)matrix+=ease(.95,.75,rise)*up*ease(-.02*l,std::max(.09*l,3.5*step),rim+.05*l*wave(x/l*6,y/l*6,key+43));}
 b.z=where*lerp(matrix,lift+tx*X+ty*Y,rise);b.old=lerp(1,ease(.03,.25,top),where);b.plain=lerp(1,std::max(top,.8*ease(0,.4,rise)),where);
 if(top>.02){b.x=x+(X*c-Y*s-X+sx*size)*where;b.y=y+(X*s+Y*c-Y+sy*size)*where;}
 return b;
}
// Lava in sheets a few centimeters thick, cracked into plates, with their broken edges in steps and
// dark soil in the low places. Seen by Venera 9, 10, 13 and 14. Returns the height, and 1 where bare rock shows.
struct Sheet{double z=0,rock=0,crack=0;uint32_t id=0;};
inline Sheet slabs(double x,double y,double share,uint32_t key,double step){
 Sheet out;
 // Two sizes: thin sheets a stride across, and thicker flows a few meters across.
 struct Size{double wide,thick,sway;};const Size sizes[3]={{4.6,.11,.22},{1.15,.030,.075},{.42,.011,.030}};
 double smooth=.30*waves(x/19,y/19,2,key+1,.5);out.z=smooth;double fall=0;
 for(int k=0;k<3;k++){const Size &s=sizes[k];double clear=ease(s.thick*.75,s.thick*.28,step);
   double f=s.sway*waves(x/(s.wide*2.1),y/(s.wide*2.1),2,key+7*k+3,.5);
   if(clear<=0){out.z+=f;continue;}
   double jag=.030*wave(x/(s.wide*.23),y/(s.wide*.23),key+7*k+4)+.026*wave(x/(s.wide*.07),y/(s.wide*.07),key+7*k+5)+.012*wave(x/(s.wide*.025),y/(s.wide*.025),key+7*k+15)*ease(.03,.012,step);
   Tile t=tiles(x/s.wide+jag,y/s.wide+.030*wave(x/(s.wide*.23)+5,y/(s.wide*.23),key+7*k+6)+.026*wave(x/(s.wide*.07)+5,y/(s.wide*.07),key+7*k+16),key+7*k+2,.9);
   Dice d{t.id};double tilt=s.thick*(.5*(d()-.5)*t.x+.5*(d()-.5)*t.y)*2;
   // Each plate broke down to one of the sheets below it. Edges also run where the sway of the bed crosses a sheet.
   double shut=ease(-.25,.40,wave(x/(s.wide*.9),y/(s.wide*.9),key+7*k+19))*(k==2?.45:1); // Many joints are closed or full of dust.
   double q=f/s.thick+1.5*(d()-.5)+1.3*jag+.35*wave(x/(s.wide*.35),y/(s.wide*.35),key+7*k+8),whole=std::floor(q),up=q-whole;
   double edge=.012/s.wide*std::max(1.,step/.008);
   double level=whole+ease(.0,std::min(.6,.05+step*1.2/s.thick*.25),up)*1.0;
   double crack=shut*ease(edge*1.7,edge*.35,t.edge*(1+.6*wave(x/.31,y/.31,key+7*k+9)));
   double z=s.thick*(level-.5)+tilt-crack*std::min(s.thick*.75,.03);
   out.z+=lerp(f,z,clear);out.crack=std::max(out.crack,crack*clear);out.id^=stir(t.id+uint32_t(int64_t(whole)));
   fall+=clear;
 }
 // Soil fills what lies low, with a soft shore.
 double fill=smooth+.30*(.62-1.15*share)+.17*waves(x/7,y/7,3,key+31,.55)+.018*wave(x/.5,y/.5,key+33);
 double over=out.z-fill;out.rock=ease(-.002,.004+.4*step,over);
 if(over<0)out.z=fill;else if(over<.02)out.z=fill+over*ease(-.01,.02,over);
 return out;
}
// Long dunes that run with the wind, in units of their height. Flat corridors lie between them.
inline double dunes(double x,double y,double size,double wx,double wy,uint32_t key){
 double bend=.16*wave(x/(size*5),y/(size*5),key+1),ax=-wy-bend*wx,ay=wx-bend*wy,k=1/std::hypot(ax,ay);
 double u=(x*ax+y*ay)*k/size,v=(x*wx+y*wy)/size;
 u=(x*-wy+y*wx)/size+.55*wave(x/(size*3.6),y/(size*3.6),key+2)+.10*wave(x/(size*.8),y/(size*.8),key+3);
 double f=u-std::floor(u);uint32_t h=cell(int64_t(std::floor(u)),0,key+4);double tall=.65+.5*part(h)+.25*wave(v/2.3,part(h)*40,key+5);
 double e=std::abs(f-.5)/.31; // A little less than two thirds of the ground is dune.
 double z=e<1?std::pow(1-e,1.25)*(1.25-.25*(1-e)):0;
 return std::max(0.,tall)*z;
}
}
