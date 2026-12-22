#pragma once
// Stones as real shapes: a small set of broken, slabby, worn and bubbly blocks, each a fine mesh,
// placed many times with their own size, turn and rock type. Sizes follow counts from landing sites.
#include "basics.hpp"
namespace terra{
struct Box{P low{1e30f,1e30f,1e30f},high{-1e30f,-1e30f,-1e30f};int start=0,count=0,right=0;
 void grow(P p){low=terra::low(low,p);high=terra::high(high,p);}};
inline bool enters(const Box &b,P o,P inv,float far){
 float x0=(b.low.x-o.x)*inv.x,x1=(b.high.x-o.x)*inv.x,y0=(b.low.y-o.y)*inv.y,y1=(b.high.y-o.y)*inv.y,z0=(b.low.z-o.z)*inv.z,z1=(b.high.z-o.z)*inv.z;
 float in=std::max({0.f,std::min(x0,x1),std::min(y0,y1),std::min(z0,z1)}),out=std::min({far,std::max(x0,x1),std::max(y0,y1),std::max(z0,z1)});
 return in<=out*1.00001f;
}
inline P inverse(P d){auto f=[](float t){return std::abs(t)<1e-20f?1e20f:1/t;};return {f(d.x),f(d.y),f(d.z)};}
enum Kind{ANGULAR,SLAB,WORN,BUBBLY,PEBBLE,KINDS};
struct Shape{
 struct Tri{int a,b,c;};
 std::vector<P> at,normal;std::vector<Tri> tri;std::vector<Box> nodes;float foot=0; // foot: how far below the center it rests.
 int split(int a,int b){
   Box n;n.start=a;n.count=b-a;Box mid;
   for(int i=a;i<b;i++){for(int v:{tri[i].a,tri[i].b,tri[i].c})n.grow(at[v]);mid.grow(at[tri[i].a]+at[tri[i].b]+at[tri[i].c]);}
   int k=nodes.size();nodes.push_back(n);
   if(b-a>4){P s=mid.high-mid.low;int x=s.x>=s.y&&s.x>=s.z?0:s.y>=s.z?1:2,m=(a+b)/2;
     std::nth_element(tri.begin()+a,tri.begin()+m,tri.begin()+b,[&](const Tri &p,const Tri &q){return at[p.a][x]+at[p.b][x]+at[p.c][x]<at[q.a][x]+at[q.b][x]+at[q.c][x];});
     split(a,m);int r=split(m,b);nodes[k].count=0;nodes[k].right=r;}
   return k;
 }
 // m: squares along the edge of a cube that is blown up to the stone.
 void make(Kind kind,uint32_t key,int m){
   Dice d{key};struct Cut{P n;float at;};std::vector<Cut> cuts;
   auto ball=[&]{double z=2*d()-1,a=TAU*d(),r=std::sqrt(1-z*z);return P{float(r*std::cos(a)),float(r*std::sin(a)),float(z)};};
   // Rock breaks along a few sets of planes, so faces come in nearly parallel pairs.
   int sets=kind==WORN?5:4;P bed=(P{0,0,1}+ball()*(kind==SLAB?.10f:.35f)).unit();
   for(int i=0;i<sets;i++){P n=i?(ball()-bed*float(.75*d())).unit():bed;float w=i?float(d(.62,.98)):kind==SLAB?float(d(.20,.34)):float(d(.46,.74));
     cuts.push_back({n,w});cuts.push_back({((n*-1.f)+ball()*.16f).unit(),w*float(d(.8,1.2))});}
   for(int i=0,c=kind==WORN?3:7;i<c;i++){P n=ball();cuts.push_back({n,float(d(.70,.97))*(kind==SLAB?std::max(.32f,1-.72f*std::abs(n.z)):1.f)});} // Corners knocked off.
   if(kind==PEBBLE){ // A river rolled it until only an uneven egg was left.
     cuts.clear();P b=ball(),c=b.cross(ball()).unit();const P axes[3]={bed,(b-bed*b.dot(bed)).unit(),bed.cross((b-bed*b.dot(bed)).unit())};const float half[3]={float(d(.42,.72)),float(d(.70,.98)),1.f};
     for(int i=0;i<3;i++){cuts.push_back({axes[i],half[i]*float(d(.92,1.08))});cuts.push_back({axes[i]*-1.f,half[i]*float(d(.92,1.08))});}
     if(d()<.6)cuts.push_back({c,float(d(.70,.9))});}
   float hard=kind==PEBBLE?float(d(2.3,3.4)):kind==ANGULAR?26:kind==SLAB?30:kind==BUBBLY?13:7,size=1.02f;P shift=ball()*37.f;
   auto radius=[&](P u){
     float s=std::pow(size,-hard);for(auto &c:cuts){float q=u.dot(c.n);if(q>.02f)s+=std::pow(q/c.at,hard);}
     float r=std::pow(s,-1/hard);P p=u*r;
     float broad=waves(p*1.7f+shift,2,key),fine=waves(p*5.3f+shift,4,key+9,.55f),level=p.dot(bed);
     // Broken faces step along the bedding. Worn ones are only wavy.
     float step=0;if(kind!=WORN&&kind!=PEBBLE){float a=level*(kind==SLAB?17:8)+1.1f*wave(p*2.1f+shift,key+5),f=a-std::floor(a);step=float(ease(.0,.28,f))-f*.9f;}
     float rough=kind==PEBBLE?.007f:kind==WORN?.022f:kind==SLAB?.020f:.036f;
     r*=1+(kind==WORN?.085f:kind==PEBBLE?.05f:.045f)*broad+rough*fine+.026f*step*float(ease(-.2,.5,broad));
     // A few hollows where splinters came off.
     float chip=wave(p*3.1f+shift+P{7,3,1},key+21);if(kind!=WORN&&kind!=PEBBLE)r*=1-.085f*float(ease(.28,.50,chip));
     if(kind==BUBBLY){float pit=wave(p*9.f+shift,key+31),pit2=wave(p*19.f+shift,key+32);r*=1-.050f*float(ease(.25,.55,pit))-.026f*float(ease(.25,.55,pit2));}
     return r;};
   P side[6][3]={{{1,0,0},{0,1,0},{0,0,1}},{{-1,0,0},{0,0,1},{0,1,0}},{{0,1,0},{0,0,1},{1,0,0}},{{0,-1,0},{1,0,0},{0,0,1}},{{0,0,1},{1,0,0},{0,1,0}},{{0,0,-1},{0,1,0},{1,0,0}}};
   for(auto &s:side){int base=at.size();
     for(int j=0;j<=m;j++)for(int i=0;i<=m;i++){float a=std::tan((2.f*i/m-1)*.785398f),b=std::tan((2.f*j/m-1)*.785398f);P u=(s[0]+s[1]*a+s[2]*b).unit();
       at.push_back(u*radius(u));
       // Normals straight from the shape, so that no seam or facet shows.
       P e=(std::abs(u.z)<.8f?P{0,0,1}:P{1,0,0}).cross(u).unit(),f=u.cross(e);float h=.9f/m;P p=(u+e*h).unit(),q=(u-e*h).unit(),v=(u+f*h).unit(),w=(u-f*h).unit();
       P n=(p*radius(p)-q*radius(q)).cross(v*radius(v)-w*radius(w)).unit();normal.push_back(n.dot(u)<0?n*-1.f:n);}
     for(int j=0;j<m;j++)for(int i=0;i<m;i++){int a=base+j*(m+1)+i,b=a+1,c=a+m+1,e=c+1;tri.push_back({a,b,e});tri.push_back({a,e,c});}
   }
   Box all;for(P p:at)all.grow(p);P mid=(all.low+all.high)*.5f;float k=2/std::max({all.high.x-all.low.x,all.high.y-all.low.y,1e-6f});
   for(P &p:at)p=(p-mid)*k;
   foot=(all.high.z-all.low.z)*.5f*k;nodes.clear();split(0,tri.size());
 }
 bool trace(P o,P d,float &far,int &face,float &u,float &v,bool any)const{
   P inv=inverse(d);int stack[64],top=0;stack[top++]=0;bool hit=false;
   while(top){const Box &b=nodes[stack[--top]];if(!enters(b,o,inv,far))continue;
     if(!b.count){int l=int(&b-&nodes[0])+1;bool swap=(nodes[l].low+nodes[l].high-nodes[b.right].low-nodes[b.right].high).dot(d)>0;stack[top++]=swap?l:b.right;stack[top++]=swap?b.right:l;continue;}
     for(int i=b.start;i<b.start+b.count;i++){const Tri &t=tri[i];P a=at[t.a],e=at[t.b]-a,f=at[t.c]-a,h=d.cross(f);float det=e.dot(h);if(std::abs(det)<1e-20f)continue;
       float q=1/det;P s=o-a;float x=s.dot(h)*q;if(x<-1e-5f||x>1.00001f)continue;P c=s.cross(e);float y=d.dot(c)*q;if(y<-1e-5f||x+y>1.00001f)continue;
       float w=f.dot(c)*q;if(w>0&&w<far){far=w;face=i;u=x;v=y;hit=true;if(any)return true;}}
   }
   return hit;
 }
};
struct Stone{double x,y,z;P ax,ay,az;float size;int shape;uint32_t key;}; // Center, inverse axes over size, half of the diameter.
struct Seen{double t;int stone=-1;P normal,local;};
struct Field{
 std::vector<Shape> shapes;std::vector<Stone> stones;std::vector<Box> nodes;double range=0;
 int fine=0; // Shapes come in two copies: detailed ones first, then as many coarse ones for small stones.
 // Shares of the four kinds.
 void carve(const double *share,uint32_t key,int detail=44){
   std::vector<Kind> kinds;const int total=16;double run=0,sum=0;for(int k=0;k<KINDS;k++)sum+=share[k];
   for(int k=0;k<KINDS;k++){run+=share[k]/sum;while(int(kinds.size())<int(run*total+.5))kinds.push_back(Kind(k));}
   fine=kinds.size();shapes.resize(2*fine);
   #pragma omp parallel for schedule(dynamic,1)
   for(int i=0;i<2*fine;i++)shapes[i].make(kinds[i%fine],stir(key,i%fine),i<fine?detail:9);
 }
 // Stand a stone on ground of a given height and normal. sink: buried share of its height.
 void set(double x,double y,double ground,P up,double diameter,double sink,Dice &d,bool small){
   Stone s;s.size=diameter*.5;s.key=d.s;int i=std::min(fine-1,int(d()*fine));s.shape=i+(small?fine:0);const Shape &q=shapes[s.shape];
   double a=TAU*d(),lean=d()<.14?1.2:.22;P n=(up*.8f+P{0,0,.2f}+P{float(lean*(d()-.5)),float(lean*(d()-.5)),0}).unit();
   P e=(P{float(std::cos(a)),float(std::sin(a)),0}-n*float(n.x*std::cos(a)+n.y*std::sin(a))).unit(),f=n.cross(e);
   float wx=s.size*float(d(.88,1.12)),wy=s.size*float(d(.62,1.02)),wz=s.size*float(d(.72,1.08));if(d()<.5)e=e*-1.f; // Mirrored now and then.
   s.ax=e*(1/wx);s.ay=f*(1/wy);s.az=n*(1/wz);
   double tall=q.foot*wz;s.x=x;s.y=y;s.z=ground+tall*(1-2*sink);stones.push_back(s);
 }
 Box bounds(const Stone &s)const{float r=s.size*1.75f;P c{float(s.x),float(s.y),float(s.z)};Box b;b.grow(c-P{r,r,r});b.grow(c+P{r,r,r});return b;}
 int split(int a,int b){
   Box n;n.start=a;n.count=b-a;for(int i=a;i<b;i++){Box q=bounds(stones[i]);n.grow(q.low);n.grow(q.high);}
   int k=nodes.size();nodes.push_back(n);
   if(b-a>2){P s=n.high-n.low;bool x=s.x>=s.y;int m=(a+b)/2;std::nth_element(stones.begin()+a,stones.begin()+m,stones.begin()+b,[&](const Stone &p,const Stone &q){return x?p.x<q.x:p.y<q.y;});
     split(a,m);int r=split(m,b);nodes[k].count=0;nodes[k].right=r;}
   return k;
 }
 void index(){nodes.clear();if(!stones.empty())split(0,stones.size());range=0;for(auto &s:stones)range=std::max(range,std::hypot(s.x,s.y)+s.size);}
 Seen trace(double ox,double oy,double oz,P d,double far,bool any=false)const{
   Seen out{far};if(nodes.empty())return out;P o{float(ox),float(oy),float(oz)},inv=inverse(d);int stack[64],top=0;stack[top++]=0;int face=0;float u=0,v=0;
   while(top){int k=stack[--top];const Box &b=nodes[k];if(!enters(b,o,inv,float(out.t)))continue;
     if(!b.count){int l=k+1;bool swap=(nodes[l].low+nodes[l].high-nodes[b.right].low-nodes[b.right].high).dot(d)>0;stack[top++]=swap?l:b.right;stack[top++]=swap?b.right:l;continue;}
     for(int i=b.start;i<b.start+b.count;i++){const Stone &s=stones[i];P q{float(ox-s.x),float(oy-s.y),float(oz-s.z)};
       float c=-q.dot(d),r=s.size*1.75f;P miss=q+d*c;if(miss.dot(miss)>r*r)continue;
       P lo{q.dot(s.ax),q.dot(s.ay),q.dot(s.az)},ld{d.dot(s.ax),d.dot(s.ay),d.dot(s.az)};float t=float(out.t);
       if(shapes[s.shape].trace(lo,ld,t,face,u,v,any)){out.t=t;out.stone=i;if(any)return out;
         const Shape &m=shapes[s.shape];const auto &f=m.tri[face];P n=m.normal[f.a]*(1-u-v)+m.normal[f.b]*u+m.normal[f.c]*v;out.local=lo+ld*t;
         out.normal=(s.ax*n.x+s.ay*n.y+s.az*n.z).unit();}
     }
   }
   if(out.stone>=0&&out.normal.dot(d)>0)out.normal=(out.normal-d*(1.02f*out.normal.dot(d))).unit();
   return out;
 }
};
// Number of stones per square meter with diameters from a to b. share is the part of the ground they cover.
// Mars follows Golombek et al. 2021 (authors.library.caltech.edu/records/d1t32-akr32): F(D) = k exp(-q D), q = 1.79 + 0.152 / k.
// Without air, impacts keep breaking rock, and counts fall as a power law instead.
inline double census(double a,double b,double share,bool air){
 double mid=std::sqrt(a*b),area=.7*mid*mid;
 if(share<=0)return 0;
 if(air){double q=1.79+.152/share;return share*(std::exp(-q*a)-std::exp(-q*b))/area;}
 return share*.80*(std::pow(a/.01,-.55)-std::pow(b/.01,-.55))/area*ease(9,3,mid);
}
}
