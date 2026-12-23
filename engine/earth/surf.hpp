// Waves that reach a shore: they slow down, steepen, break and run up the beach. Foam, wet sand and the thin sheet of water at the edge.
// The shore line is measured. The sea floor is a smooth profile (Dean 1977, depth = A s^2/3), and every wave is invented.
#pragma once
#include "../weather/core.hpp"
#include <functional>
namespace surf{
struct Grid{int n=0;float step=1;vector<float> s;}; // Distance to the shore in m, positive at sea.
struct Water{
 float s=1e9f;      // distance to the shore, positive at sea
 float up=0;        // height of the surface above still water
 float foam=0;      // 0 to 1 how much foam lies here, before it is torn into laces
 float roll=0;      // tumbling water at the front of a breaker
 float depth=99,wet=0,sand=0;bool sea=false;float crest=0,behind=0;V in{}; // in: unit vector toward land
};
struct Shore{
 vector<Grid> grids;const Noise *noise=nullptr;float height=0,period=9,time=0;V beach{.26f,.215f,.17f};uint32_t seed=1;
 static constexpr float A=.12f,WIDE=36; // Dean's number for medium sand, and the widest beach.
 std::function<float(float,float)> land; // Measured height.
 bool on()const{return height>0&&!grids.empty();}
 // Exact distances on a grid, one direction after the other (Felzenszwalb and Huttenlocher 2012).
 static void spread(vector<float> &f,int n){
   auto line=[n](float *a,int gap){
     vector<float> g(n),z(n+1);vector<int> v(n);for(int i=0;i<n;i++)g[i]=a[size_t(i)*gap];int k=0;v[0]=0;z[0]=-1e20f;z[1]=1e20f;
     for(int q=1;q<n;q++){float s;for(;;){int p=v[k];s=((g[q]+float(q)*q)-(g[p]+float(p)*p))/(2.f*(q-p));if(s>z[k]||k==0)break;k--;}
       if(s<=z[k]){v[k]=q;}else{k++;v[k]=q;z[k]=s;}z[k+1]=1e20f;}
     k=0;for(int q=0;q<n;q++){while(z[k+1]<q)k++;a[size_t(q)*gap]=sq(float(q-v[k]))+g[v[k]];}};
   #pragma omp parallel for
   for(int j=0;j<n;j++)line(&f[size_t(j)*n],1);
   #pragma omp parallel for
   for(int i=0;i<n;i++)line(&f[i],n);
 }
 static void blur(vector<float> &a,int n,float wide){
   int r=std::max(1,int(wide+.5f));vector<float> b(a.size());
   for(int turn=0;turn<6;turn++){
     #pragma omp parallel for
     for(int j=0;j<n;j++){auto at=[&](int i)->float{i=std::clamp(i,0,n-1);return turn&1?a[size_t(i)*n+j]:a[size_t(j)*n+i];};
       double sum=0;for(int i=-r;i<=r;i++)sum+=at(i);
       for(int i=0;i<n;i++){(turn&1?b[size_t(i)*n+j]:b[size_t(j)*n+i])=sum/(2*r+1);sum+=at(i+r+1)-at(i-r);}}
     a.swap(b);}
 }
 void add(int n,float step,const vector<float> &z){
   // The sea is flat at zero in the data. Ponds behind the beach are none of our business.
   vector<uint8_t> sea(z.size());for(size_t i=0;i<z.size();i++)sea[i]=z[i]<.35f;
   vector<int> stack;vector<uint8_t> seen(z.size());
   for(size_t a=0;a<z.size();a++)if(sea[a]&&!seen[a]){
     vector<int> all;stack={int(a)};seen[a]=1;
     while(!stack.empty()){int p=stack.back();stack.pop_back();all.push_back(p);int i=p%n,j=p/n;
       for(int q:{i?p-1:-1,i<n-1?p+1:-1,j?p-n:-1,j<n-1?p+n:-1})if(q>=0&&sea[q]&&!seen[q]){seen[q]=1;stack.push_back(q);}}
     if(all.size()*double(step)*step<40000)for(int p:all)sea[p]=0;}
   vector<float> a(z.size()),b(z.size());bool any=false,dry=false;
   for(size_t i=0;i<z.size();i++){a[i]=sea[i]?1e12f:0;b[i]=sea[i]?0:1e12f;any|=sea[i];dry|=!sea[i];}
   if(!any||!dry)return;
   spread(a,n);spread(b,n);for(size_t i=0;i<a.size();i++)a[i]=(sqrt(a[i])-sqrt(b[i]))*step;
   vector<float> far=a;blur(a,n,5/step);blur(far,n,26/step); // Swell bends around small corners of the coast.
   for(size_t i=0;i<a.size();i++)a[i]=mix(a[i],far[i],smooth(sat((a[i]-30)/90)));
   grids.push_back({n,step,std::move(a)});
 }
 float away(float x,float y)const{
   float r=std::max<float>(std::abs(x),std::abs(y));
   for(size_t k=0;k<grids.size();k++){const Grid &g=grids[k];float h=g.step*(g.n/2-2);if(r>=h)continue;
     auto get=[](const Grid &g,float x,float y){float u=x/g.step+g.n/2,v=y/g.step+g.n/2;int i=u,j=v;float f=u-i,q=v-j;const float *p=&g.s[size_t(j)*g.n+i];return mix(mix(p[0],p[1],f),mix(p[g.n],p[g.n+1],f),q);};
     float s=get(g,x,y),t=(r/h-.85f)/.15f;if(t>0&&k+1<grids.size())s=mix(s,get(grids[k+1],x,y),smooth(t));
     // Cusps of the beach, a few steps to a few dozen steps long.
     if(std::abs(s)<90)s+=(2.6f*(*noise)(x*.031+3,y*.031)+1.1f*(*noise)(x*.093,y*.093+8))*(1-sat(std::abs(s)/90));
     return s;}
   return 1e9f;
 }
 float dune(float x,float y,float s)const{return s>=0?1:step(WIDE,WIDE*.45f,-s+9*(*noise)(x*.04,y*.04+5))*step(8,4.5f,land(x,y));} // 1 on sand, 0 on rock and soil.
 // How far the last wave ran up, and how far the largest did.
 float reach(float x,float y)const{return height*(2.2f+4.2f*(*noise)(x*.045+11,y*.045)+1.7f*(*noise)(x*.16,y*.16+4)+.5f*(*noise)(x*.6,y*.6)+.18f*(*noise)(x*2.1,y*2.1));}
 float tide(float x,float y)const{return height*(7.5f+2.2f*(*noise)(x*.05+40,y*.05)+.8f*(*noise)(x*.21,y*.21+14));}
 static float bed(float s){return A*pow(std::max<float>(0.f,s),.6667f);}
 float slope(float s)const{return s<0?-s*.075f+.0009f*s*s:0;}
 bool sea(float x,float y,float s)const{return s>-std::max<float>(.3f,reach(x,y))*(s<0?dune(x,y,s):1);}
 Water at(float x,float y,float cell)const{
   Water w;w.s=away(x,y);if(w.s>1200||w.s<-WIDE*1.5f)return w;
   float s=w.s,e=2;w.in=V{away(x-e,y)-away(x+e,y),away(x,y-e)-away(x,y+e),0};float g=hypot(w.in.x,w.in.y);if(g>1e-6f)w.in=w.in*(1/g);
   w.sand=dune(x,y,s);w.sea=sea(x,y,s);w.depth=bed(s);
   if(!w.sea){w.wet=w.sand*step(1.f,.0f,(-s-std::max<float>(.3f,reach(x,y)))/std::max<float>(1.f,tide(x,y)-reach(x,y)));return w;}
   const auto &N=*noise;
   float c0=sqrt(9.81f*A),travel=1.5f/c0*pow(std::max<float>(0.f,s),.6667f);
   // Crests are long but never quite parallel to the beach, and a set of waves is never even.
   float q=travel/period+time/period+.55f*N(x*.0045,y*.0045+2)+.17f*N(x*.017+5,y*.017)+.035f*N(x*.07,y*.07+5);
   int n=floor(q);float f=q-n,deep=std::max<float>(.12f,w.depth),speed=std::min<float>(sqrt(9.81f*(deep+.15f)),1.56f*period),L=speed*period;
   float mine=.45f+.85f*unit(scramble(uint32_t(n+4096),seed)),along=.78f+.75f*N(x*.013+17.3*n,y*.013+5.1*n)+.35f*N(x*.05+7.7*n,y*.05);
   float H=height*mine*std::clamp(along,.12f,1.5f)*(1-sat((s-250)/900)),grown=H*std::min<float>(1.7f,pow(3.2f/std::max<float>(.35f,deep),.25f));
   float broke=step(.80f,1.12f,grown/(.80f*deep)),tall=std::min<float>(grown,.80f*deep*mix(1.f,.8f,broke));
   // d: meters behind the crest. The front of a wave steepens as it slows down, and tumbling water has a ragged one.
   float d=(f-.42f)*L+broke*tall*(1.5f*N(x*.21,y*.21+6)+1.0f*N(x*.63+4,y*.63)+.55f*N(x*1.7,y*1.7+9)+.3f*N(x*4.3,y*4.3)),steep=step(.35f,.95f,grown/(.80f*deep)),front=mix(.20f*L,std::max<float>(.55f,.75f*tall),steep),back=mix(.20f*L,std::max<float>(2.f,5.5f*tall),steep);
   float p=d<0?exp(-sq(d/front)):1/(1+sq(d/back))*step(.58f*L,.30f*L,d);
   if(d<0)p*=step(-.42f*L,-.30f*L,d);
   w.crest=p*p*steep*sat(tall/std::max<float>(.2f,height));w.behind=d;
   w.roll=broke*(d<0?step(-1.9f*front,-.9f*front,d):step(1.1f*back,.15f*back,d));
   float left=d>0?exp(-d/(.42f*L)):exp(-(d+L)/(.42f*L))*.9f; // The wave ahead has left its foam behind.
   float zone=step(.62f,1.05f,height*.95f*pow(3.2f/deep,.25f)/(.80f*deep));
   w.foam=std::max<float>(w.roll,std::max<float>(broke*(d>0?1.f:0.f),zone*.8f)*left*(.72f+.6f*N(x*.11,y*.11+3)));
   w.up=tall*(p-.16f*step(-.42f*L,-.2f*L,d)*step(.58f*L,.3f*L,d));
   if(w.roll>0&&cell<1.2f)w.up+=w.roll*tall*(.30f*N.fractal(x*.9,y*.9,std::clamp(int(log2(1.2f/cell)),1,6),.62f));
   if(s<3.5f)w.up=mix(.03f,w.up,smooth(sat(s/3.5f)));
   if(s<0){ // The sheet that runs up the sand.
     float edge=std::max<float>(.3f,reach(x,y))+s;w.depth=.012f+.02f*sat(edge/2);w.up=slope(s)+w.depth*sat(edge/.25f);w.crest=0;w.roll=0;
     w.foam=std::max<float>(step(.55f,.02f,edge)*(.75f+.5f*N(x*.7,y*.7)),.46f*exp(-edge/2.6f)*(1+.9f*N(x*.35,y*.35+9)));}
   else if(s<6)w.foam=std::max<float>(w.foam,.40f*(1-s/6)*(1+.9f*N(x*.35,y*.35+9)));
   // Swell against rock bursts into foam.
   if(s<9){float k=land(x+w.in.x*(s+13),y+w.in.y*(s+13));w.foam=std::max<float>(w.foam,step(5,11,k)*step(9,1,s)*(.75f+.6f*N(x*.22,y*.22)));}
   w.foam=sat(w.foam);return w;
 }
 // Height of sand and water where they replace the measured ground.
 float level(float x,float y,float z,float cell)const{
   Water w=at(x,y,cell);if(w.s>1200)return z<.35f?0:z;if(w.s<-WIDE*1.5f)return z;
   if(w.s>=0)return w.up;
   float sand=slope(w.s)+(.05f*(*noise)(x*.35,y*.35)+(cell<.3f?.045f*noise->fractal(x*1.7,y*1.7,cell<.05f?5:3,.55f):0.f))*sat((-w.s-3)/9);
   if(cell<.3f)z+=.05f*w.sand*noise->fractal(x*1.7,y*1.7,cell<.05f?5:3,.55f)*step(WIDE*.4f,WIDE,-w.s); // Dimples of feet and wind.
   return mix(z,w.sea?w.up:sand,w.sand*step(WIDE,WIDE*.4f,-w.s));
 }
 // Laces: foam tears into threads around holes that grow as it ages. 1 is foam.
 float lace(float x,float y,float much,float foot)const{
   if(much<=.01f)return 0;
   const auto &N=*noise;{float u=x,v=y;x+=.9f*N(u*.5,v*.5)+.35f*N(u*1.7,v*1.7)+.12f*N(u*5.1,v*5.1)+.04f*N(u*15,v*15);y+=.9f*N(u*.5+9,v*.5)+.35f*N(u*1.7,v*1.7+5)+.12f*N(u*5.1,v*5.1+7)+.04f*N(u*15,v*15+3);}
   auto rim=[&](float u,float v,uint32_t k){int X=floor(u),Y=floor(v);float a=9,b=9;
     for(int j=-1;j<=1;j++)for(int i=-1;i<=1;i++){uint32_t h=scramble(uint32_t(X+i)*73856093u^uint32_t(Y+j)*19349663u,k);float d=hypot(X+i+unit(h)-u,Y+j+unit(scramble(h,3))-v);if(d<a){b=a;a=d;}else if(d<b)b=d;}return b-a;};
   float big=rim(x/1.15f,y/1.15f,seed+1),mid=rim(x/.42f,y/.42f,seed+2),fine=foot<.12f?rim(x/.13f,y/.13f,seed+3):.35f;
   float hole=.52f*std::min<float>(1.f,big*1.5f)+.30f*std::min<float>(1.f,mid*1.5f)+.18f*std::min<float>(1.f,fine*1.5f)+.34f*N.fractal(x*.33,y*.33,4,.6f);
   float cut=much*1.02f-.03f,torn=step(cut+.13f,cut-.07f,hole);
   return mix(torn,much*much*.8f+.2f*much,sat(foot/.9f-.15f));
 }
};
}
