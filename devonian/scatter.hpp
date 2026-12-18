#include "life.hpp"
namespace land {
void floodplain(){
 // The channel is open. Reeds and woody forms are absent from its core.
 for(int i=0;i<160;i++){
   double y=u(89,169),x=y*u(.053,.302);
   if(bed(x,y)<.08||abs(x/y-.163)<.023||fb(x*.45,y*.3)<-.06)continue;
   crown(x,y,u(2.5,5.23));
 }
 for(int i=0;i<1480;i++){
   double y=u(32,171),x=y*u(.03,.38);
   if(bed(x,y)<.07||fb(x*.23,y*.26)<.12)continue;
   V o{x,y,bed(x,y)-.12},c=herb()*.67;
   for(int j=0;j<7;j++){
    V p=o+(dir()*.43+Z)*u(.41,1.08);
    twig(o,p,.018,.006,c,STEM);
    for(int k=0;k<6;k++)twig(mix(o,p,u(.4,1)),p+dir()*u(.03,.31)+Z*sg()*.35,.011,.003,c);
   }
 }
 // Low irregular mat cushions and sorted granules.
 for(int i=0;i<112000;i++){
   double y=u(4.01,10.31),x=sg()*y*.541,z=bed(x,y);
   if(z<-.003)continue;
   double patch=fb(x*3.1,y*2.7)+.55*fb(x*14,y*9)+.49*fb(x*28,y*26);
   if(patch<-.09)continue;
   if(z>.11&&fb(x*.92,y*.81)+.57*vol(V{x,y,z}*3,5)>.27&&patch>.17){
    double r=u(.006,.036);
    V c=mix(V{.029,.054,.009},V{.117,.149,.032},U());
    for(int k=0;k<6;k++){
     V p=V{x,y,z}+dir()*(r*U());
     twig(p-Z*.004,p+Z*(u(.23,.71)*r)+dir()*(r*.23),r*.094,r*.018,c);
    }
   }else{
    double b=u(.002,.006)+.012*pow(U(),5);
    pebble({x,y,z+.0015},dir(),b,b*u(.42,1.),b*u(.32,.68),stoneColor()*.79,6);
   }
 }
}
// Locate small arthropods directly on the existing mesh.
double surfaceAt(V p){
 Hit h{};h.ray=ray(p+Z*.13,Z*(-1),.3);h.geom=~0u;
 rtcIntersect1(sc,&h,nullptr);return p.z+.13-h.ray.far;
}
void chilopod(V p,double l,double a){
 V f=xy(a),s=cross(Z,f);double b=l/16;
 auto path=[=](double t){
  V q=p+f*(l*t)+s*(sin(4.5*t)*.083*l);
  q.z=surfaceAt(q);return q;
 };
 V ochre{.242,.077,.022};
 for(int i=0;i<16;i++){
   double t=i/16.-.5;V q=path(t),n=path(t+.06);
   V d=(n-q).unit(),e=cross(Z,d);
   V body=q+Z*(.79*b);
   pebble(body,f,b*.72,b*(i?.86:1.04),b*.57,i?V{.066,.022,.009}:V{.116,.028,.008},10,BUG);
   for(double j:{-1.,1.}){
    V joint=body+e*(j*b*1.52)-f*(b*.27)+Z*(.22*b);
    V tip=joint+e*(j*b*1.13)+f*b;
    if(!i){joint=body+(e*j-f)*b*1.4;tip=joint-f*(b*4.)+e*(b*j);}
    tip.z=surfaceAt(tip)+b*.04;
    tube(body,joint,b*.14,b*.1,ochre,BUG);tube(joint,tip,b*.1,b*.012,ochre,BUG);
   }
 }
}
void animals(){
 // Read-only intersection pass before adding the next geometry buffer.
 vector<V> spots;
 for(int j=0;j<2;j++){
  bool found=false;
  for(int k=0;k<1400;k++){
    double y=u(4.9,6.27),x=y*(j?u(-.35,-.06):u(.049,.353));
    V p{x,y,2};Hit h{};h.ray=ray(p,Z*(-1));h.geom=~0u;rtcIntersect1(sc,&h,nullptr);
    if(h.geom==~0u||vv[tt[h.prim].a].kind!=STONE)continue;
    p.z-=h.ray.far;
    if(p.z<.12||p.z<1.78-y*.35)continue;
    if(blocked(p+Z*.003,(V{0,0,bed(0,0)+1.6}-p).unit(),y))continue;
    bool ok=true;
    for(int i=0;i<18;i++)if(abs(surfaceAt(p+xy(i*2.4)*.03)-p.z)>.012)ok=false;
    if(!ok)continue;
    fprintf(stderr,"chilopod %g %g %g\n",x,y,p.z);spots.push_back(p);found=true;break;
  }
  if(!found)fprintf(stderr,"no suitable location\n");
 }
 for(unsigned i=0;i<spots.size();i++)chilopod(spots[i],i?.039:.053,i?-.6:.34);
}
}
