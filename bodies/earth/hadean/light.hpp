struct Pair{V thin,deep;};
thread_local unsigned rng;
double draw(){rng=rng*747796405u+2891336453u;return hash32(rng)/4294967296.;}
V pass(V t,double s){return {exp(-t.x*s),exp(-t.y*s),exp(-t.z*s)};}
V tau,thick,planck[1001];
double radMoon,appH[600],trueH[600],mass[600];
V dusk(V d){
 double h=asin(d.z),x=atan2(d.x,d.y),w=max(.008,h+.04);
 V low={46,59,91},blue={8,20,47};
 V sky=mix(low,blue,range(.012,.19,h))+V{59,17,6}*bell((h-.078)/.051);
 // High, stretched condensate. Leave it translucent against the Moon.
 double m=fb(x*3,h*13,6),n=fb(x*7+1.3*m,h*54+2*m,7);
 double sheet=fb(14*x+n,h*82+m,7)+.63*n+1.1*m;
 return mix(sky,V{128,73,55},range(.18,.95,sheet)*.49*range(.03,.095,h));
}
V denseSky(V d){
 double a=fb(d.x*3,d.z*7,6);
 return V{41,37,32}*(1+.24*a+.14*fb(8*d.x+a,25*d.z,6)+1.55*d.z);
}
V moonlight(V d){
 double h=asin(d.z)/rad;
 if(h<.05||h>15.99)return {};
 double u=(h-.05)*(599/15.95);
 int i=int(u);
 double t=mix(trueH[i],trueH[i+1],u-i)*rad;
 V g=direction(atan2(d.x,d.y)/rad,t/rad);
 double dot=lunar.dot(g);
 if(dot<cos(radMoon))return {};
 double z=sqrt(max(0.,dot*dot-sq(cos(radMoon))));
 V n=(g*(dot-z)-lunar)*(1/sin(radMoon));
 double mu=sat(-n.dot(g)),l=sat(n.dot(light));
 // Irregular flotation crust, no modern mare pattern.
 double a=vol(n*3.1,5),b=vol(n*13+X*a,5),c=vol(n*62+Y*b,3);
 double albedo=clamp(.138+.080*a+.070*b+.043*c,.060,.24);
 double refl=.68*l+.32*2*l/(l+mu+.001);
 return pass(tau,mix(mass[i],mass[i+1],u-i))*(albedo*refl*27400.);
}
double fracture(double x,double y){
 int i=floor(x),j=floor(y);
 double a=100,b=100;
 for(int u=i-1;u<=i+1;u++)for(int v=j-1;v<=j+1;v++){
  double m=sq(x-u-.5-.46*lattice(u,v))+sq(y-v-.5-.46*lattice(v+212,u));
  if(m<a)b=a,a=m;else b=min(m,b);
 }
 return sqrt(b)-sqrt(a);
}
V glow(double temp){return planck[clamp(int(temp)-600,0,1000)];}
V melt(V p){
 double x=p.x,y=p.y;
 double m=fb(1.38*x,1.15*y,5),v=fb(6*x,4*y,5);
 double twist=.4*m+.076*v+.015*fb(40*x,31*y,4);
 double a=x*1.04+.26*y+twist,b=.57*y+twist*.42;
 double crack=fracture(a,b);
 double fine=fracture(a*3+v*.33,b*3+.4*m);
 double shear=fb(a*3.2+v*.47,b*1.06,5);
 double open=range(.057+.067*shear,.002,crack);
 double wake=range(.168,.76,shear+.4*m+.25*v);
 double s=max({open,.64*range(.052,.0,fine),wake,range(81,84,y)});
 return glow(mix(880+270*m+147*v,1400+65*v,s));
}
V bumped(V n,V p,double t,int type){
 double f=type==STONE?1.32:1;
 double scale=clamp(1.35/(px*t),3.,860.);
 V q=p*scale;
 double rough=(type==LAVA?.074:.37*f);
 V micro{vol(q,3),vol(q+X*56,3),vol(q+Y*43,3)};
 return (n+micro*rough).unit();
}
V bounce(V p,V n,V d,double dist){
 // Sample glowing surface patches. Visibility through the real intervening clinker.
 double w=clamp(p.y*.058,1.,4.);
 double y=clamp(p.y+draw()*w*3-w*1.5,14.,84.);
 double x=-.235*y+1.9*sin(.21*y-.1)+2.4*sin(.106*y-1.6)+10*bell((y-14)/6.)-4.1*range(50,82,y);
 if(p.y<19){x=clamp(p.x+draw()*4-2,-5.,6.);y=14+.75*sin(x*.72);}
 V lightPos={x,y,liquid(x,y)+.36};
 V vec=lightPos-p;
 double len=vec.len();
 V l=vec.unit();
 double nl=sat(n.dot(l));
 if(nl<=0||len>16||blocked(p,l,len-.25,.003))return {};
 double spec=pow(sat(n.dot((l-d).unit())),20);
 return V{22,3.8,.52}*((nl+1.56*spec)*w/(1.7+len*len));
}
Pair surface(V d,Hit& hit){
 double t=hit.ray.far;
 V p=eyePt+d*t;
 auto tri=tt[hit.prim];
 auto blend=[&](F Vertex::*key){
  auto& v=vv[tri.a];
  return V(v.*key)*(1.-hit.u-hit.v)+V(vv[tri.b].*key)*hit.u+V(vv[tri.c].*key)*hit.v;
 };
 int kind=vv[tri.a].kind;
 V n=blend(&Vertex::n).unit();
 if(n.dot(d)>0)n=n*(-1);
 V col=blend(&Vertex::c);
 if(kind==HILL){
  double m=fb(.007*p.x,.009*p.y,6);
  double occ=sat(.34+.37*n.z-.46*n.y+.26*n.x+.26*m);
  if(t<4000)return {V{5,7,12}*(.52+.78*occ+.28*m),mix(V{4,5,7},denseSky(d),.72)};

  V base=V{6,8,14}*occ;
  return {mix(base,V{35,46,74},1-exp(-t/51000)),denseSky(d)};
 }
 V geom=V{hit.nx,hit.ny,hit.nz}.unit();
 if(geom.dot(d)>0)geom=geom*(-1);
 V o=p+geom*.00045;
 n=bumped(n,p,t,kind);
 V emit{};
 if(kind==LAVA)emit=melt(p);
 if(kind==BOMB)emit=glow(col.x+135*vol(p*48,3)+51*vol(p*121,3)-39*n.z);
 double detail=vol(p*3,5)+.64*vol(p*22,4)+.48*vol(p*106,4);
 double dark=vol(p*.89,4);
 // Vesicular clasts and flecks of glass at millimetre scales.
 double pits=0,flakes=0;
 if(t<26&&(kind==STONE||kind==BED)){
   double micro=vol(p*395.,3);
   double voids=vol(p*111.+Z*micro*.3,3)+.36*micro;
   pits=range(.28,.61,voids)*range(-.34,.14,dark)*range(26,12,t);
   flakes=range(.29,.57,micro)*range(26,9,t);
   detail+=.44*micro+.24*vol(p*540,2);
 }
 V alb=kind==STONE?col:mix(V{.041,.041,.045},V{.116,.104,.094},range(-.48,.61,dark));
 alb=alb*clamp(.89+.68*detail,.29,1.69);
 // Hemispherical visibility and broad, rough dielectric highlights.
 double ao=0;
 V tangent=side(n),bin=cross(n,tangent);
 int count=spp>3?3:7;
 for(int k=0;k<count;k++){
  double a=2*PI*draw(),r=(k+draw())/count;
  V b=n*sqrt(1-r)+(tangent*cos(a)+bin*sin(a))*sqrt(r);
  if(!blocked(o,b,.14+draw()*1.95))ao++;
 }
 ao/=count;
 double shade=(.092+.908*ao)*(.38+.62*sat(n.z));
 V reflected=d-n*(2*n.dot(d));
 double gloss=(.028+.23*pow(1-sat(-n.dot(d)),4))*range(-.12,.34,reflected.z)*(.81+.47*detail);
 if(kind==LAVA)gloss*=1.34;
 V sky=(alb*shade+white*(ao*gloss*(1+.94*flakes)))*(1-.66*pits);
 V local=emit;
 if(kind!=LAVA&&kind!=BOMB){
   for(int k=0;k<4;k++)local=local+bounce(o,n,d,t)*.25;
  }
 V cool=sky*V{31,39,59}+local;
 V hot=sky*V{41,37,35}+local;
 V tr=pass(tau,t/5412.)*exp(-t*.00027);
 V deepTr=pass(thick,t/8552.);
 return {cool*tr+V{39,47,63}*(white-tr),hot*deepTr+denseSky(d)*(white-deepTr)};
}
#include "deck.hpp"
Pair trace(V d){
 Hit h{};h.geom=~0u;h.ray=ray(eyePt,d,160000);
 rtcIntersect1(sc,&h,nullptr);
 Pair c=h.geom==~0u?Pair{dusk(d)+moonlight(d),denseSky(d)}:surface(d,h);
 c.thin=deck(d,h.ray.far,c.thin);
 // Turbulent gas and condensate near vent, evaluated in perspective.
 if(d.x<.12&&h.ray.far>61){
  V f=d*(82/d.y)+eyePt;
  double z=f.z,x=f.x+22-.8*z;
  double a=fb(x*.28,z*.31,6),b=fb(.8*x+a,.61*z,6);
  double width=2.18+.63*max(0.,z);
  double plume=range(.12,-.10,d.x)*bell((x+2.6*a+1.35*b)/width)*range(-.15,.84,a+.56*b+.39+.24*fb(2*x,2.6*z,6))
          *range(-1,4,z)*range(18,3,z);
  V tint=V{361,61,6}*exp(-max(0.,z)*.34);
  c.thin=mix(c.thin,V{49,48,61}+tint,plume*.72);
  c.deep=mix(c.deep,V{42,39,35}+tint,plume*.6);
 }
 return c;
}
