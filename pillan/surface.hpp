#pragma once
// Late-eruption reconstruction. Coordinates are camera right, forward, up in metres.
namespace surface {
double drop=440.;
RGB palette[5];
V basalt,ash,dust,outcrop,reddish;
double broken(double x,double y){
 double f=0.,scale=.53;
 for(int k=0;k<5;k++){
    double u=abs(noise(x,y))-.35;
    f+=u*scale;double t=x;x=1.89*x-.87*y+14;y=.87*t+1.89*y-61;scale*=.52;
 }
 return f;
}
double edge(double x){
 return 2230-.48*x+155*fb(x/840.,.31,4)+57*fb(x/171.,15.,5)+17*fb(x/36.,19.,4);
}
double crest(double x){
 double h=87*fb(x/856.,1.4,5)+25*fb(x/142.,6.1,5)+5*fb(x/24.,8.3,4);
 return drop+(h+18)*(1-.67*exp(-sq((x-148)/240.)))+3.4*fb(x/34,3.,4);
}
// An upper break in slope above a stepped, partly buried scarp.
double face(double x,double z){
 double d=max(0.,crest(x)-z),u=x+.049*d;
 double warp=fb(x/183,z/214,4);
 double joints=broken((u+warp*51)/61.,z/119.+warp);
 double fault=atan(7*fb(x/228+.08*warp,z/329.,4));
 double bands=fb(x/154.,(z+4.8*fb(x/261.,z/300.,4)+.014*x)/10.,4);
 double slump=fb(x/344.,z/320.,5)+.37*fb((x+.2*z)/145.,z/98.,4);
 double rough=89*slump+39*joints+1.4*bands+22*fault+11*fb(x/21.,z/27.,5);
 if(closeup){
    double cut=smooth((x+420)/100)*smooth((485-x)/105);
    double eroded=rough*(1-.59*cut)+3*broken(x/6.,z/9.);
    double offset=(.17*d+9.*warp)*smooth(d/44.)*(1.-cut);
    return edge(x+offset)-d*(.18+.28*smooth(d/drop))+smooth(d/72)*eroded;
 }
 return edge(x)-d*(.21+.34*smooth(d/drop)) + smooth(d/68)*rough;
}
double bed(double x,double y){
 double range=hypot(x,y);
 double s=fb(x*.068,y*.095,4),m=fb(x*.49,y*.38,4);
 double ridge=abs(s+.22*m);
 double plates=broken(x*.86+.48*s,y*1.1+.53*m);
 double h=.31*s+.09*m+.10*ridge+.083*plates;
 h+=.017*atan(9.*fb(x*1.7,y*2.35,3))+.011*broken(x*12.,y*18.);
 h+=.032*fb(x*2.7,y*2.2,4)+.008*fb(x*11.,y*14.,3);
 h+=smooth((range-4)/21)*(.94*fb(x/27,y/37,4)+.56*ridge+.32*m+.23*plates);
 // Low, old flow margin. No requirement for a raised observation platform.
 return h+7.7*(1-smooth((y-.33*x+15*s-23)/97));
}
double apron(double x,double y){
 double dist=edge(x)-y;
 double a=fb(x/167.,y/145.,5),b=fb(x/42.,y/27.,4);
 double tongue=broken(x/171.,y/267.);
 double reach=1.02*drop+drop*(.26*a+.049*b+.14*tongue+.015*fb(x/11.,y/9.,4));
 double extent=max(0.,reach-dist);
 // End the talus inside the wall. Extending it behind the rim causes a false skyline.
 double mound=min(extent,max(0.,dist-.19*drop));
 mound*=1-.35*exp(-sq((x-153)/173.));
 return mound*(.43+.024*b)+smooth(mound/24.)*(4.*b+1.15*broken(x/6.,y/7.));
}
// Sparse angular slump blocks, partly buried in each debris fan.
double scree(double x,double y,double spacing){
 double a=x/spacing,b=y/spacing;
 int i=int(floor(a+.5)),j=int(floor(b+.5));
 uint32_t key=uint32_t(i)*37231u+uint32_t(j)*91471u;
 double u=a-i+.41*(rnd(key)-.5),v=b-j+.41*(rnd(key+1)-.5);
 double radius=.07+.209*sq(rnd(key+5));
 double d=max(abs(u),abs(v)*1.12);
 d=max(d,max(abs(.72*u+.71*v),abs(.77*v-.56*u)));
 double cap=radius*(.54+.65*rnd(key+2))+.28*u-.23*v;
 return spacing*max(0.,min(cap,(radius-d)*2.1));
}
double macroFloor(double x,double y){
 if(y<110)return bed(x,y);
 double w=fb(x/145.,y/106.,5),g=fb(x/43.,y/23.,5);
 double h=1.4+4.3*w+2.7*g+1.14*fb(x/9.,y/8.,4)+.36*fb(x/1.3,y/1.6,4);
 h+=4.5*smooth(.28+1.82*w+.64*g)*smooth((y-220)/135);
 if(y>700){
   if(closeup){
     // Low-angle debris fans grade out into the older, crusted floor.
     double dx=(2230-.48*x-y)/1.109;
     double fan=24*fb(x/240,y/195,4)+7*fb(x/39.,y/42.,4);
     double run=max(0.,355-dx+fan-50*exp(-sq((x-115.)/132.)));
     double talus=.51*min(run,max(0.,(dx-39.)*1.41));
     h+=smooth(run/15.)*(talus+2.4*broken(x/7,y/6)+.51*broken(x*1.22,y*1.33)
                +(.33+smooth(.31+1.5*g-w))*(scree(x,y,9.7)+scree(x,y,4.1)+scree(x,y,2.4)));
   }else h+=apron(x,y);
 }
 // Overlapping cooling fronts below the scarps.
 if(y>175&&y<1200){
    double front=fb(x/161.,y/211.,4)+.44*w+.23*g;
    h+=7.6*smooth((front-.18)*4.3)*smooth((y-175)/160)*smooth((1200-y)/240);
 }
 return (y<155?mix(bed(x,y),h,smooth((y-110)/45)):h)-sq(y)/3643200.;
}
#include "near.hpp"
double floorH(double x,double y){
 return closeup?landingPlain(x,y):macroFloor(x,y);
}
struct Run{double x,halfWidth,speed,thickness;};
// Irregular partitions of one main flow.
const Run feeds[]={{-216,8,4.2,.51},{17,14,5.6,.82},{143,62,6.17,1.3},{248,12,4.6,.67}};
#include "runnels.hpp"
V path(double x,double t,Run k){
 if(closeup){
   double age;
   return cascades[chute(k)].at(x,k).at(sat(t/flight(crest(x))),age);
 }
 double z=crest(x)-.5*grav*t*t,f=sat(1-z/drop),v=k.speed*(1+.18*fb(x/29.,5.,4));
 double u=x+f*(17*fb(x*.03,t*.04,4)+31*noise(x/123,4.4)+14*f+11*fb(x/13,t/3.,4));
 double y=edge(x)-v*t;
 // Once the trajectory meets the rock, follow its surface as a thin runnel.
 return {u,min(y,face(u,z)-1.4),z};
}
struct Emitter{ V p; double area; };
vector<Emitter> emitters;
void geometry(double q){
 emitters.clear();
 if(closeup)for(int i=0;i<4;i++)cascades[i].prepare(feeds[i]);
 for(auto k:feeds)for(int j=0;j<6;j++){
    double h=drop*(j+.5)/6,reach=max(0.,crest(k.x)-h);
    emitters.push_back({path(k.x,flight(reach),k),k.halfWidth*drop*.22});
 }
 load("materials.bin",palette);
 basalt=palette[0];ash=palette[1];dust=palette[2];outcrop=palette[3];reddish=palette[4];
 if(!closeup)observer={0,0,bed(0,0)+1.6};
 if(closeup){
   mesh(int(3400*q),int(1280*q),1,[](double u,double v){
     double x=mix(-694.,935.,u)-5700*pow(sat(1-u*3.6),3),z=mix(-20.,crest(x),v);
     return project({x,face(x,z),z},x,z);
   });
   mesh(int(1970*q),int(2270*q),2,[](double u,double v){
     double range=.62*exp(v*8.99-.86*sin(6.2831853*(v-.77))+.86*pow(v,12));
     V p=observer+world({(u-.5)*2.12*range,range,0});
     return project({p.x,p.y,floorH(p.x,p.y)},p.x,p.y);
   });
   rocks.make([](double x,double y){return floorH(observer.x+x,observer.y+y);},5.7,.98);
 }else{
 mesh(int(3750*q),int(480*q),1,[](double u,double v){
   double x=mix(-3750.,1980.,u),z=mix(-20.,crest(x),v);
   return project({x,face(x,z),z},x,z);
 });
 mesh(int(1910*q),int(2300*q),2,[](double u,double v){
   double y=1.05*exp(v*8.46),x=(u-.5)*1.76*y;
   return project({x,y,floorH(x,y)},x,y);
 });
 rocks.make(bed,4.9,1.27);
 }
 // Add larger clasts around the flow front in scattered groups. Keep partially buried.
 for(auto &r:rocks.stones){
   double scale=1.+.42*smooth((r.scale-.04)/.28)*smooth((r.center.y-3.)/3.);
   if(r.scale>.19)scale*=1.13;
   r.half=r.half*scale;r.scale*=scale;
   for(auto &axis:r.axis)axis=axis*(1./scale);
   r.center.z-=.072*r.half.z;
   if(closeup){
     r.center.x+=observer.x;r.center.y+=observer.y;
     r.center.z-=.052*r.half.z;
   }
 }
 rocks.nodes.clear();
 if(!rocks.stones.empty())rocks.partition(0,rocks.stones.size());
 background=film;
 int kind=3;
 for(auto k:feeds){
   if(closeup){
      const auto &flow=cascades[kind-3].strands;
      // Do not span disjoint paths with large artificial polygons.
      for(int a=0;a<int(flow.size())-1;a++){
        auto &l=flow[a],&r=flow[a+1];
        Point prev0{},prev1{};
        bool ok=false;
        for(int b=0;b<=Filament::steps;b++){
           double frac=b/double(Filament::steps),t0,t1;
           auto v0=l.at(frac,t0),v1=r.at(frac,t1);
           auto p0=project(v0,l.x,t0),p1=project(v1,r.x,t1);
           bool valid=abs(v1.y-v0.y)<1.9+1.25*frac;
           if(valid&&ok){
              triangle(prev0,prev1,p0,kind);
              triangle(prev1,p1,p0,kind);
           }
           prev0=p0;prev1=p1;ok=valid;
        }
      }
      kind++;continue;
   }
   mesh(int(6*k.halfWidth*q)+30,320,kind++,[&](double u,double v){
     double x=k.x+k.halfWidth*(2*u-1),t=flight(crest(x))*v;
     return project(path(x,t,k),x,t);
   });
 }
 // Locate impact on the talus separately along each stream.
 uint32_t seq=1775;
 auto r=[&](){return rnd(seq++);};
 for(auto k:feeds)for(int j=0;j<k.halfWidth*2;j++){
    double x=k.x+k.halfWidth*(2*r()-1);
    double start=.42*flight(crest(x)),end=flight(crest(x));
    for(int k0=0;k0<13;k0++){
       double t=.5*(start+end);
       V contact=path(x,t,k);
       if(contact.z>floorH(contact.x,contact.y))start=t;else end=t;
    }
    V p=path(x,start,k);
    if(j%12==0)emitters.push_back({p+V{0,-5,2},156.});
    for(int l=0;l<58;l++){
       double u=(r()-.5)*17,v=-r()*18,w=4+12*sq(r()),t=r()*2*w/grav;
       if(closeup){u*=.57;v*=.49;w*=.67;t*=.67;}
       V q=p+V{u*t,v*t,w*t-.5*grav*t*t};
       if(closeup){
          double radius=.024+.226*pow(r(),4);
          bead(q,radius,cool(12+4*t+25*r())-108*r());
          continue;
       }
       bead(q,.06+.5*pow(r(),4),cool(11+2*t+25*r())-108*r());
    }
 }
 for(auto k:feeds)for(int j=0;j<k.halfWidth*100;j++){
   double x=k.x+k.halfWidth*(2*r()-1),t=flight(crest(x))*r();
   V p=path(x,t,k);
   if(closeup){
      if(t<4. || r()>.38)continue;
      p=p+V{(r()-.5)*t*1.35,-t*r()*.86,-.55*r()};
      bead(p,.045+.29*pow(r(),4),cool(11+2*t+42*r())-140*r());
      continue;
   }
   p=p+V{(r()-.5)*t*2,-t*r()*1.23,0};
   bead(p,.08+.56*pow(r(),4),cool(11+2*t+42*r())-140*r());
 }
}
// Diagnostic only. Integrate the projected hot area at unit emissivity,
 // normalized to 1300 K. This camera sees a different aspect from Galileo.
thread_local double skinK=0,areaFraction=1;
double effectiveArea(double T,double um,double area){
 return T>500 ? area*expm1(14387.77/(1300*um))/expm1(14387.77/(T*um)) : 0.;
}
V spill(double x,double t,Run k,bool &missing,V pos){
 double ed=abs(x-k.x)/k.halfWidth;
 double f=min(1.,t/flight(crest(x))),d=k.thickness*k.speed/hypot(k.speed,grav*t);
 double span=fb(x/26.,t/13.,4),jets=fb(x/6.,t*.33,4),crust=fb(x/2.,t*1.7,4);
 double tear=fb(x/18.,t/5.3,5)+.46*jets+.42*span;
 missing=ed>.82+.42*jets+.28*span || tear+.36*crust+.17*noise(x/6.,5.)>.46-.15*f+.06*d;
 double exposure=smooth(.38+.81*jets+.93*span+.61*crust+.32*noise(x/38.,5.8)+.33*f);
 double age=17+97*sq(1.-exposure)+t*(1.-.39*exposure);
 double rag=fb(.8*x+.83*span,t*2.5+.96*jets,4);
 double T=cool(age)-156*sq(1.-exposure)-54*ed-136*sat(.42-jets)+60*crust+108*rag;
 T+=54*sat(fb(x/13+crust,t*.58,4)+.12)-17;
 if(closeup){
    // Age changes sharply between neighboring impacts. Project fine
    // structure in physical space so triangle diagonals never set its scale.
    double z=pos.z,depth=max(0.,drop+35-z);
    double tau=sqrt(2*depth/grav);
    double curl=fb(.73*x,z*.34,4);
    double grain=fb(x*.82,z*.092,4);
    double u=x+.46*curl+.74*fb(x/6.,z/38.,4)+.32*grain;
    double v=tau+.033*curl+.082*grain;
    double plates=broken(u*.87,v*13.);
    double chips=fb(u*2.7+.51*plates,v*49.,4);
    double margin=.82+.42*jets+.28*span-ed;
    double gap=.46-.15*f+.06*d-tear-.36*crust-.17*noise(x/6.,5.);
    double fray=vol(pos*.63,3);
    double intact=smooth((min(gap,margin)+.115*curl+.102*chips+.14*plates)/.24);
    double brittle=smooth(.23+.72*f-.64*exposure);
    missing=missing || intact<.045 || curl+.68*chips+.28*grain+.43*fray>1.16-.62*brittle;
    T-=133*(1.-intact);
    T+=91*plates+121*chips+83*curl+52*grain;
    T+=176*smooth(.16+2.6*plates+1.23*chips+.36*rag)*(1-exposure);
    if(z<drop*.44){
       double hot=smooth(.49+fb(x/7.,z/25.,4)+.61*grain+.42*fray);
       double rework=smooth((.44*drop-z)/(.21*drop));
       T=mix(T,1030+299*hot+113*plates+99*chips+153*fray,rework*.66);
       missing=missing || fray*rework>.55;
    }
    T=min(1650.,T);
    if(!missing)skinK=T;
    double reflected=clamp(.19+.26*curl+.43*chips+.19*plates+.19*rag,.023,.55);
    return emission(T)+basalt*(reflected*(1-.69*exposure))*V{1.,.86,.70};
 }
 if(!missing)skinK=T;
 return emission(T)+basalt*(.085+.49*(1.-exposure));
}
V incident(V p,V n){
 V light{};
 if(p.y<260)return light;
 for(auto &em:emitters){
    V v=em.p-p;
    double f=em.area/(em.area+PI*max(1.,v.dot(v)));
    light=light+emission(1290.)*(.46*f*sat(n.dot(v.unit())));
 }
 return light;
}
V cliffside(V p){
 double x=p.x,z=p.z,e=closeup?.31:.68;
 V n=V{face(x+e,z)-face(x-e,z),-2*e,face(x,z+e)-face(x,z-e)}.unit();
 double grit=vol(p*.59,4),slate=fb(x/24,z/87,4);
 double tilt=fb(x/454.,z/255.,4);
 double stratum=z+22*fb(x/152.,z/88.,5)+62*tilt;
 double layers=fb(x/42.,stratum/8.,4);
 double joint=broken(x/8.+tilt,z/10.);
 n=(n+V{.68*slate+.77*grit,0,.36*layers+.51*grit+.78*joint}).unit();
 double mu=sat(n.dot(S));
 // A finite curtain blocks some direct sunlight behind the outflow.
 if(mu>0&&z<drop)for(auto k:feeds){
    double t=(k.x-x)/S.x;
    if(t<0||t*S.z+z>=drop)continue;
    double f=flight(drop-t*S.z-z);
    V a=path(k.x,f,k);
    double width=k.halfWidth*(.51+abs(S.y/S.x));
    mu*=1-.73*smooth((width-abs(p.y+t*S.y-a.y))/(.51*width));
 }
 if(mu>0)for(double t=2.;t<1400.;t*=1.49){
   V q=p+S*t;
   if(q.z>=crest(q.x)+14)break;
   if(q.y>face(q.x,q.z)+.6){mu=0;break;}
 }
 double c=clamp(1+.21*layers+.48*slate+.59*grit+.51*tilt+.55*joint,.19,1.76);
 double fresh=smooth(.19+.52*slate-.27*n.z+.46*tilt+.58*fb(x/56.,z/67.,5));
 double pale=smooth(.28+.33*layers+.58*tilt+.56*fb(x/130.,stratum/84.,5)+.53*n.z);
 V rho=mix(mix(ash,reddish,.6),outcrop,pale*.73);
 rho=mix(rho,basalt,fresh*.80);
 double cap=fb(x/128.,z/181.,5);
 double channel=smooth(.68+.9*cap-.74*tilt+.5*joint);
 rho=mix(rho,basalt,channel*.68);
 double rubble=fb(x/177.,z/102.,4);
 double oldflow=smooth((.51*drop-z)/(.31*drop)+.69*rubble+.56*joint);
 rho=mix(rho,basalt*.83,.77*oldflow);
 rho=rho*clamp(.85+.3*cap+.29*rubble,.46,1.3);
 rho=mix(rho,reddish,smooth(.06+.86*cap+.3*layers)*.33);
 if(closeup){
   // Weathered relief reveals discontinuous beds, offset by slumps.
   double level=z+.057*x+15*tilt+3.1*slate+2.1*joint;
   double strata=fb(x/92.,level/13.,5)+.6*fb(x/32.,level/3.,4);
   rho=mix(rho,basalt*.58,.64*smooth(.28+1.17*strata+.53*tilt));
   c*=clamp(.88-.37*strata+.28*rubble,.46,1.3);
 }
 double depth=abs(z-crest(x));
 double fillet=smooth(depth/19.);
 rho=mix(ash,rho,fillet);
 for(auto k:feeds){
    double dx=abs(x-k.x-12.*fb(x/38.,z/115.,3));
    rho=mix(rho,basalt*.69,1-smooth((dx-k.halfWidth*.83)/(24.+depth*.074)));
 }
 return rho*c*(V{1.,.952,.832}*(.028+.014*n.z)+white*(.89*mu)+incident(p,n));
}
bool shadow(V p){
 for(double t=.046;t<44;t*=1.62){
   V q=p+S*t;if(!closeup&&q.z>9.2)break;
   if(floorH(q.x,q.y)>q.z+.009)return true;
 }
 return false;
}
V surfaceLight(V p,V d,double dist){
 double x=p.x,y=p.y,e=clamp(.65*dist/focal,.0035,2.);
 V n=V{floorH(x-e,y)-floorH(x+e,y),floorH(x,y-e)-floorH(x,y+e),2*e}.unit();
 double a=fb(x/27.,y/18.,5),b=fb(x*.57,y*.72,5),c=fb(x*4.8,y*5.2,4);
 double grain=fb(x*166,y*116,3),chips=fb(x*31,y*35,4);
 double grit=broken(x*62+y*8,y*78);
 double clast=fb(x*8.6+.7*chips,y*11.+c,3);
 double beds=fb(x/3.,y/7.,4);
 double cover=smooth(.26+.36*a+.43*beds+.17*b+.13*c+.11*mottling(x,y)+.25*clast);
 double cleft=smooth(.63+.55*chips+.53*clast+.48*b-.9*grit-.59*c);
 double relief=.49-.23*cover;
 V N=(n+V{relief*(chips+grain+.51*b+grit),relief*(c+noise(x*32,y*35)+.72*grain+clast),0}).unit();
 double mu=sat(N.dot(S));
 if(n.dot(S)<.01 || (mu>0&&dist<145&&(rocks.blocks(p+n*.004,S)||shadow(p))))mu=0;
 double v=clamp(1+.16*a+.15*b+.27*c+.34*chips+.66*grain+.43*grit+.106*mottling(x,y),.13,1.71);
 double weathering=fb(x/8.+.16*c,y/13.,5);
 V rho=mix(basalt*1.19,mix(ash,reddish,smooth(.43+1.29*beds+.44*a)),.19+.81*cover);
 rho=mix(rho,ash,smooth(.35+.98*weathering+.51*b)*.39);
 rho=mix(rho,dust,smooth(cover+.18*a+clast*.33+.19*n.z+.47*weathering-.48)*cleft*.68);
 if(y>145 && (!closeup||dist>45)){
    double patch=fb(x/160.,y/218.,4);
    rho=mix(rho,mix(basalt,rho,smooth(.46+patch*1.36+.36*a+.19*b)),smooth((dist-45)/40.));
    if(y>700 && p.z>7){
       rho=mix(rho,reddish,sat(.33+.32*n.z+.48*patch+.46*a)*smooth((p.z-7)/9)*smooth((dist-45)/40.));
       if(mu>0)for(double step=1;step<245;step*=1.72){
          V sq=p+S*step;
          if(floorH(sq.x,sq.y)>sq.z+.24){mu=0;break;}
       }
    }
 }
 if(closeup && dist>45){
   double slump=fb(x/67.,y/84.,5)+.64*a+.37*beds;
   double talus=smooth((p.z-9)/15.);
   rho=mix(rho,basalt*.70,talus*smooth(.32+1.25*slump+.3*b-.44*n.z+.47));
   v=mix(v,clamp(.91+.25*a+.23*b+.21*beds+.12*c,.31,1.5),smooth((dist-45)/140));
 }
 double light=.72*mu+.28*mu/(mu+.17+sat(-N.dot(d)));
 V out=rho*v*(white*light+V{.032,.030,.023}*(.53+.47*cleft)+incident(p,n));
 if(y>850 && (!closeup||dist>90)){
   double channel=0;
   for(auto k:feeds){
     double lateral=k.x+(closeup?0.:sat(1-p.z/drop)*(31*noise(k.x/123.,4.4)+14*sat(1-p.z/drop)));
     double dx=x-lateral-24*fb(x/185.,y/183.,4)-6.*a;
     double dy=edge(x)-y;
     double w=k.halfWidth*.94+sat(dy/drop)*(closeup?24:36);
     channel=max(channel,sat(1.-sq(dx/w))*smooth((drop*1.91-dy)/(.68*drop)));
   }
   if(closeup)channel*=smooth((dist-90)/25.);
   double thin=fb(x/13.+b,y/61.+.71*a,4);
   if(closeup){
     double crust=smooth(channel+.21*a+.28*thin+.11*b)*smooth(channel*8);
     out=mix(out,out*V{.30,.26,.23},crust);
   }
   double open=smooth(channel+.31*a+.29*b+.29*c-.27+.62*thin)*channel;
   areaFraction=channel;skinK=channel>.04?738+open*478+51*b+76*thin:0.;
   out=out*(1-.72*sqrt(channel))+emission(skinK)*channel;
 }
 return out;
}
V sample(int i,int j,double &depth){
 skinK=0;areaFraction=1;
 int k=j*W+i;
 auto pix=film[k];depth=pix.t;V r=ray(i,j),dir=r.unit();
 if(pix.kind>=3&&pix.kind<7){
   bool hole=false;
   V col=spill(pix.u,pix.v,feeds[pix.kind-3],hole,observer+r*pix.t);
   if(!hole)return col;
   pix=background[k];depth=pix.t;
 }
 if(pix.kind==14){skinK=pix.u-72*pix.v;return emission(skinK);}
 V p=observer+r*pix.t;
 auto hit=rocks.trace(observer,dir,min(162.,pix.t*r.len()));
 if(hit.index>=0){
    V q=observer+dir*hit.t;
    auto &rock=rocks.stones[hit.index];
    double buried=smooth((q.z-floorH(q.x,q.y))/(.53*rock.scale+.006));
    double shale=vol(q*24.,3),grit=vol(q*134.,3);
    V c=rocks.shade(hit,observer,dir,S,basalt,mix(ash,reddish,rock.dust),
                       {.033,.029,.021},shadow);
    if(closeup)c=c+basalt*incident(q,hit.normal);
    return c*clamp((.59+.41*buried)*(1.+.45*shale+.88*grit+.18*vol(q*381.,2)),.21,1.55);
 }
 if(pix.kind==1)return cliffside(p);
 if(pix.kind==2)return surfaceLight(p,dir,r.len()*pix.t);
 return halo.at(i,j)*.115;
}
}
