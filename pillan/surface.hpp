#pragma once
// Late-eruption reconstruction. Coordinates are camera right, forward, up in metres.
namespace surface {
double drop=440.;
double edge(double x){
 return 2230-.48*x+95*fb(x/1000.,.31,4)+31*fb(x/204.,15.,5)+6*fb(x/36.,19.,4);
}
double crest(double x){
 double h=87*fb(x/856.,1.4,5)+25*fb(x/142.,6.1,5)+5*fb(x/24.,8.3,4);
 return drop+(h+18)*(1-.67*exp(-sq((x-148)/240.)))+3.4*fb(x/34,3.,4);
}
// An upper break in slope above a stepped, partly buried scarp.
double face(double x,double z){
 double d=max(0.,crest(x)-z),u=x+.049*d;
 double joints=abs(fb(u/68.,z/201.,4)+.48*noise(x/167,z/400.));
 double bands=fb(x/154.,(z+4.8*fb(x/261.,z/300.,4)+.014*x)/10.,4);
 double slump=fb(x/344.,z/320.,5)+.37*fb((x+.2*z)/145.,z/98.,4);
 double rough=60*slump+31*(joints-.24)+1.65*bands+7*fb(x/16.,z/37.,5);
 return edge(x)-d*(.11+.38*smooth(d/drop)) + smooth(d/84)*rough;
}
double bed(double x,double y){
 double range=hypot(x,y);
 double s=fb(x*.068,y*.095,4),m=fb(x*.49,y*.38,4);
 double ridge=abs(s+.22*m);
 double h=.23*s+.093*m+.095*ridge;
 h+=.054*fb(x*2.7,y*2.2,4)+.016*fb(x*11.,y*14.,3);
 h+=smooth((range-4)/21)*(.63*fb(x/27,y/37,4)+.27*ridge+.12*m);
 // Low, old flow margin. No requirement for a raised observation platform.
 return h+7.7*(1-smooth((y-.33*x+15*s-23)/97));
}
double apron(double x,double y){
 double dist=edge(x)-y;
 double a=fb(x/167.,y/145.,5),b=fb(x/42.,y/27.,4);
 double reach=.97*drop+drop*(.18*a+.052*b+.011*fb(x/11.,y/9.,4));
 double extent=max(0.,reach-dist);
 // End the talus inside the wall. Extending it behind the rim causes a false skyline.
 double mound=min(extent,max(0.,dist-.14*drop));
 mound*=1-.31*exp(-sq((x-153)/173.));
 return mound*(.49+.018*b)+smooth(mound/30.)*(2.*b+.6*fb(x/4.,y/6.,4));
}
double floorH(double x,double y){
 if(y<110)return bed(x,y);
 double w=fb(x/145.,y/106.,5),g=fb(x/43.,y/23.,5);
 double h=1.4+1.9*w+1.16*g+.61*fb(x/9.,y/8.,4)+.28*fb(x/1.3,y/1.6,4);
 if(y>700)h+=apron(x,y);
 return (y<155?mix(bed(x,y),h,smooth((y-110)/45)):h)-sq(y)/3643200.;
}
struct Run{double x,halfWidth,speed,thickness;};
// Irregular partitions of one main flow.
const Run feeds[]={{-216,8,4.2,.51},{17,14,5.6,.82},{143,62,6.17,1.3},{248,12,4.6,.67}};
V path(double x,double t,Run k){
 double z=crest(x)-.5*grav*t*t,f=sat(1-z/drop),v=k.speed*(1+.18*fb(x/29.,5.,4));
 double u=x+f*(12*fb(x*.03,t*.04,4)+31*noise(x/123,4.4)+14*f);
 double y=edge(x)-v*t;
 // Once the trajectory meets the rock, follow its surface as a thin runnel.
 return {u,min(y,face(u,z)-1.4),z};
}
void geometry(double q){
 observer={0,0,bed(0,0)+1.6};
 mesh(int(3750*q),int(480*q),1,[](double u,double v){
   double x=mix(-3750.,1980.,u),z=mix(-20.,crest(x),v);
   return project({x,face(x,z),z},x,z);
 });
 mesh(int(1910*q),int(2300*q),2,[](double u,double v){
   double y=1.05*exp(v*8.46),x=(u-.5)*1.76*y;
   return project({x,y,floorH(x,y)},x,y);
 });
 rocks.make(bed,3.8,1.27);
 background=film;
 int kind=3;
 for(auto k:feeds){
   mesh(int(6*k.halfWidth*q)+30,320,kind++,[&](double u,double v){
     double x=k.x+k.halfWidth*(2*u-1),t=flight(crest(x))*v;
     return project(path(x,t,k),x,t);
   });
 }
 uint32_t seq=1775;
 auto r=[&](){return rnd(seq++);};
 for(auto k:feeds)for(int j=0;j<k.halfWidth*100;j++){
   double x=k.x+k.halfWidth*(2*r()-1),t=flight(crest(x))*r();
   V p=path(x,t,k);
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
V spill(double x,double t,Run k,bool &missing){
 double ed=abs(x-k.x)/k.halfWidth;
 double f=t/flight(crest(x)),d=k.thickness*k.speed/hypot(k.speed,grav*t);
 double span=fb(x/26.,t/13.,4),jets=fb(x/6.,t*.33,4),crust=fb(x/2.,t*1.7,4);
 double tear=fb(x/18.,t/5.3,5)+.46*jets+.42*span;
 missing=ed>.82+.42*jets+.28*span || tear+.36*crust+.17*noise(x/6.,5.)>.46-.15*f+.06*d;
 double exposure=smooth(.38+.81*jets+.93*span+.61*crust+.32*noise(x/38.,5.8)+.33*f);
 double age=18+88*sq(1.-exposure)+t*(1.-.39*exposure);
 double T=cool(age)-165*sq(1.-exposure)-56*ed-146*sat(.42-jets)+52*crust;
 if(!missing)skinK=T;return emission(T)+V{.018,.016,.014}*(1.-exposure);
}
V incident(V p,V n){
 V light{};
 for(auto k:feeds){
   V source={k.x,edge(k.x),drop*.57};
   V v=source-p;
   double area=k.halfWidth*drop*1.2;
   double f=area/(area+PI*max(1.,v.dot(v)));
   light=light+V{1.,.139,.017}*(.69*f*sat(n.dot(v.unit())));
 }
 return light;
}
V cliffside(V p){
 double x=p.x,z=p.z,e=1.2;
 V n=V{face(x+e,z)-face(x-e,z),-2*e,face(x,z+e)-face(x,z-e)}.unit();
 double grit=vol(p*.59,4),slate=fb(x/24,z/87,4);
 double layers=fb(x/137,(z+.014*x+4.8*fb(x/261.,z/300.,4))/9,4);
 n=(n+V{.41*slate+.49*grit,0,.51*layers+.43*grit}).unit();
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
 double c=clamp(1+.15*layers+.53*slate+.45*grit+.37*fb(x/360,z/300,4),.35,1.72);
 V rho=mix(V{.057,.054,.052},V{.145,.129,.102},smooth(n.z*.53+.21*layers+.69*slate+.18+.52*fb(x/343,z/303,5)));
 return rho*c*(white*(.044+.86*mu)+incident(p,n));
}
bool shadow(V p){
 for(double t=.046;t<44;t*=1.62){
   V q=p+S*t;if(q.z>9.2)break;
   if(bed(q.x,q.y)>q.z+.009)return true;
 }
 return false;
}
V surfaceLight(V p,V d,double dist){
 double x=p.x,y=p.y,e=clamp(.65*dist/focal,.0035,2.);
 V n=V{floorH(x-e,y)-floorH(x+e,y),floorH(x,y-e)-floorH(x,y+e),2*e}.unit();
 double a=fb(x/27.,y/18.,5),b=fb(x*.57,y*.72,5),c=fb(x*4.8,y*5.2,4);
 double grain=fb(x*118,y*106,3),chips=fb(x*22,y*25,4);
 double beds=fb(x/3.,y/7.,4);
 double cover=smooth(.31+.39*a+.52*beds+.21*b+.26*c+.082*mottling(x,y));
 double relief=.46-.19*cover;
 V N=(n+V{relief*(chips+grain+.51*b),relief*(c+noise(x*32,y*35)+.67*grain),0}).unit();
 double mu=sat(N.dot(S));
 if(n.dot(S)<.01 || (mu>0&&dist<145&&(rocks.blocks(p+n*.004,S)||shadow(p))))mu=0;
 double v=clamp(1+.24*a+.25*b+.36*c+.36*chips+.42*grain+.106*mottling(x,y),.25,1.74);
 V rho=mix(V{.068,.064,.061},V{.167,.149,.124},cover);
 if(y>145)rho=rho*(.73+.16*fb(x/112.,y/116.,5));
 double light=.72*mu+.28*mu/(mu+.17+sat(-N.dot(d)));
 V out=rho*v*(white*(light+.041)+incident(p,n));
 if(y>850){
   double channel=0;
   for(auto k:feeds){
     double dx=x-k.x-17-35*fb(x/185.,y/183.,4)-11*a;
     double dy=edge(x)-y;
     double w=k.halfWidth*.86+sat(dy/drop)*32;
     channel=max(channel,sat(1.-sq(dx/w))*smooth((drop*1.62-dy)/(.68*drop)));
   }
   double open=smooth(channel+.57*a+.49*b+.32*c-.28)*channel;
   areaFraction=channel;skinK=channel>.04?800+open*489+69*b:0.;
   out=out*(1-.64*channel)+emission(skinK)*channel;
 }
 return out;
}
V sample(int i,int j,double &depth){
 skinK=0;areaFraction=1;
 int k=j*W+i;
 auto pix=film[k];depth=pix.t;V r=ray(i,j),dir=r.unit();
 if(pix.kind>=3&&pix.kind<7){
   bool hole=false;
   V col=spill(pix.u,pix.v,feeds[pix.kind-3],hole);
   if(!hole)return col;
   pix=background[k];depth=pix.t;
 }
 if(pix.kind==14){skinK=pix.u-72*pix.v;return emission(skinK);}
 V p=observer+r*pix.t;
 auto hit=rocks.trace(observer,dir,min(162.,pix.t*r.len()));
 if(hit.index>=0){
    return rocks.shade(hit,observer,dir,S,{.063,.058,.055},{.143,.127,.106},
                       {.051,.048,.045},shadow);
 }
 if(pix.kind==1)return cliffside(p);
 if(pix.kind==2)return surfaceLight(p,dir,r.len()*pix.t);
 return halo.at(i,j)*.15;
}
}
