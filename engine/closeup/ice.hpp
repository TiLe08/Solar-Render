#pragma once
#include "../../bodies/enceladus/polar.hpp"
namespace ice {
enum Body{PLUTO,MIRANDA,ENCELADUS};
Body world;
V light,uranus,pole;
double ridges(double x,double y,int count){
    double h=0,a=.56,w=1;
    for(int i=0;i<count;i++){
        double d=sq(1-abs(noise(x,y)));
        h+=a*d*w;w=sat(1.7*d);
        double t=x;x=.81*x+1.88*y+17;y=-1.88*t+.81*y+59;a*=.495;
    }
    return h;
}
double cellEdge(double x,double y){
    double a=10,b=10;
    int i=floor(x),j=floor(y);
    for(int k=i-1;k<=i+1;k++)for(int l=j-1;l<=j+1;l++){
        double d=sq(x-k-.5-.32*lattice(k,l))+sq(y-l-.5-.32*lattice(k+7,l-11));
        if(d<a){b=a;a=d;}else if(d<b)b=d;
    }
    return sqrt(b)-sqrt(a);
}
double crater(double x,double y,double size){
    x=x/size+17.33;y=y/size+8.25;
    int i=floor(x),j=floor(y);
    double k=lattice(i,j);
    if(k<.24)return 0;
    double r=.108+.205*sq(k);
    double a=hypot(x-i-.5-.101*lattice(i+3,j),y-j-.5-.12*lattice(i,j+13))/r;
    if(a>1.55)return 0;
    return size*r*(.083*gauss((a-1)/.168)-.36*sat(1.-a*a));
}
double plainEdge(double x,double y){
    return min(x-1.+3.6*sin(y*.189)+.076*y,18.-x+.112*y+5.*sin(y*.17-2))+3.4*fb(x/7,y/11);
}
double pluto(double x,double y){
    double edge=plainEdge(x,y);
    double curv=sagitta(1188.3,x,y);
    double w=fb(x*.28,y*.25,6);
    double u=x+.79*w+2.6*fb(x/10+1,y/18),v=y+.47*w;
    double breakUp=cellEdge((u+2.2)/9.6,(v-1.6)/8.4);
    double r=ridges(.184*u+.033*v,.167*v,8);
    double mass=.64+.43*fb(x/17+2,y/14)+.13*noise(x/6,y/8);
    double h=(3.63*mass*(.23+1.06*r)*(.6+.4*smooth(breakUp*4))+.19*w);
    h*=smooth(.4-edge/4.5);
    h+=(.22*fb(x*.64,y*.7,6)+.062*fb(x*3.1,y*3.67,4))*smooth(h/.35);
    double plain=cellEdge((x+.48*w)/18,(y+.6*w)/20);
    double gl=.018+.087*smooth(plain*2.7)+.018*w+.005*fb(x*3,y*3,4);
    return max(gl,3.85*tanh(h*(1.16+.31*sin(.31*x))/3.85))-curv;
}
double fault(double x,double y){
    return x+.114*y-2.9*sin(y*.138)-1.9*fb(x/7.+7,y/9,5);
}
double miranda(double x,double y){
    double u=fault(x,y),k=fb(x*.17+4,y*.18,6),w=ridges(x*.81,y*.38,6);
    double t=u+.27*k+.09*fb(x,y);
    double v=.23*fb(x*.74,y*.77)+.71*fb(x/4,y/5,7);
    double cliff=1.-smooth((t+6.6)/2.75);
    double right=smooth((t-4.1)/3.2);
    double wall=2.41*cliff+3.36*right;
    double basin=1.-.85*smooth(wall/.5);
    double ridge=.21*abs(fb(u*1.52,y*.148,5))+.135*abs(fb(u*4,y*.45,4));
    double r=1.75*smooth((y-19+2.4*k)/9.);
    double h=wall+r+(.24+.79*smooth(wall*.62))*v+.67*(w-.38)*(.29+gauss((u+5)/1.8)+gauss((u-6.1)/1.7));
    h+=basin*(ridge+.34*abs(noise(u*.42,y*.13))+.08*fb(x,y,5));
    for(double a:{9.,3.2,1.3,.52,.2})h+=crater(x,y,a)*.8;
    return h-sagitta(236.,x,y);
}
void setup(Body b,int detail,double pitch,double roll,double fov){
    world=b;
    if(b==PLUTO){
        cam.aim({2.8,0,3.08},3,pitch,roll,fov);
        light=direction(48,5.2);
        land.build(detail,136,-68,-5,pluto);
    }else if(b==MIRANDA){
        cam.aim({.3,0,3.98},0,pitch,roll,fov);
        light=direction(-67,14.);
        uranus=direction(4,14.4);
        V e=direction(94,0)*.78+direction(4,104.4)*.626;
        pole=(e.unit()*cos(rad*3.86)-uranus*sin(rad*3.86)).unit();
        land.build(detail,80,-40,-6,miranda);
    }else{
        cam.aim({0,-317.0,32.0},0,pitch,roll,fov);
        light=direction(-26,7.0);
        land.build(detail,344,-172,-172,polar::body);
    }
}
V giant(V d){
    double dist=129872.,a=25559.,b=24973.;
    V o=uranus*(-dist),col{};
    if(d.dot(uranus)<.88)return col;
    double f=sq(a/b)-1.,p=d.dot(pole),s=o.dot(pole);
    double A=1+f*p*p,B=o.dot(d)+f*s*p,C=norm2(o)+f*s*s-a*a;
    double D=B*B-A*C,t=1e20;
    if(D>=0){
        t=(-B-sqrt(D))/A;
        V q=o+d*t,n=(q+pole*(f*q.dot(pole))).unit();
        double mu=sat(-n.dot(d)),mu0=sat(n.dot(light)),lat=asin(n.dot(pole));
        double k=fb(lat*24,q.x/4990.,6);
        V haze=mix({.325,.657,.731},{.71,.812,.763},.85*smooth((lat-.59)*3));
        double band=1+.031*k+.017*fb(lat*85,5)+.095*gauss((lat-.68)/.037);
        col=haze*(band*pow(mu,.32)*pow(mu0,.67)*.92)+V{.51,.83,.97}*(.18*pow(1-mu,3)*smooth(mu0*6));
    }
    // Pixel coverage for the narrow dark ring system, in the inclined ring plane.
    if(abs(p)>.003&&-s/p<t&&-s/p>0){
        V q=o-d*(s/p);double r=q.len();
        if(r>36000&&r<55000&&(q.dot(light)>0||norm2(q)-sq(q.dot(light))>a*a)){
            V m=q.unit();
            double dr=abs(s/p)*px*(m-pole*(m.dot(d)/p)).len();
            const double rr[]={41837,42234,42571,44718,45661,47176,47627,48300,51149};
            const double ww[]={2.,3.,3.,8.,9.,2.,4.,6.,58.};
            for(int i=0;i<9;i++){
                double cov=sat((.5*(dr+ww[i])-abs(r-rr[i]))/max(dr,.1));
                col=mix(col,V{.015,.014,.013},min(cov,ww[i]/max(dr,.1))*.94);
            }
        }
    }
    return col;
}
V surface(V d,double t){
    if(world==ENCELADUS)return polar::ice(d,t,light);
    V p=cam.eye+d*t;
    double x=p.x,y=p.y,z=p.z,e=land.step*.75;
    auto h=[](double x,double y){return land.get(x,y);};
    V n=V{h(x-e,y)-h(x+e,y),h(x,y-e)-h(x,y+e),2*e}.unit();
    double curvature=sagitta(world==PLUTO?1188.3:world==MIRANDA?236:252.1,x,y);
    double elev=z+curvature,occ=0;
    for(double r:{.085,.24,.68,1.8}){
        occ+=.134*sat((h(x+r,y)+h(x-r,y)+h(x,y+r)+h(x,y-r)-4*z)/r);
    }
    double grain=fb(x*41+z*13,y*37+z*11,4),patch=fb(x*2.,y*2.,6);
    double w=fb(.73*x,y*.72,6);
    double slope=sqrt(max(0.,1.-n.z*n.z));
    double strata=fb(x*1.8,21*z+1.1*x-1.42*y+.99*patch,4);
    double fracture=fb(x*9-1.7*z,y*9+z,4);
    double slab=world==PLUTO?smooth((.188-elev+.051*patch+.033*grain+.043*fracture)/.083):0.;
    bool plain=slab>.001;
    double bump=(.065+.206*slope)*(1.-.77*slab);
    n=(n+V{grain,noise(x*54+z*17,y*55),0}*bump).unit();
    double mu0=sat(n.dot(light)),mu=sat(-n.dot(d));
    if(mu0>0&&land.hit(p+V{0,0,.0013},light,.001)>0)mu0=0;
    double direct=.76*mu0+.24*mu0/(mu0+mu+.025);
    double frost=smooth(.56+.93*w+.37*patch+.34*strata+.26*grain-.87*slope+.17*elev);
    V c,fill;
    if(world==PLUTO){
        c=mix({.29,.181,.136},{.85,.776,.69},frost);
        if(plain){
            double flow=fb((x+.4*y)/3.,y/8.,5);
            double bend=x+.56*w+.7*flow;
            double f=cellEdge(bend/18,(y+.6*w)/20);
            double v=fb((bend+flow)*7,y*.71+patch,5);
            double drift=fb(bend*.27,y*.09+1.,6);
            V iceSheet=mix({.45,.31,.222},{.91,.844,.77},smooth(.61+w*.17+patch*.09+elev*1.3+.64*drift+.16*flow));
            iceSheet=iceSheet*(1.-.24*gauss(f/.022)-.118*gauss(f/.061)+.148*v+.119*flow);
            c=mix(c,iceSheet,slab);
        }
        fill={.013,.018,.03};
    }else{
        c=mix({.23,.20,.175},{.57,.553,.525},.15+.81*frost);
        fill={.021,.025,.031};
    }
    double detail=.15*grain+.16*fracture+.18*patch+.18*strata+.11*w;
    return c*(1.+detail*(1.-.69*slab))*(white*direct+fill*(.65+.35*n.z))*(1-occ);
}
V plutoRay(V d){
    double t=land.hit(cam.eye,d);
    if(t<0&&d.z<0){
        double u=0,v=0;
        if(Sphere{{0,0,-1188.3},1188.3}.interval(cam.eye,d,u,v))t=u;
    }
    V ground=t<0?V{}:ice::surface(d,t);
    double air=0,layers=0;
    double reach=t>0?t:370.;
    for(int i=0;i<56;i++){
        double s=reach*sq((i+.5)/56.),ds=reach*(2*i+1)/(56*56.);
        double h=sqrt(sq(1188.3+cam.eye.z)+s*(s+2*(1188.3+cam.eye.z)*d.z))-1188.3;
        if(h>185)break;
        double den=.028*exp(-max(0.,h)/20.)+.85*exp(-max(0.,h)/2.6);
        air+=ds*den;
        layers+=ds*(.21*gauss((h-3.3)/.23)+.105*gauss((h-4.9)/.26)+.068*gauss((h-6.2)/.23)+.037*gauss((h-9.4)/.45));
    }
    V tint=V{.151,.321,.67}*(.72+3.4*pow(sat(d.dot(light)),5));
    return ground*exp(-air*.0034)+tint*((air+layers)*.00165);
}
V mirandaRay(V d){
    double t=land.hit(cam.eye,d);
    return t<0?giant(d):ice::surface(d,t);
}
}
