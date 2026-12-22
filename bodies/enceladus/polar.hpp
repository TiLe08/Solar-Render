#pragma once
// Local south-polar tangent plane in km. Map from along-strike distance
// and cross-strike distance to the physical plane and back.
namespace polar {
constexpr double R=252.1, ca=0.6427876096865394,sa=0.766044443118978;
V plane(double u,double v){return {u*ca+v*sa,-u*sa+v*ca,0};}
double waviness(double u,int r){
    return 2.46*sin(u*.084+r*.53)+1.85*noise(u/11.,r+63)
          +.72*noise(u*.24,r+44)+.23*noise(u*.57,6+r)+.086*noise(u*1.12,12+r);
}
double axis(double u,int r){return (r-1.5)*35.+waviness(u,r);}
struct Site {double u,v,dist; int row;};
Site locate(double x,double y){
    double u=ca*x-sa*y,v=sa*x+ca*y;
    int r=clamp(int(2+v/35.),0,3);
    return {u,v,v-axis(u,r),r};
}
double body(double x,double y){
    auto [u,v,s,r]=locate(x,y);
    double d=abs(s),w=fb(x/16,y/19,4);
    double g=fb(u/8,v/9,4),t=fb(u/4.,v/5.,4);
    double line=v+1.6*sin(.1*u+.18*v)+2.4*w+.69*g+.29*t;
    double fletch=u+.37*v+2.7*w+.98*t;
    double gouge=fb(fletch*.159,v*.024,5);
    double rille=fb(.156*line,u*.029,6);
    double fissures=.81*x-.35*y+1.1*g+.35*t;
    // Corrugated terrains in rotated blocks, fine fractures cutting across them.
    double block=smooth(.19+1.6*w+.52*g);
    double a=fb(line*.63,u*.064,5),b=fb(.44*fissures,.094*y,5);
    double z=.46*fb(x/32,y/47,6)+.19*w+.071*t;
    z+=mix(.13*abs(a)+.049*a,.114*abs(b)+.085*b,block);
    z+=.018*fb(line*2.7,u*.27,4)+.011*fb(x*1.6,y*1.6,4);
    z-=.054*gauss(b/.079)*smooth(.45+g)*smooth((d-2)/4.);
    z+=.14*abs(gouge)*smooth(.59+g)+.175*abs(rille)*smooth(.61-g);
    z-=.092*gauss((rille-.21)/.063)*smooth(.54-g)+.085*gauss((gouge-.18)/.082)*smooth(.42+g);
    z+=.035*fb(x*.65,y*.55,4);
    double active=1-smooth((abs(u)-58.)/16.);
    // Paired fault shoulders and a narrow, uneven central trough.
    double wide=1+.22*g+.08*t;
    double k=d/wide;
    double wall=.133*gauss((k-1.28)/.66)-.225*gauss(k/.57)-.127*gauss(k/.19);
    wall+=.047*gauss((k-2.37)/.39)+.024*gauss((k-3.1)/.4);
    wall+=.045*fb(k*3.1,u*.39,4)*gauss(k/3.2);
    z+=active*(1+.25*t)*wall;
    return z-sagitta(R,x,y);
}
V ice(V d,double t,V light){
    V p=cam.eye+d*t;
    double x=p.x,y=p.y;
    auto site=locate(x,y);
    double e=max(.065,land.step*.78);
    auto h=[](double x,double y){return land.get(x,y);};
    V n=V{h(x-e,y)-h(x+e,y),h(x,y-e)-h(x,y+e),2*e}.unit();
    double shadow=0;
    for(double a:{.34,1.3,4.7}){
        double nearby=(h(x+a,y)+h(x-a,y)+h(x,y+a)+h(x,y-a))*.25;
        shadow+=.29*sat((nearby-p.z)*4/a);
    }
    V radial=(p+V{0,0,R}).unit();
    double rho=radial.dot(light),mu=sat(-n.dot(d)),mu0=sat(n.dot(light));
    if(rho<-.08||(mu0>0&&land.hit(p+V{0,0,.00048},light,.0006)>0))mu0=0.;
    // Disk-integrated sky fill approximation, 14.6 degree Saturn semidiameter.
    V saturn=direction(-138,.8);
    double s=n.dot(saturn),gate=smooth(.5+radial.dot(saturn)/.5);
    double indirect=(.5*(s+sqrt(s*s+.016)))*gate;
    double fine=fb(site.u*.42,site.dist*1.65,4);
    double groove=gauss(site.dist/(1.9+.38*fine))*(1-smooth((abs(site.u)-56)/18));
    double albedo=.96+.068*fb(x*.25,y*.23,5)+.062*fine-.217*groove;
    albedo*=1.+.094*fb(site.u*.043,site.v*.21,4)+.065*fb(site.u*.64,site.v*.48,5);
    V color=mix({.956,.979,1.},{.66,.84,.945},groove)*albedo;
    double direct=.81*mu0+.19*mu0/(mu0+mu+.15);
    V sky=V{.0029,.0042,.0061}+V{.022,.026,.032}*indirect;
    return color*(sky*(1-shadow)+V{1.,.992,.966}*direct);
}
}
