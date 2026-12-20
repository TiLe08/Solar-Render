#pragma once
namespace loops {
// In this file the unit of length is a megametre (1000 km).
const V center{0,0,-695.7};
const Sphere disk{center,695.7};
const double distance=1000;
V quiet(V d){
    double s,e;
    bool on=disk.interval(cam.eye,d,s,e);
    V p=cam.eye+d*(on?s:-(cam.eye-center).dot(d))-center;
    double h=max(0.,p.len()-disk.radius);
    double x=p.x,y=p.y;
    double mu=abs(d.dot(p.unit()));
    double v=fb(.041*x,.044*y+1,6),u=fb(.063*x,.056*y,6);
    double a=x+5*v,b=y+5*u;
    double f=fb(a*.21,b*.23,6),g=fb(a*.36+f,b*.35+u,6);
    double q=fb(x*1.3,y*.8,4);
    double lanes=ice::cellEdge(a/21.,b/21.);
    double net=.19+.37*gauss(lanes/.125)+.21*gauss(lanes/.047);
    double z=(.14+.37*gauss((x+87)/38.)+.34*gauss((x-47)/39.));
    double base=net*exp(1.37*v+.61*u+1.65*f+.89*g+.64*q);
    double foot=z*(.31+gauss((y+64)/56.));
    double haze=fb(x*.085,h*.069,6);
    double limb=.068*exp(-h/30)*exp(.69*haze);
    double k=on?.345*base*(.19+foot)*(.92+.36/(mu+.17)):0;
    double plume=fb(x*.071,h*.047,5);
    if(!on)k+=.031*gauss(h/65)*gauss((x+47)/140)*exp(plume*1.94);
    k+=limb*(on?.28+.26*exp(-mu*8.):1.);
    return {k,k,k};
}
struct Projector {
    vector<float> data;
    Projector():data(W*H,0){}
    void emit(V pos,double width,double luminosity){
        V delta=pos-cam.eye;
        double depth=delta.dot(cam.f);
        if(depth<1.)return;
        double scale=1./(px*depth);
        double x=.5*W+delta.dot(cam.right)*scale,y=.5*H-delta.dot(cam.up)*scale;
        double sigma=sqrt(.2025+sq(width*scale));
        double r=2.8*sigma;
        if(x<-r||y<-r||x>=W+r||y>=H+r)return;
        double t0,t1;
        if(disk.interval(cam.eye,delta.unit(),t0,t1)&&t0<delta.len()-.015)return;
        double amp=luminosity*scale*scale/(2*PI*sigma*sigma),k=.5/(sigma*sigma);
        int i0=max(0,int(x-r)),i1=min(W-1,int(x+r)),j0=max(0,int(y-r)),j1=min(H-1,int(y+r));
        for(int j=j0;j<=j1;j++){
            double f=amp*exp(-k*sq(j+.5-y));
            float *l=data.data()+j*W;
            for(int i=i0;i<=i1;i++)l[i]+=f*exp(-k*sq(i+.5-x));
        }
    }
};
// Each arc joins two surface anchors. Expanding, sheared strands stand in
// for unresolved plasma paths. Project integrated emissivity, not opaque tubes.
void strand(Projector &buf,unsigned id,double x,double y,double span,double height,double angle,
            double shear,double width,double power,double phase,double bundle){
    double c=cos(angle),s=sin(angle),amp=cos(phase)*.24;
    double phi=phase+.29*noise(id,phase);
    double r1=.5+1.2*rnd(id+10);
    int n=max(12,int(PI*max(span,height)/max(.11,px*distance*.65)));
    double dl=PI*.5*(span+height)/n;
    for(int i=0;i<=n;i++){
        double t=i*PI/n,k=sin(t),f=cos(t);
        double a=phase+t*2.7;
        double braid=bundle*sin(a)*k;
        double u=span*f*(1+.11*k+.092*sin(phase)*sq(k))+shear*k*k+braid+.24*k*noise(4*t,phi);
        u+=.086*height*k*sin(phase+2.6*t);
        double v=height*k*(.19+amp+.11*cos(t*2+phase))+.53*braid;
        double X=x+u*c-v*s,Y=y+u*s+v*c;
        V radial=V{X,Y,sqrt(max(0.,sq(695.7)-X*X-Y*Y))}.unit();
        double h=height*k*(1.-.155*f+.066*sin(3*t+phase))+.73*braid;
        V p=center+radial*(695.71+h);
        double glow=.2+1.4*sq(.5+.5*noise(t*r1*1.36,phase+70.));
        glow*=exp(.51*noise(8*t,id)+.27*noise(27*t,id+111));
        double density=fb(phase*3.+t*2.7,id*.038,5);
        double heated=smooth(.43+.83*noise(phase*4.+cos(t)*3.25,.4*phase)+.43*density);
        glow*=exp(1.33*density+.47*noise(33.*t,phase*9.));
        glow*=(.14+1.42*heated)*(.83+3.1*exp(-h/11.))*(.2+.8*smooth(h/1.3));
        if(span>25){
            glow*=.19+.81*gauss((y+54)/56.);
            glow*=exp(.85*noise(17*t,phase*1.1)+.57*noise(53*t,id*.2)+.55*noise(121*t,.7*id));
            glow*=.218+.735*smooth(h/18.);
            glow*=.175+.98*smooth(.17+.85*noise(phase*2.,t*1.61)+.76*density);
        }
        double w=width*(.62+.77*k);
        buf.emit(p,w,dl*power*glow*width);
    }
}
void bundle(Projector &buf,unsigned id){
    bool small=id>=62;
    unsigned h=340+id*7919;
    auto r=[&](){return rnd(h++);};
    double x=-18.+38*(r()-.5),y=-49+77*(r()-.5);
    double w=31.+65*r(),z=w*(.61+.62*r());
    double a=(r()-.5)*.8,lean=-7.+36*(r()-.5);
    double power=.013+pow(r(),6)*.51;
    if(id<8){w=64+id*3.1;z=85.+4.8*id;a=.19+.033*id;power=.10;x=-16.+id*1.3;y=-27+3.*id;lean=11+4.*id;}
    if(id>=8&&id<=22){
        w=33+2.09*(id-8);z=1.09*w;a=.87+.17*r();
        power=.24+.18*r();x=-42.+(id-8)*.58;y=-84.+(id-8)*2.34;lean=-17;
    }
    if(id>22&&id<=32){
        w=38+2.04*(id-23);z=1.58*w;a=-.84-.18*r();
        power=.42*r();x=73.;y=-31.+2.*id;lean=34;
    }
    if(small){
        x=(r()-.5)*535;y=-395.+510.*r();w=.81+32.*pow(r(),6);z=w*(.38+.96*r());a=PI*r();
        lean=w*.45*(r()-.5);
        power=(.003+.163*pow(r(),4))*(.35+.95*smooth(.28+fb(x*.028,y*.026,4)));
        if(abs(x)<160&&y>-145)power*=1.8;
    }
    if(id>=13200){
        double side=r()>.56?1.:-1.;
        x=-38+side*25.+(r()+r()+r()-1.5)*22.;
        y=-67.+(r()+r()+r()-1.5)*46.;
        w=1.5+17.*pow(r(),2.3);z=w*(.55+1.24*r());
        a=3.14*r();lean=(r()-.5)*w;
        power=(.05+.71*pow(r(),2.6))*(.4+.84*fb(x*.22,y*.27,5));
        power=max(.001,power);
    }
    int count=small?3:32;
    double ph=r()*6.28;
    for(int i=0;i<count;i++){
        double sig=small?.43:1.;
        double sc=.96+.084*r();
        double thick=(.081+.242*sq(r()))*sig;
        double left=(r()-.5)*w*.051,yy=(r()-.5)*z*.11;
        double slope=a+.066*(r()-.5);
        double bright=power*(.14+1.38*sq(r()));
        double shift=ph+.61*r();
        double hashUnit=r();
        strand(buf,h*32+i,x+left,y+yy,w*sc,z*(sc+.025*r()),slope,lean,thick,bright,shift,1.66*sig*hashUnit);
    }
}
vector<V> render(double pitch,double roll,double angle){
    cam.aim({0,-distance,0},0,pitch,roll,angle);
    auto frame=integrate(quiet);
    const int workers=8;
    vector<Projector> banks(workers);
    #pragma omp parallel for schedule(dynamic)
    for(int j=0;j<workers;j++){
        for(unsigned k=j;k<15400;k+=workers)bundle(banks[j],k);
        for(unsigned k=j;k<80000;k+=workers){
            unsigned h=55550000+k*11;
            double x=(rnd(h)-.5)*500,y=-73.+135.*rnd(h+1);
            double z=sqrt(sq(695.7)-sq(x)-sq(y));
            V p{x,y,z},normal=p.unit();
            double len=1.1+9.3*sq(rnd(h+2));
            double br=(.012+.16*sq(rnd(h+3)))*(.24+1.13*smooth(.32+fb(x*.16,y*.087,4)));
            V dir=normal+V{.28*noise(x/9,y/9)+.32*(rnd(h+4)-.5),0,0};
            for(int i=0;i<32;i++)banks[j].emit(center+p+dir*(len*i/32.),.133,br*len/32.*.13*(1.-i/32.));
        }
    }
    for(int i=0;i<W*H;i++){
        double f=frame[i].x;
        for(auto &b:banks)f+=b.data[i];
        frame[i]=white*f;
    }
    return frame;
}
}
