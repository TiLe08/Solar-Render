#pragma once
namespace limb {
constexpr double radius=2575., distance=36000., top=3320.;
constexpr int nz=4000,nb=3300,na=512;
vector<float> columns;
vector<V> radiance;
V solar;
double density(double h){
    if(h<0)return 5.;
    return exp((315.-h)/48.)/944.*(1+.12*gauss((h-354)/5)+.28*gauss((h-403)/8))
         +.000071*gauss((h-494.)/12.);
}
// Optical depth between a point and free space along a chord, integrating
// from the source side. Impact and axial coordinates use km.
void paths(){
    columns.resize((nz+1)*(nz+1));
    #pragma omp parallel for schedule(dynamic,8)
    for(int i=0;i<=nz;i++){
        double r=top*i/nz,depth=0,ds=2*top/nz;
        for(int j=nz;j>=0;j--){
            double z=ds*(j+.5)-top;
            depth+=ds*density(hypot(r,z)-radius);
            columns[(nz+1)*i+j]=min(depth,100.);
        }
    }
}
double column(double r,double z){
    double x=clamp(r*nz/top,0.,nz-.00001),y=clamp((z/top+1)*.5*nz,0.,nz-.00001);
    int i=x,j=y;const float *a=&columns[i*(nz+1)+j];
    return mix(mix(a[0],a[1],y-j),mix(a[nz+1],a[nz+2],y-j),x-i);
}
V scatter(double impact,double phi){
    double alpha=asin(impact/distance),ss=sin(alpha),cs=cos(alpha);
    V d{ss*sin(phi),cs,ss*cos(phi)};
    V tangent=cam.eye+d*(distance*cs);
    double half=sqrt(max(0.,top*top-impact*impact));
    double lead=impact<radius?sqrt(radius*radius-impact*impact):-half;
    double step=(half-lead)/250.,tau=0;
    double ca=d.dot(solar);
    auto hg=[&](double g){return (1.-g*g)/pow(1+g*g-2*g*ca,1.5);};
    double phase=.0088*(.92*hg(.87)+.08*hg(.978));
    V sum{};
    for(int i=0;i<250;i++){
        V q=tangent-d*(half-step*(i+.5));
        double h=q.len()-radius;
        double dt=step*density(h);
        double z=q.dot(solar),r=sqrt(max(0.,norm2(q)-z*z));
        double k=tau+.5*dt+column(r,z);
        double high=smooth((h-357)/125);
        V al=mix({1.0,.62,.284},{.58,.85,1.2},high);
        V trans{exp(-k*.64),exp(-k),exp(-k*1.52)};
        sum=sum+al*trans*(dt*phase);
        // Approximate diffuse contribution below the single-scattering peak.
        sum=sum+V{.047,.018,.006}*(dt*exp(-k*.255));
        tau+=dt;
        if(tau>26)break;
    }
    return sum;
}
V pixel(V d){
    double impact=hypot(d.x,d.z)*distance;
    if(impact>=top)return {};
    double x=impact*nb/top,y=acos(clamp(d.z*distance/max(impact,1.e-10),-1.,1.))*na/PI;
    int i=min(nb-1,int(x)),j=min(na-1,int(y));
    auto p=&radiance[i*(na+1)+j];
    V c=mix(mix(p[0],p[1],y-j),mix(p[na+1],p[na+2],y-j),x-i);
    double a=acos(clamp(d.dot(solar),-1.,1.));
    if(a<.000489){
        double k=column(impact,-top);
        double mu=sqrt(max(0.,1-sq(a/.000489)));
        c=c+V{exp(-k*.64),exp(-k),exp(-k*1.52)}*(1.9e5*(.43+.57*mu));
    }
    return c;
}
vector<V> render(double pitch,double roll,double angle){
    cam.aim({0,-distance,0},0,pitch,roll,angle);
    double a=asin((radius+323.)/distance);
    solar={0,cos(a),sin(a)};
    paths();
    radiance.resize((nb+1)*(na+1));
    #pragma omp parallel for schedule(dynamic,2)
    for(int i=0;i<=nb;i++)for(int j=0;j<=na;j++){
        radiance[i*(na+1)+j]=scatter(i*top/nb,j*PI/na);
    }
    return integrate(limb::pixel);
}
}
