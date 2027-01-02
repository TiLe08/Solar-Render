// Procedural volcanic highlands. Coordinates in metres, +y axisView, +z up.
// Three nested height grids, secondary rays for terrain shadows and water,
// participating media for a drifting geyser and the clouds. Linear RGB.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <vector>
using namespace std;
struct V {
    double x,y,z;
    V operator+(V a) const{return {x+a.x,y+a.y,z+a.z};}
    V operator-(V a) const{return {x-a.x,y-a.y,z-a.z};}
    V operator*(V a) const{return {x*a.x,y*a.y,z*a.z};}
    V operator*(double k) const{return {x*k,y*k,z*k};}
    double dot(V a) const{return x*a.x+y*a.y+z*a.z;}
    V unit() const{return *this*(1/sqrt(dot(*this)));}
};
double sat(double a){return clamp(a,0.,1.);}
double sq(double x){return x*x;}
double smooth(double t){t=sat(t);return t*t*(3-2*t);}
double ramp(double a,double b,double x){return smooth((x-a)/(b-a));}
template<class T>T mix(T a,T b,double f){return a*(1-f)+b*f;}
uint32_t hash32(uint32_t x){
    x^=x>>16;x*=0x7feb352d;x^=x>>15;x*=0x846ca68b;return x^(x>>16);
}
double random01(uint32_t x){return hash32(x)*2.3283064365386963e-10;}
double noise(double x,double y){
    int i=floor(x),j=floor(y);
    double u=smooth(x-i),v=smooth(y-j);
    uint32_t a=uint32_t(i)+uint32_t(j)*198491317u;
    return mix(mix(random01(a),random01(a+1),u),mix(random01(a+198491317u),random01(a+198491318u),u),v)*2-1;
}
double fb(double x,double y,int count=6,double gain=.51){
    double a=.55,h=0;
    for(int k=0;k<count;k++){
        h+=noise(x,y)*a;
        double t=1.69*x-1.21*y+7.86;y=1.21*x+1.69*y+15.2;x=t;a*=gain;
    }
    return h;
}
int scene,W,H,aa;
double fov,pitch,cover,mist,snow,shift,pixel;
V sun,beam,diffuse,table[96][65];
vector<float> polar;
bool night(){return scene==3;}
double river(double y){
    if(scene==4)return -9+9*sin(y*.039-.45)+12*sin(y*.018)+.06*y;
    return -40+min(285.,55+.19*max(0.,y))*sin(.005*y+.2)+.052*y+30*sin(.017*y);
}
double form(double x,double y,double cell){
    double d=hypot(x,y),u=x+shift,v=y+shift*2;
    double m=fb(u/1100,v/1100,7,.48),a=fb(u/150,v/150,6),b=fb(u/26,v/26,5);
    double w=x+170*sin(y/705+.7*scene)+90*m;
    double valley=abs(w)/(1+.00007*d);
    double ridge=1-abs(fb(u/950+.52*m,v/950,7,.49));
    double mountains=max(.14,.28+.60*m+.065*a+.34*ridge);
    double side=ramp(320,1700,valley);
    double back=ramp(1700,4200,y+390*m);
    double z=max(side,back*.77)*(mountains*min(1050.,d*.32));
    if(scene==0){
        double cliff=abs(x+435+110*sin(y/230)+48*a+28*b);
        double rim=1-ramp(105,265,cliff);
        double knolls=138+56*fb(u/300,v/300)+70*a;
        z+=ramp(180,720,d)*(rim*knolls+45+50*m+23*a);
        // Fractured lava plugs above the escarpment.
        for(int i=0;i<5;i++){
            double r=hypot((x+247+26*i+7*b+13*a)*1.4,y-675-74*i);
            z+=(121-17*i)*ramp(73,24,r)+43*ramp(155,35,r);
        }
        double local=104- .51*y+.14*x+.0005*x*x+25*a+4*b;
        z+=max(0.,local)*ramp(580,170,d);
        double dist=abs(x-river(y)+9*b);
        z=mix(-4+2*b,z+5+6*b,ramp(9,43+.047*y,dist+100*ramp(230,40,d)));
    }else if(scene==1){
        z*=.55;
        z+=max(0.,d-240)*.023*(1+1.3*m+.5*a)+2+1.75*a+.87*b+3.1*ramp(24,0,d);
        z=mix(z,-1.7+.35*b,ramp(52,37,hypot(x+6,(y-63)*1.36)+10*b));
        z+=3.8*ramp(11,2,hypot(x+19,y-121));
    }else if(scene==2){
        z+=min(550.,d*.22)*ramp(130,1000,valley+65*a+30*b)*(.68+.55*m+.16*a);
        z+=-15+37*a+14*b+max(0.,y-1150)*.10;
        z+=max(0.,58-y*.43+x*.35)*ramp(270,60,d);
        // Tongue of ice at the head of the valley.
        if(y>740)z=max(z,(y-785+75*a+45*b)*.19+8*fb(x/16,y/58,4));
    }else if(scene==5){
        z*=.82;
        z+=104+37*a+6*b+85*m+46*sin(.004*x+.006*y);
        z=mix(156-.11*y+.35*b,z,ramp(7,130,d));
    }else if(scene==3){
        z=z*.76-28+35*a+6*b+max(0.,68-.93*y-1.4*x)*ramp(200,40,d);
    }else{
        double dist=abs(x-river(y)+1.2*b);
        z+=mix(-1.9,1.3+dist*.17+2.6*b+5*a,ramp(6,14,dist));
        z+=ramp(32,160,dist)*(28+52*a+15*b);
        z+=3.8*ramp(17,2,d)+(3.35+.47*fb(x*1.6,y*1.6))*ramp(4.3,1.15,hypot((x-4)*.75,y-15)+.37*fb(x,y))+(3.4+.65*b)*ramp(3.1,.6,hypot(x+6,y-23));
    }
    if(cell<3)z+=.58*fb(u/5,v/5,5)+.18*fb(u/1.6,v/1.6,4);
    if(cell<.5)z+=.05*fb(u/.48,v/.48,3);
    return z;
}
const int N=1536;
struct Grid{
    double step;
    vector<float> heights;
    void bake(double s){
        step=s;heights.resize(N*N);
        #pragma omp parallel for schedule(dynamic,8)
        for(int j=0;j<N;j++)for(int i=0;i<N;i++)
            heights[j*N+i]=form((i-N/2)*s,(j-N/2)*s,s);
    }
    double get(double x,double y)const{
        double u=x/step+N/2,v=y/step+N/2;
        int i=clamp(int(u),0,N-2),j=clamp(int(v),0,N-2);
        auto p=&heights[j*N+i];
        return mix(mix(double(p[0]),double(p[1]),sat(u-i)),mix(double(p[N]),double(p[N+1]),sat(u-i)),sat(v-j));
    }
} grids[3];
double terrain(double x,double y){
    double d=max(abs(x),abs(y));
    if(d<70)return mix(grids[0].get(x,y),grids[1].get(x,y),ramp(54,70,d));
    if(d<880)return mix(grids[1].get(x,y),grids[2].get(x,y),ramp(680,880,d));
    return grids[2].get(x,y);
}
V normal(V p,double e){
    return V{terrain(p.x-e,p.y)-terrain(p.x+e,p.y),terrain(p.x,p.y-e)-terrain(p.x,p.y+e),2*e}.unit();
}
double light(V p){
    double shadow=1;
    for(double t=.32;t<3800;t=t*1.22+.26){
        V q=p+sun*t;
        double dz=q.z-terrain(q.x,q.y);
        shadow=min(shadow,sat(.55+dz*14/t));
        if(shadow<.01)return 0;
    }
    return shadow;
}
double trace(V o,V d,double limit){
    double t=.1,prev=0;
    while(t<limit){
        V p=o+d*t;
        double gap=p.z-terrain(p.x,p.y);
        if(gap<=0){
            for(int i=0;i<9;i++){
                double mid=(prev+t)*.5;
                V q=o+d*mid;
                if(q.z>terrain(q.x,q.y))prev=mid;else t=mid;
            }
            return t;
        }
        prev=t;
        t+=max(.052+t*.00053,min(gap*.54,.64+t*.022));
    }
    return limit;
}
V clearSky(V d){
    if(night())return mix(V{.028,.051,.098},V{.0015,.004,.015},ramp(0,.52,d.z));
    double a=sqrt(sat(d.z))*95,b=(1+d.dot(sun))*32;
    int i=min(94,int(a)),j=clamp(int(b),0,63);
    return mix(mix(table[i][j],table[i][j+1],b-j),mix(table[i+1][j],table[i+1][j+1],b-j),a-i);
}
// Trilinear value noise with independent horizontal slices.
double vapor(double x,double y,double z){
    double t=floor(z);
    return mix(noise(x+173*t,y-283*t),noise(x+173*(t+1),y-283*(t+1)),smooth(z-t));
}
double billows(double x,double y,double z){
    double sum=0,a=.56;
    for(int i=0;i<6;i++){
        sum+=a*vapor(x,y,z);
        double u=1.75*x+1.09*y;
        y=1.75*y-1.09*x;x=u;z=z*2.08+4.3;a*=.59;
    }
    return sum;
}
double cloud(double x,double y,double h){
    double n=billows(x*.91+h*.14,y*.94,h*.84+8.1);
    return sat(3.9*(n+cover-.375-.47*sq(h-.52)*4));
}
V sky(V d,uint32_t key,bool quick=false){
    double c=sat(d.dot(sun));
    V rgb=clearSky(d);
    if(night())return rgb;
    rgb=rgb+beam*(.004/(1.004-c)+ramp(.999982,.999993,c)*300);
    if(d.z<.002)return rgb;
    double cirrus=fb(d.x*3/(d.z+.1)+shift,d.y*9/(d.z+.1),5,.61);
    rgb=rgb+beam*(.09*sat(cirrus+.14)*ramp(.02,.18,d.z));
    double k=1,mu=d.z+.045,step=quick?.20:.045;
    V total{};
    for(double h=random01(key)*step;h<1&&k>.008;h+=step){
        double s=(1.3+.37*h)/mu;
        double x=d.x*s+shift,y=d.y*s;
        double a=cloud(x,y,h);
        if(a<=0)continue;
        double shade=exp(-2.2*cloud(x+sun.x*.17,y+sun.y*.17,h+sun.z*.27)-1.4*cloud(x+sun.x*.46,y+sun.y*.46,h+sun.z*.76));
        double alpha=1-exp(-a*step*4/mu);
        V lit=diffuse*(.49+.75*h+.28*shade)+beam*((.51+.12/(1.04-c))*shade);
        total=total+lit*(k*alpha);k*=1-alpha;
    }
    return mix(rgb,total+rgb*k,ramp(.005,.15,d.z));
}
double lichen(double x,double y){return fb(x*.38,y*.38,5,.65);}
V albedo(V p,V n,double t){
    double u=p.x+shift,v=p.y;
    double b=fb(u*.056,v*.056,5,.64);
    double f=lichen(u,v),fine=fb(u*5,v*5,4,.58);
    double rough=fb(u*.008,v*.008,4);
    double red=sat(.49+rough*.6+b*.42+f*.42+fine*.29);
    V grass=mix(V{.078,.0039,.013},V{.415,.017,.024},red);
    V moss=mix(V{.22,.013,.024},V{.51,.055,.03},sat(.5+f*.6+b*.55));
    grass=mix(grass,moss,ramp(.28,.65,f+.32*b+.14*fine));
    double bands=sin(p.z*1.35+.3*b+u*.14)+sin(p.z*.26+u*.032);
    V rock=V{.059,.052,.059}*(.77+.22*bands+.45*b+.25*f);
    double veg=ramp(.45,.81,n.z+.21*b+.11*f)*ramp(.05,1.6,p.z+.53*b);
    if(scene==1&&p.z<1.6)rock=V{.32,.22,.14}*(.8+.36*b+.23*f);
    V land=mix(rock,grass,veg);
    double ice=ramp(snow-70,snow+60,p.z+140*rough+70*b+130*(n.z-.7));
    if(scene==2)ice=max(ice,ramp(750,860,p.y)*ramp(420,215,abs(p.x+65+45*b)));
    V frost=mix(V{.21,.48,.56},V{.94,.97,.99},sat(.58+b+.23*f));
    return mix(land,frost,ice)*max(.23,.94+.17*f+.22*fine+.19*noise(u*31,v*31));
}
V shade(V p,double t,bool quick=false){
    double e=max(.096,t*pixel*.59);
    V n=normal(p,e);
    V bump=V{noise(p.x*.92,p.y*.94),noise(p.x*.93+10,p.y*.94),0};
    V m=(n+bump*.28).unit();
    double shadow=quick?1:light(p+V{0,0,.085});
    double nd=sat(m.dot(sun));
    double weather=ramp(-.55,.47,fb(p.x*.0025+shift,p.y*.0025,4));
    double ao=1;
    for(double r:{1.,6.,36.,180.}){
        double rim=max({terrain(p.x+r,p.y),terrain(p.x-r,p.y),terrain(p.x,p.y+r),terrain(p.x,p.y-r)});
        ao*=1-.29*sat((rim-p.z)/r-.04);
    }
    return albedo(p,n,t)*(diffuse*((.42+.58*n.z)*ao)+beam*(nd*shadow*(.32+.68*weather)));
}
V air(V color,double t,V d){
    double k=exp(-t*mist*.001);
    return mix(clearSky(d)*.87+diffuse*.13,color,k);
}
V axisView,rightward{1,0,0},up,eye;
V water(V p,V d,double t,uint32_t key){
    double k=scene==4?1.54:scene==1?.30:scene==0?.58:.32;
    k/=1+t*.002;
    double x=p.x,y=p.y;
    double a=fb(x*.35,y*1.27,5),b=fb(x*.73+11,y*2.2,5);
    V n=V{.085*a*k,.125*b*k,1}.unit();
    V r=d-n*(2*n.dot(d));r.z=max(.001,r.z);
    double range=trace(p+V{0,0,.04},r,8000);
    V reflect=range<8000?air(shade(p+r*range,t+range,true),range,r):sky(r,key,true);
    if(night()&&range>=8000){
        double scale=pixel*r.dot(axisView);
        if(scale>0){
            int i=clamp(int(W*.5+r.x/scale),0,W-1),j=clamp(int(H*.5-up.dot(r)/scale),0,H-1);
            auto g=polar.data()+3*(j*W+i);
            reflect=reflect+V{g[0],g[1],g[2]}*.82;
        }
    }
    double bottom=terrain(x,y);
    V base=scene==1?V{.027,.32,.335}:V{.014,.097,.113};
    double glint=pow(sat(r.dot(sun)),scene==4?110:950);
    V fill=diffuse+beam*(.44*light(p));
    V result=mix(base*fill,reflect,.047+.89*pow(1-sat(-n.dot(d)),4.4))+beam*(glint*3.1);
    if(scene==4||scene==0){
        double rapids=fb(x*1.7,y*.71,6,.63)+.35*fb(x*6,y*2,4)+.48*fb(x*.17,y*.09);
        double foam=ramp(scene==0?.59:.24,scene==0?1.:.75,rapids+.54*exp(bottom*2));
        result=mix(result,fill*.94,foam);
    }
    return result;
}
V steam(V color,V o,V d,double t,uint32_t key){
    if(d.y<=0)return color;
    V sum{};
    double k=1;
    for(double s=(88+random01(key)*.75)/d.y;s<min(t,155/d.y)&&k>.008;s+=.65){
        V p=o+d*s;
        double h=p.z-2.2;
        if(h<0||h>62)continue;
        double x=p.x+19-.006*h*h,y=p.y-121;
        double w=1.04+.0041*h*h;
        if(abs(x)>w*3+27||abs(y)>w*3+27)continue;
        double billow=billows(x*.25,y*.23,h*.22);
        double plume=exp(-(sq(x+w*billow*.62)+sq(y))/(w*w))*(1-ramp(24,56,h+11*billow));
        double spray=exp(-(sq(x-.15*h)+sq(y))*.009-h*.45);
        double rho=max(0.,plume*(1.22+billow*4.4)+.13*spray*(1+billow));
        double alpha=1-exp(-rho*.28);
        sum=sum+(diffuse*(1.1+.2*billow)+beam*(1.4+.68*billow-.39*rho))*(k*alpha);
        k*=1-alpha;
    }
    return sum+color*k;
}
vector<V> frame;
vector<double> depth;
// Project clumps of individual wind-leaning blades, testing visibility against
// the terrain and earlier blades. Fixed world-space seed for repeatability.
void meadow(){
    for(uint32_t i=0;i<87000;i++){
        uint32_t key=i*317u;
        double y=.6+24*sq(random01(key)),x=(random01(key+1)-.5)*(y*pixel*W+3);
        double z=terrain(x,y);
        if(z<.52||normal({x,y,z},.2).z<.72)continue;
        V p{x,y,z};
        double height=.29+.21*fb(x*.51,y*.51)+.17*random01(key+2);
        V color=shade(p,y);
        for(int j=0;j<9;j++){
            uint32_t h=key+4+j*9;
            double X=x+.15*(random01(h)-.5),Y=y+.15*(random01(h+1)-.5);
            V start{X,Y,terrain(X,Y)-.024};
            double bend=random01(h+2)-.18+.31*fb(x/2,y/2,3);
            double length=height*(.35+.76*random01(h+3));
            V tint=color*(.52+1.15*random01(h+4))+beam*V{.11,.007,.002}*random01(h+5);
            bool seedhead=random01(h+7)<.037;
            if(seedhead)length*=1.46;
            int steps=clamp(int(1.7*length/(y*pixel)),3,190);
            for(int s=0;s<=steps;s++){
                double a=double(s)/steps;
                V q=start+V{bend*a,.32*(random01(h+6)-.5),1-.32*abs(bend)*a}*(a*length)-eye;
                double f=q.dot(axisView);
                if(f<.1)continue;
                double u=.5*W+q.x/(f*pixel),v=.5*H-up.dot(q)/(f*pixel);
                int ix=int(u),iy=int(v);
                if(ix<0||ix>=W||iy<0||iy>=H)continue;
                int id=iy*W+ix;
                double t=sqrt(q.dot(q));
                if(t>depth[id]+.003)continue;
                depth[id]=t;
                double weight=sat(.012*(1-a*.93)/(pixel*t));
                V blade=tint*(.24+1.04*a);
                if(seedhead&&a>.84){
                    blade=blade+(beam+diffuse)*V{.44,.102,.017};
                    weight=sat(weight*2.7);
                }
                frame[id]=mix(frame[id],blade,weight);
            }
        }
    }
}
int main(int argc,char **argv){
    if(argc!=3)return 2;
    double az,el,eyeHeight;
    cin>>scene>>W>>H>>aa>>fov>>pitch>>eyeHeight>>az>>el>>cover>>mist>>snow>>shift;
    auto read=[](V &v){cin>>v.x>>v.y>>v.z;};
    read(beam);read(diffuse);
    for(auto &row:table)for(auto &v:row)read(v);
    if(!cin)return 3;
    if(night()){
        polar.resize(size_t(W)*H*3);auto f=fopen(argv[1],"rb");
        if(!f||fread(polar.data(),4,polar.size(),f)!=polar.size())return 4;
        fclose(f);
    }
    az*=M_PI/180;el*=M_PI/180;pitch*=M_PI/180;
    sun={sin(az)*cos(el),cos(az)*cos(el),sin(el)};
    pixel=2*tan(fov*M_PI/360)/W;
    axisView={0,cos(pitch),sin(pitch)};up={0,-sin(pitch),cos(pitch)};
    grids[0].bake(.1);grids[1].bake(1.2);grids[2].bake(12);
    eye={0,0,max(0.,terrain(0,0))+eyeHeight};

    frame.resize(W*H);depth.resize(W*H);
    #pragma omp parallel for schedule(dynamic,2)
    for(int j=0;j<H;j++)for(int i=0;i<W;i++){
        int id=j*W+i;
        V sum{};
        for(int sample=0;sample<aa;sample++){
            uint32_t key=hash32(id*27u+sample);
            double u=(sample+random01(key))/aa,v=fmod(sample*.618034+random01(id)*.6+.2,1.);
            V d=(axisView+rightward*((i+u-.5*W)*pixel)+up*((.5*H-j-v)*pixel)).unit();
            double boundary=d.z<0?min(8700.,-eye.z/d.z):8700.;
            double t=trace(eye,d,boundary);
            V p=eye+d*t,color;
            if(t<boundary)color=air(shade(p,t),t,d);
            else if(t<8700)color=air(water(p,d,t,key),t,d);
            else{
                color=sky(d,key);
                if(night()){
                    auto s=polar.data()+3*id;
                    color=color+V{s[0],s[1],s[2]};
                }
            }
            if(scene==1)color=steam(color,eye,d,t,key);
            sum=sum+color;
            if(!sample)depth[id]=t;
        }
        frame[id]=sum*(1./aa);
    }
    meadow();
    auto f=fopen(argv[2],"wb");
    return !f||fwrite(frame.data(),sizeof(V),frame.size(),f)!=frame.size()||fclose(f);
}
