// Finite-distance ray tracing on a spherical reference surface with registered
// north-up global DEM and linear reflectance proxy. Distances are kilometers.
#define main surface_engine_main
#include "render.cpp"
#undef main
#include <iostream>

namespace globe {
struct RGB { float r,g,b; };
struct Coordinates { double u,v; };
Coordinates mapPoint(V p) {
    return {.5+atan2(p.y,p.x)/(2*PI), .5-atan2(p.z,hypot(p.x,p.y))/PI};
}
struct Raster {
    int w,h,channels;
    vector<float> data;
    void read(int width,int height,int count) {
        w=width; h=height; channels=count;
        data.resize(size_t(w)*h*count);
        if(fread(data.data(),sizeof(float),data.size(),stdin)!=data.size())exit(2);
    }
    double get(Coordinates uv,int k=0) const {
        double x=uv.u*w-.5, y=clamp(uv.v*h-.5,0.,h-1.);
        int i=floor(x),j=floor(y);
        auto row=[&](int r){
            auto a=&data[r*w*channels+k];
            return mix(a[((i+w)%w)*channels],a[((i+1)%w)*channels],x-i);
        };
        return mix(row(j),row(min(j+1,h-1)),y-j);
    }
};
Raster dem,mapRGB;
double radius,outer,cell;
V obs,light;
double clearance(V p) {
    return p.len()-radius-dem.get(mapPoint(p));
}
// Shadow rays include terrain beyond the terminator. Bound the search by
// the maximum actual elevation and refine camera intercepts by bisection.
double hit(V origin,V d,bool shadow) {
    double b=origin.dot(d);
    double disc=b*b-origin.dot(origin)+outer*outer;
    if(disc<0)return -1;
    double bound=sqrt(disc), end=bound-b;
    double t=max(shadow?.15*cell:0.,-b-bound), previous=t;
    while(t<end) {
        double gap=clearance(origin+d*t);
        if(gap<=0) {
            if(shadow)return t;
            for(int j=0;j<12;j++) {
                double m=.5*(previous+t);
                if(clearance(origin+d*m)>0)previous=m;else t=m;
            }
            return t;
        }
        previous=t;
        t+=max((shadow?.45:.22)*cell, min(.42*gap,3*cell));
    }
    return -1;
}
V shade(V d) {
    double t=hit(obs,d,false);
    if(t<0)return {};
    V p=obs+d*t,n=p.unit();
    if(n.dot(light)<-.18)return {};
    V east=V{-p.y,p.x,0}.unit();
    V north={-n.z*east.y,n.z*east.x,n.x*east.y-n.y*east.x};
    auto slope=[&](V axis) {
        V dx=axis*(cell*.45);
        return (dem.get(mapPoint(p+dx))-dem.get(mapPoint(p-dx)))/(.9*cell);
    };
    V normal=(n-east*slope(east)-north*slope(north)).unit();
    double mu0=normal.dot(light),mu=-normal.dot(d);
    if(mu0<=0 || mu<=0 || hit(p+n*.005,light,true)>=0)return {};
    Coordinates uv=mapPoint(p);
    V color{mapRGB.get(uv,0),mapRGB.get(uv,1),mapRGB.get(uv,2)};
    // Mixed Lambert and Lommel-Seeliger disk response, relative exposure.
    return color*(.30*mu0+.70*mu0/(mu0+mu));
}
int draw() {
    int w=readnum(),side=readnum();
    radius=readnum();
    obs=readv();light=readv();
    V right=readv(),up=readv(),forward=obs.unit()*-1;
    double pitch=readnum();
    int dw=readnum(),cw=readnum();
    if(getchar()!='\n'||dw<2||cw<2||w<1||w>8192||side<1||side>4)return 2;
    dem.read(dw,dw/2,1);mapRGB.read(cw,cw/2,3);
    outer=radius+*max_element(dem.data.begin(),dem.data.end())+.01;
    if(obs.len()<=outer)return 3;
    cell=radius*2*PI/dw;
    vector<RGB> pixels(w*w);
    #pragma omp parallel for schedule(dynamic,2)
    for(int y=0;y<w;y++)for(int x=0;x<w;x++){
        V sum{};
        for(int i=0;i<side;i++)for(int j=0;j<side;j++){
            V ray=forward+right*((x+(i+.5)/side-.5*w)*pitch)
                +up*((.5*w-y-(j+.5)/side)*pitch);
            sum=sum+shade(ray.unit());
        }
        sum=sum*(1./(side*side));
        pixels[y*w+x]={float(sum.x),float(sum.y),float(sum.z)};
    }
    return fwrite(pixels.data(),sizeof(RGB),pixels.size(),stdout)==pixels.size()?0:4;
}
}
int main(){return globe::draw();}
