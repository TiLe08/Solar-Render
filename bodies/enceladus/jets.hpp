#pragma once
#include "../../engine/closeup/column.hpp"
namespace jets {
using namespace polar;
// The broad component includes fine particles at greater heights.
// Scale heights are illustrative. This is a steady-state density model.
void curtain(thin::Projector &buf,const vector<float>&depth,int row){
    int count=max(1300,int(W*1.12));
    double step=134./count;
    for(int k=0;k<count;k++){
        double u=-67+(k+.5)*step;
        V p=plane(u,axis(u,row));
        p.z=land.get(p.x,p.y);
        V normal=(p+V{0,0,polar::R}).unit();
        double flux=exp(1.7*fb(u*.082,row*5+14)+.82*fb(u*.34,row*6+43));
        flux*=smooth((67.-abs(u))/6.);
        double burst=pow(sat(.47+.79*fb(u*.29,row*29+42,5)),5.);
        double slope=.094*fb(u*.108,row+7)+.043*noise(u*.52,22+row);
        V tilted=(normal+plane(.056*noise(u*.13,row),slope)).unit();
        double width=.021+.051*smooth(.44+noise(u*.16,row*5));
        for(int n=0;n<3;n++){
            double power=flux*(n==0?.112:n==1?.218:4.7*burst);
            if(power<.001)continue;
            double spread=n==0?.29:n==1?.101:width;
            double len=n==0?48.:n==1?29.:18.+12.*noise(u*.092,row+92);
            V a=n==2?tilted:normal;
            double foot=.105+.062*n;
            double h=.03;
            while(h<230){
                double sigma=h*spread+foot;
                double dh=min(.58*sigma,1.3+.045*h);
                double height=h+.5*dh;
                V q=p+a*height;
                V rel=q+V{0,0,polar::R};
                double off=min(0.,rel.dot(ice::light));
                double clearance=sqrt(max(0.,norm2(rel)-sq(off)))-polar::R;
                double illum=smooth(.5+clearance/(.19+1.6*sigma));
                if(height<1.6 && illum>0. && land.hit(q,ice::light,.001,35.)>0.)
                    illum*=.04+.96*smooth((height-.45)/1.15);
                double parcel=1.+.092*noise(u*.62,height*.145+row*58.)+.041*noise(u*1.03,height*.36);
                double val=step*dh*power*exp(-height/len)*illum*parcel;
                if(val>1e-8)buf.add(q,sigma,val,depth);
                h+=dh;
            }
        }
    }
}
vector<V> render(){
    vector<float> depth(W*H,1.e6);
    vector<V> frame(W*H);
    #pragma omp parallel for schedule(dynamic,2)
    for(int j=0;j<H;j++)for(int i=0;i<W;i++){
        int idx=j*W+i;
        V sum{};
        for(int k=0;k<spp;k++){
            double x=(k+.5)/spp,y=fmod(.5+k*.61803398875,1.);
            if(spp>1){x=fmod(x+rnd(idx),1.);y=fmod(y+rnd(idx^0xcd12a13),1.);}
            V d=cam.ray(i+x,j+y);
            double t=land.hit(cam.eye,d);
            if(t>0){
                sum=sum+polar::ice(d,t,ice::light);
                if(k==spp/2)depth[idx]=t*d.dot(cam.f);
            }
        }
        frame[idx]=sum*(1./spp);
    }
    vector<thin::Projector> planes(4);
    #pragma omp parallel for
    for(int row=0;row<4;row++)curtain(planes[row],depth,row);
    #pragma omp parallel for
    for(int j=0;j<H;j++)for(int i=0;i<W;i++){
        int idx=j*W+i;
        double column=0;
        for(auto &b:planes)column+=b.get(i,j);
        double mu=cam.ray(i+.5,j+.5).dot(ice::light),g=.69;
        double phase=(1.-g*g)/pow(1.+g*g-2*g*mu,1.5);
        frame[idx]=frame[idx]+V{.83,.924,1.}*(.0046*phase*column);
    }
    return frame;
}
}
