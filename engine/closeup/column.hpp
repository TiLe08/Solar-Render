#pragma once
// Project an optically thin column of Gaussian volume elements. Use successively
// coarser screens for wide kernels to keep work bounded at high resolution.
namespace thin {
struct Layer {
    int w,h,s;
    vector<float> data;
    explicit Layer(int stride):w((W+stride-1)/stride),h((H+stride-1)/stride),s(stride),data(w*h,0){}
    double value(int i,int j)const{
        if(s==1)return data[j*w+i];
        double x=clamp((i+.5)/s-.5,0.,w-1.00001);
        double y=clamp((j+.5)/s-.5,0.,h-1.00001);
        int a=x,b=y;auto p=&data[b*w+a];
        return mix(mix(p[0],p[1],x-a),mix(p[w],p[w+1],x-a),y-b);
    }
};
struct Projector {
    vector<Layer> layers;
    Projector(){
        for(int s=1;s<=256&&s*3<H;s*=2)layers.emplace_back(s);
    }
    void add(V p,double radius,double mass,const vector<float>&depth){
        V delta=p-cam.eye;
        double z=delta.dot(cam.f);
        if(z<=0)return;
        double scale=1./(z*px);
        double u=W*.5+scale*delta.dot(cam.right),v=H*.5-scale*delta.dot(cam.up);
        double sigma=sqrt(.39+sq(radius*scale));
        if(u<-4*sigma||u>W+4*sigma||v<-4*sigma||v>H+4*sigma)return;
        int k=0;
        while(k+1<int(layers.size())&&sigma>4*layers[k].s)k++;
        auto &l=layers[k];
        double x=u/l.s,y=v/l.s,s2=sq(sigma/l.s);
        double q=.5/s2,extent=3.45*sqrt(s2);
        double amount=mass*sq(scale/l.s)/(2*PI*s2);
        int x0=max(0,int(x-extent)),x1=min(l.w-1,int(x+extent));
        int y0=max(0,int(y-extent)),y1=min(l.h-1,int(y+extent));
        if(x1<x0||y1<y0)return;
        double wx[64];
        if(x1-x0>=64)throw runtime_error("Column outside sampling limits");
        for(int i=x0;i<=x1;i++)wx[i-x0]=exp(-q*sq(i+.5-x));
        for(int j=y0;j<=y1;j++){
            double strength=amount*exp(-q*sq(j+.5-y));
            int row=W*min(H-1,j*l.s+l.s/2);
            for(int i=x0;i<=x1;i++){
                double distance=depth[row+min(W-1,i*l.s+l.s/2)]-z;
                if(distance<-3*radius)continue;
                double opacity=distance>3*radius?1.:.5+.5*erf(distance/(1.414214*radius));
                l.data[j*l.w+i]+=strength*wx[i-x0]*opacity;
            }
        }
    }
    double get(int i,int j)const{
        double result=0;
        for(auto& l:layers)result+=l.value(i,j);
        return result;
    }
};
}
