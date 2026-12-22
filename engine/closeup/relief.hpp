#pragma once
#include <array>
// Regular grids in km. Each cell has two planar facets. A tree of maxima
// can discard a whole patch only when the entire ray segment clears it.
struct Relief {
    int n,levels;
    double step,x0,y0;
    vector<float> z;
    array<vector<float>,16> ub;
    inline double at(int i,int j)const{return z[j*(n+1)+i];}
    template<class Height>
    void build(int depth,double extent,double left,double bottom,Height height){
        levels=depth; n=1<<levels; step=extent/n;x0=left;y0=bottom;
        z.resize((n+1)*(n+1));
        #pragma omp parallel for schedule(dynamic,8)
        for(int j=0;j<=n;j++)for(int i=0;i<=n;i++)
            z[j*(n+1)+i]=height(x0+i*step,y0+j*step);
        ub[0].resize(n*n);
        for(int j=0;j<n;j++)for(int i=0;i<n;i++)
            ub[0][j*n+i]=max(max(at(i,j),at(i+1,j)),max(at(i,j+1),at(i+1,j+1)));
        for(int l=1;l<=levels;l++){
            int m=n>>l;ub[l].resize(m*m);
            for(int j=0;j<m;j++)for(int i=0;i<m;i++){
                auto p=&ub[l-1][4*j*m+2*i];
                ub[l][j*m+i]=max(max(p[0],p[1]),max(p[2*m],p[2*m+1]));
            }
        }
    }
    double get(double x,double y)const{
        double u=clamp((x-x0)/step,0.,n-1.e-7),v=clamp((y-y0)/step,0.,n-1.e-7);
        int i=int(u),j=int(v);u-=i;v-=j;
        return mix(mix(at(i,j),at(i+1,j),u),mix(at(i,j+1),at(i+1,j+1),u),v);
    }
    struct Ray {V o,d;double ix,iy;};
    double visit(const Ray &r,int l,int i,int j,double a,double b)const{
        if(r.o.z+r.d.z*(r.d.z>0?a:b)>ub[l][j*(n>>l)+i]+1.e-7)return -1;
        if(!l){
            double x=r.o.x-i,y=r.o.y-j;
            double f=at(i,j),g=at(i+1,j),h=at(i,j+1),k=at(i+1,j+1);
            double result=-1;
            for(int q=0;q<2;q++){
                double dx=q?k-h:g-f,dy=q?k-g:h-f,den=r.d.z-dx*r.d.x-dy*r.d.y;
                if(abs(den)<1e-14)continue;
                double t=((q?g+h-k:f)+dx*x+dy*y-r.o.z)/den;
                if(t<a-1.e-8||t>b+1.e-8)continue;
                double s=x+y+(r.d.x+r.d.y)*t;
                if((q?s>=1-1.e-7:s<=1+1.e-7)&&(result<0||t<result))result=t;
            }
            return result;
        }
        --l;i*=2;j*=2;
        double tx=(((i+1)<<l)-r.o.x)*r.ix,ty=(((j+1)<<l)-r.o.y)*r.iy;
        auto segment=[&](double t,double u){
            if(t>=u)return -1.;
            double mid=.5*(t+u);
            return visit(r,l,i+(r.o.x+r.d.x*mid>=((i+1)<<l)),j+(r.o.y+r.d.y*mid>=((j+1)<<l)),t,u);
        };
        double s=clamp(min(tx,ty),a,b),t=clamp(max(tx,ty),a,b);
        double h=segment(a,s);if(h>=0)return h;
        h=segment(s,t);return h>=0?h:segment(t,b);
    }
    double hit(V o,V d,double start=.00001,double end=1.e6)const{
        V p{(o.x-x0)/step,(o.y-y0)/step,o.z},v{d.x/step,d.y/step,d.z};
        if(abs(v.x)<1e-16)v.x=1.e-16;
        if(abs(v.y)<1e-16)v.y=1.e-16;
        double ix=1/v.x,iy=1/v.y;
        double a=max({start,min(-p.x*ix,(n-p.x)*ix),min(-p.y*iy,(n-p.y)*iy)});
        double b=min({end,max(-p.x*ix,(n-p.x)*ix),max(-p.y*iy,(n-p.y)*iy)});
        return a<b?visit({p,v,ix,iy},levels,0,0,a,b):-1;
    }
};
