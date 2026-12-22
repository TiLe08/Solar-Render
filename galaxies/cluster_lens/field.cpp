// Deflection of a sum of circular dual pseudo-isothermal components.
// Returns reduced deflections in arcseconds at the reference redshift.
#include <cmath>
extern "C" void grid(int w,int h,double ds,double *p,int n,double *ext,
                     double *ax,double *ay){
    #pragma omp parallel for schedule(static)
    for(int j=0;j<h;++j){
        double y=(j-0.5*(h-1))*ds;
        auto u=ax+j*w, v=ay+j*w;
        for(int i=0;i<w;++i){
            double x=(i-0.5*(w-1))*ds;
            u[i]=ext[0]*x+ext[1]*y;
            v[i]=ext[1]*x+ext[2]*y;
        }
        for(int k=0;k<n;++k){
            const auto m=p+5*k;
            double dy=y-m[1], a=m[2], b=m[3], c=m[4];
            #pragma omp simd
            for(int i=0;i<w;++i){
                double dx=(i-0.5*(w-1))*ds-m[0], r2=dx*dx+dy*dy;
                double f=c*(1/(std::sqrt(r2+a*a)+a)-1/(std::sqrt(r2+b*b)+b));
                u[i]+=f*dx;
                v[i]+=f*dy;
            }
        }
    }
}
