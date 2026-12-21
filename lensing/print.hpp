// Scene-linear PSF, multiscale scatter followed by highlight roll-off.
void printFrame(double ex){
 using fall::Level;
 vector<Level> levels;
 levels.reserve(13);levels.push_back({W,H,std::move(pixels)});
 for(int z=1;levels.back().w>9;z++){
  auto &src=levels.back();
  int w=(src.w+1)/2,h=(src.h+1)/2;
  levels.push_back({w,h,vector<RGB>(w*h)});
  auto &dst=levels.back();
  #pragma omp parallel for
  for(int j=0;j<h;j++)for(int i=0;i<w;i++){
   V c={};
   for(int a=-1;a<=2;a++)for(int b=-1;b<=2;b++){
     double wt=(a==0||a==1?3.:1.)*(b==0||b==1?3.:1.);
     int s=i*2+a,t=j*2+b;
     if(s>=0&&s<src.w&&t>=0&&t<src.h)c=c+src.at(s,t)*wt;
   }
   dst.p[i+w*j]=c*(1./64.);
  }
 }
 for(int z=int(levels.size())-1;z>=2;z--){
  auto &hi=levels[z-1],&lo=levels[z];
  #pragma omp parallel for
  for(int j=0;j<hi.h;j++)for(int i=0;i<hi.w;i++){
   int m=j*hi.w+i;
   hi.p[m]=V(hi.p[m])+lo.sample(.5*i-.25,.5*j-.25)*.885;
  }
 }
 vector<unsigned char> data(3*W*H);
 #pragma omp parallel for
 for(int j=0;j<H;j++)for(int i=0;i<W;i++){
  int k=j*W+i;
  V core=levels[0].p[k],veil=levels[1].sample(.5*i-.25,.5*j-.25);
  V a=(core*.84+veil*V{.043,.028,.017})*V{1.105,1.,.817}*(ex*(1-.28*(sq((i-W*.5)/W)+sq((j-H*.5)/W))));
  double noise=(rnd(k)+rnd(k+W*H)-1)*1.58;
  auto channel=[&](double v){
   double u=v*(.49+.51*(v/(v+.26)));
   double t=u/pow(1+u*u*u,1./3.);
   double s=t<.0031308?12.92*t:1.055*pow(t,1/2.4)-.055;
   return (unsigned char)clamp(s*255+.5+noise,0.,255.);
  };
  data[3*k]=channel(a.x);data[3*k+1]=channel(a.y);data[3*k+2]=channel(a.z);
 }
 pixels=std::move(levels[0].p);
 fwrite(data.data(),1,data.size(),stdout);
}
