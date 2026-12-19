// Scene-linear veiling glare pyramid and Solar Render's Hadean shoulder.
struct Level{
 int w,h;
 vector<RGB> p;
 V at(int i,int j)const{return p[clamp(i,0,w-1)+clamp(j,0,h-1)*w];}
 V sample(double x,double y)const{
  int i=floor(x),j=floor(y);
  return mix(mix(at(i,j),at(i+1,j),x-i),mix(at(i,j+1),at(i+1,j+1),x-i),y-j);
 }
};
void develop(double e){
 vector<Level> levels;
 vector<unsigned char> data(3*W*H);
 int count=clamp(int(log2(W/12.)),5,9);
 levels.reserve(count+1);levels.push_back({W,H,std::move(pixels)});
 for(int z=1;z<=count;z++){
  auto &src=levels[z-1];
  int w=(src.w+1)/2,h=(src.h+1)/2;
  levels.push_back({w,h,vector<RGB>(w*h)});
  auto &cur=levels[z];
  #pragma omp parallel for
  for(int j=0;j<h;j++)for(int i=0;i<w;i++){
   V c={};
   for(int a=-1;a<=2;a++)for(int b=-1;b<=2;b++){
     double wt=(a==0||a==1?3.:1.)*(b==0||b==1?3.:1.);
     V v=src.at(i*2+a,j*2+b);
     if(z==1)v=v*(1/(1+.003*(v.x+v.y+v.z)));
     c=c+v*wt;
   }
   cur.p[i+w*j]=c*(1./64.);
  }
 }
 for(int z=count;z>=2;z--){
  auto &hi=levels[z-1],&lo=levels[z];
  #pragma omp parallel for
  for(int j=0;j<hi.h;j++)for(int i=0;i<hi.w;i++){
   int m=j*hi.w+i;
   hi.p[m]=V(hi.p[m])+lo.sample(.5*i-.25,.5*j-.25)*.73;
  }
 }
 #pragma omp parallel for
 for(int j=0;j<H;j++)for(int i=0;i<W;i++){
  int k=j*W+i;
  V a=(V(levels[0].p[k])+levels[1].sample(.5*i-.25,.5*j-.25)*.036)
       *(e*(1-.28*(sq((i-W*.5)/W)+sq((j-H*.5)/W))));
  double shoulder=pow(1+max(a.x,max(a.y,a.z)),.48);
  double noise=(rnd(k)+rnd(k+W*H)-1)*1.28;
  auto developChannel=[&](double v){
   double t=v/(pow(1+v,.52)*shoulder);
   double s=t<.0031308?12.92*t:1.055*pow(t,1/2.4)-.055;
   return (unsigned char)clamp(s*255+.5+noise,0.,255.);
  };
  data[3*k]=developChannel(a.x);data[3*k+1]=developChannel(a.y);data[3*k+2]=developChannel(a.z);
 }
 pixels=std::move(levels[0].p);
 fwrite(data.data(),1,data.size(),stdout);
}
