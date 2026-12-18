#pragma once
// Density and single scattering along actual unobstructed sky rays.
// Adopt a vent relative to the rim from the approximate N/S hotspot offset.
float distribution[400][704];
V ventAxis,ventOrigin;
void prepareVent(double distance=80.,double az=9.,double height=1.23){
 load("plume.bin",distribution);
 double theta=distance/1821.6,bearing=az*rad;
 ventAxis={sin(theta)*sin(bearing),sin(theta)*cos(bearing),cos(theta)};
 ventOrigin=ventAxis*1821.6-V{0.,0.,1821.6-height};
}
double column(double r,double z){
 double i=r*2,j=2*(z+40.);
 if(i>=703||j<0||j>=399)return 0;
 int x=i,y=j;double a=i-x,b=j-y;
 return mix(mix(distribution[y][x],distribution[y][x+1],a),
            mix(distribution[y+1][x],distribution[y+1][x+1],a),b);
}
V dustLight(V d){
 const double ds=.85;
 double optical=0;
 for(double t=1;t<450;t+=ds){
   V p=observer*.001+d*t-ventOrigin;
   double z=p.dot(ventAxis);
   if(z>153.)break;
   V horizontal=p-ventAxis*z;
   double r=horizontal.len();
   double density=column(r,z);
   if(density<.000015)continue;
   V u=horizontal*(1./(3.8+z*.089))+V{7,18,.1};
   double burst=vol(u*1.98+V{0,0,z*.034},4);
   double filaments=vol(u*8.6+V{1,2,z*.064},3);
   double ragged=fb(r*.093,z*.23,4);
   optical+=density*ds*clamp(1+1.52*burst+.81*filaments+.54*ragged,.05,3.8);
 }
 double cosAlpha=d.dot(S);
 double phase=.75*(1+cosAlpha*cosAlpha);
 double I=.48*phase*(1-exp(-optical*.32));
 return V{.39,.64,1.}*I;
}
// Sample the smooth volume independently from the sharp foreground.
struct SkyTable{
 int nx,ny;
 vector<V> img;
 void fill(double limit=.19){
   nx=min(848,W);ny=int(ceil(nx*double(H)/W));img.resize((nx+1)*(ny+1));
   #pragma omp parallel for schedule(dynamic,2)
   for(int j=0;j<=ny;j++)for(int i=0;i<=nx;i++){
     V d=ray(double(i)*W/nx-.5,double(j)*H/ny-.5).unit();
     if(d.z>limit)img[j*(nx+1)+i]=dustLight(d);
   }
 }
 V at(int i,int j)const{
   double u=(i+.5)*nx/W,v=(j+.5)*ny/H;
   int x=u,y=v;u-=x;v-=y;
   auto p=&img[y*(nx+1)+x];
   return mix(mix(p[0],p[1],u),mix(p[nx+1],p[nx+2],u),v);
 }
} halo;
