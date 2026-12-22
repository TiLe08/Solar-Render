#pragma once
// Each filament follows a vertical cross section. Free flight steps are
// ballistic. On contact remove inward motion, dissipate kinetic energy and
// let the stream separate when the wall recedes. No bulk viscosity solver.
struct Filament {
 struct State {double y,age;};
 static constexpr int steps=340;
 State samples[steps+1];
 double x,z0;
 void integrate(double start, Run k){
   x=start;z0=crest(x);
   double y=edge(x)-.54,vy=-k.speed*(1+.18*fb(x/29.,5.,4)+.065*fb(x/8.,3.,3));
   double vz=0,age=0;
   samples[0]={y,0};
   for(int i=1;i<=steps;i++){
     double s=i/double(steps),z=z0*(1-s*s),dz=z0*(2*i-1)/sq(double(steps));
     double dt=2*dz/(sqrt(vz*vz+2*grav*dz)-vz);
     vz-=grav*dt;
     double limit=face(x,z)-.54;
     double y1=y+vy*dt;
     if(y1>limit){
       double m=clamp((face(x,z+3)-face(x,z-3))/6.,0.,2.);
       double incoming=vy-m*vz;
       if(incoming>0){
          double loss=1.04*incoming/(1+m*m);
          vy-=loss;vz+=loss*m;
       }
       vz=min(-.3,vz);
       y1=limit;
     }
     age+=dt;
     y=y1;samples[i]={y,age};
   }
 }
 V at(double s,double &age) const{
   double u=sat(s)*steps;int i=min(steps-1,int(u));u-=i;
   age=mix(samples[i].age,samples[i+1].age,u);
   double y=mix(samples[i].y,samples[i+1].y,u);
   return {x,y,z0*(1.-s*s)};
 }
};
struct Cascade {
 vector<Filament> strands;
 void prepare(Run k){
   int n=int(9*k.halfWidth)+1;strands.resize(n);
   #pragma omp parallel for schedule(dynamic,8)
   for(int i=0;i<n;i++)strands[i].integrate(k.x+k.halfWidth*(2.*i/(n-1)-1),k);
 }
 const Filament &at(double x,Run k)const{
   int i=int(.5+(strands.size()-1)*.5*(1+(x-k.x)/k.halfWidth));
   return strands[clamp(i,0,int(strands.size()-1))];
 }
};
Cascade cascades[4];
int chute(Run k){
 for(int i=0;i<4;i++)if(k.x==feeds[i].x)return i;
 return 0;
}
