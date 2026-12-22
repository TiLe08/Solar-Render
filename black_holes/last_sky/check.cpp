#define TEST_GEOMETRY
#include "infall.cpp"
int main(int argc,char **argv){
 using namespace fall;
 W=4096;
 for(int i=1;i<argc;i++){
  double r=atof(argv[i]);
  mapping(r,212);
  auto radius=[](double phi){
   double lo=crit,hi=PI;
   for(int k=0;k<50;k++){
    double m=(hi+lo)/2;
    if(bend(m)<phi)hi=m;else lo=m;
   }
   return .5*(lo+hi)/rad;
  };
  printf("%.12f %.12f %.12f %.12f\n",r,crit/rad,radius(PI),radius(2*PI));
 }
}
