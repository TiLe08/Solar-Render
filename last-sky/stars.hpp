struct Star{float b,x,y,flux,T;};
vector<Star> stars;
void catalog(){
 mt19937 gen(19037);
 auto U=[&](){return gen()*(1./4294967296.);};
 for(int i=0;i<2200000;i++){
  double a=U()*PI*2,b=acos(2*U()-1);
  V d=sample(b,a);
  double dens=sat(.055+2.35*d.x+3.1*d.y+.74*d.z);
  if(U()>dens)continue;
  double f=.0032*pow(U()+.000003,-1.155);
  double t=U()<.14?8200+12300*U():2270+4200*sq(U());
  if(i<11000)f*=14;
  stars.push_back({float(b),float(cos(a)),float(sin(a)),float(f/sin(b)),float(t)});
 }
 sort(stars.begin(),stars.end(),[](auto &a,auto &b){return a.b<b.b;});
 fprintf(stderr,"%zu stars\n",stars.size());
}
void point(double x,double y,V C,double energy,double sigma){
 int ex=ceil(sigma*3.1),i0=int(x+.5),j0=int(y+.5);
 double k=-.5/sq(sigma);
 C=C*(energy/(2*PI*sq(sigma)));
 for(int j=max(0,j0-ex);j<=min(H-1,j0+ex);j++){
  double dy=sq(j-y);
  for(int i=max(0,i0-ex);i<=min(W-1,i0+ex);i++){
   int m=j*W+i;
   pixels[m]=V(pixels[m])+C*exp(k*(sq(i-x)+dy));
  }
 }
}
void starlight(){
 double unit=scale/500,psf=sqrt(.42*.42+sq(.285*unit));
 for(int order=0;order<4;order++){
  int k=0;
  bool inv=order%2;
  for(size_t h=0;h<stars.size();h++){
   auto &s=stars[inv?stars.size()-1-h:h];
   double b=order*PI+(inv?PI-s.b:s.b);
   while(k<Nray-1 && ray[k+1]<b)k++;
   double db=ray[k+1]-ray[k];
   double a=mix(A[k],A[k+1],(b-ray[k])/db);
   double r=scale*a*(inv?-1:1);
   double x=W*.5-.5+r*s.x,y=H*.5-.5+r*s.y;
   double jac=a;
   if(sp!=0){
    double h=sin(a)*(inv?-1:1),z=cos(a);
    double q=acos(clamp(z*cp-h*s.y*sp,-1.,1.));
    if(q>hypot(W,H)*.5/scale+.02)continue;
    jac=sin(a)*q/sin(q);
    x=W*.5-.5+scale*jac*s.x*(inv?-1:1);
    y=H*.5-.5+scale*q/sin(q)*(h*s.y*cp+z*sp);
   }
   if(x<-10||y<-10||x>W+9||y>H+9)continue;
   double g=shift(a);
   double e=s.flux*(A[k]-A[k+1])/db*jac*gain(g)*unit*unit;
   if(e<.002)continue;
   V C=temp(s.T*pow(g,.51));
   e=min(e,1600*unit*unit);
   point(x,y,C,e,psf*min(2.,1+.064*log(1+e*.08)));
   if(e>1.5)point(x,y,C,.042*e,psf*2.85);
   if(e>16)point(x,y,C,.035*e,psf*6.2);
  }
 }
}
