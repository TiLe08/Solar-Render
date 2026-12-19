// Cloud extinction in km; positive pressure scale is implicit in the layer depth.
double cloudField(V p,int oct){
 double z=p.z+(p.x*p.x+p.y*p.y)/12758.;
 if(z>-.18)return -1;
 double macro=fb(p.x*.34,p.y*.28,4);
 double fine=vol(p*1.84+X*(macro*.8),oct);
 return -1.11-z+.91*macro+.73*fine-.14*abs(vol(p*4.8,3))+.105*vol(p*12,4)+.036*vol(p*29,3)-.26*range(-.62,-.23,z);
}
V deck(V d,double far,V background){
 if(d.z>-.005||far<4000)return background;
 double t=max(1.3,-.24/d.z);
 double rem=1;
 V sum{};
 for(int i=0;i<200&&t<min(far*.001,116.)&&rem>.008;i++){
  V p=d*t;
  double a=cloudField(p,6);
  double step=.012+.0014*t+.45*max(0.,-a);
  if(a>-.08){
   double alpha=1-exp(-25*step*range(-.08,.16,a));
   double shade=range(-.095,.255,a-cloudField(p+V{-.053,-.122,.025},6));
   double top=range(-1.58,-.34,p.z);
   double sunlit=range(-.17,.39,-cloudField(p+V{-.21,-.51,.035},5));
   V grey=mix(V{6,11,24},V{143,119,124},(.13+.87*shade)*(.11+.89*sunlit)*(.27+.73*top));
   sum=sum+mix(grey,V{46,59,91},1-exp(-t*.021))*(rem*alpha);
   rem*=1-alpha;
  }
  t+=step;
 }
 return sum+background*rem;
}
