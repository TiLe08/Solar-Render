#pragma once
// Local tangent patch through the observer and the adopted 5 km peak.
// The sag at D comes directly from the ellipsoid solution. The rest of the
// patch approximates Io with the sphere that matches both endpoints.
double sag(double range2){
 return range2/(earthR+sqrt(max(0.,earthR*earthR-range2)));
}
double wideRelief(double x,double y){
 const double dy=y-D, r=hypot(x,dy);
 if(r>50000.)return 0.;
 // Project PJ57 cross-shadow and shadow directions onto the camera plane.
 // Unknown strike and dip make this an approximate planform.
 V en=X*x+Y*dy;
 double gain=smooth(r/2400);
 double u=-.128*en.x-.99177*en.y;
 double v=-.99177*en.x+.128*en.y;
 double warp0=fb(u/5900,v/7200);
 u+=gain*(890*warp0+240*fb(u/940,v/1450,4));
 v+=gain*(2600*fb(u/11000,70,4)+500*fb(u/2900,v/3300));
 // PIA26484 crop endpoints and 81 km by 33 km nominal block dimensions.
 double index=peakx-330+u*(140./81000.);
 double flank=profile(index);
 double outline=hypot((u+5600)/40500.,v/16500.);
 if(outline>=1.1)return 0.;
 double edge=1-smooth((outline-.78)/.32);
 double apron=1-smooth((abs(v)-2100)/14500.);
 double spine=pow(sat(1-abs(v)/16700.),1.8);
 double h=5000*(.115*apron+.885*flank*spine);
 // Reconstructed fault scarps and broken ridges. No vertical exaggeration.
 double crag=abs(fb(.00086*u+.48*warp0,.00026*v,5));
 double w=fb(x/2670,dy/2040);
 double a=fb(x/438,dy/556,5);
 double k=smooth(r/980.)*smooth(h/1000.);
 h+=k*(348*w+172*a+392*(crag-.22)+55*fb(x/95,dy/135,4));
 h+=k*58*fb(.00082*u,(h+.18*x-.16*dy+95*a)/211.,4);
 h*=edge;
 // Keep the nominal summit unique without adding a separate synthetic spire.
 return max(0.,min(h,5000.-.17*min(r,4000.)));
}
