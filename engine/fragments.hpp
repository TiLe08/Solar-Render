#pragma once
// Local clasts in metres. Shared by the general renderer and high-resolution
// terrain backends. Populate once, then trace concurrently without allocations.
namespace fragments {
struct Cut { V normal; double offset; };
struct Clast {
 V center,half,axis[3]; // axis lengths are inverse scale
 double scale, tone, dust;
 int shape;
};
struct Node { V low,high; int start,count,right; };
struct Hit { double t; int index=-1; V normal{}; };
static double component(V v,int k){return k==0?v.x:k==1?v.y:v.z;}
static V lower(V u,V v){return {min(u.x,v.x),min(u.y,v.y),min(u.z,v.z)};}
static V upper(V u,V v){return {max(u.x,v.x),max(u.y,v.y),max(u.z,v.z)};}
struct Field {
 vector<Clast> stones;
 vector<Node> nodes;
 function<bool(double,double,double)> taken; // Spots that must stay free of a stone of this size.
 double range=350; // How far away stones still matter, m.
 Cut cuts[128][15];
 int partition(int a,int b){
   Node p{{1e20,1e20,1e20},{-1e20,-1e20,-1e20},a,b-a,0};
   for(int i=a;i<b;i++){
     auto &s=stones[i];
     p.low=lower(p.low,s.center-s.half);
     p.high=upper(p.high,s.center+s.half);
   }
   int k=nodes.size();nodes.push_back(p);
   if(b-a>5){
     V span=p.high-p.low;int ax=span.x>span.y?0:1;
     if(span.z>component(span,ax))ax=2;
     int m=(a+b)/2;
     nth_element(stones.begin()+a,stones.begin()+m,stones.begin()+b,[ax](const Clast& u,const Clast& v){
        return component(u.center,ax)<component(v.center,ax);});
     partition(a,m);int right=partition(m,b);
     nodes[k].count=0;nodes[k].right=right;
   }
   return k;
 }
 template<class Ground> void make(Ground ground,double abundance,double bearing=0.,double boulders=0.){
   stones.clear();nodes.clear();if(abundance<=0&&boulders<=0)return;
   uint32_t key=16278;
   auto rand01=[&](){return rnd(key++);};
   for(auto &family:cuts)for(int j=0;j<15;j++){
     double z=(j+.5)/7.5-1,theta=2.399963*j+.96*rand01();
     double r=sqrt(1-z*z);
     family[j]={{r*cos(theta),r*sin(theta),z},.535+.38*rand01()};
   }
   // Sparse large fragments, denser gravel, smoothly thinned by distance.
   // Counts and bedding are hypotheses, not a local size survey.
   const double radius[]={1.02,.52,.245,.11,.050,.023,.011};
   const double reach[]={156,89,54,34,23,15,10};
   const double count[]={480,1030,2100,4150,10300,18600,30500};
   for(int k=0;k<7;k++){
    key=12000000u*(k+1);
    for(int i=0;i<int(count[k]*abundance);i++){
      double a=bearing+rand01()*2*PI,r=reach[k]*sqrt(rand01());
      double x=r*cos(a),y=r*sin(a),s=radius[k]*(.57+.74*rand01());
      double beds=fb(.137*x,.24*y,3)+.53*noise(x*1.1,y*1.4);
      if(r<max(.65,5.3*s)||rand01()>sat(.57+.69*beds)*(1-smooth((r/reach[k]-.8)*5))||(taken&&taken(x,y,s)))continue;
      double rot=rand01()*2*PI,tilt=(rand01()-.5)*1.03;
      double u=cos(rot),v=sin(rot),c=cos(tilt),h=sin(tilt);
      double w=s*(.43+.58*rand01()),z=s*(.28+.67*rand01());
      V X{u*c,v*c,h},Y{-v,u,0},Z{-u*h,-v*h,c};
      V size{sqrt(sq(s*X.x)+sq(w*Y.x)+sq(z*Z.x)),sqrt(sq(s*X.y)+sq(w*Y.y)+sq(z*Z.y)),hypot(s*h,z*c)};
      double level=ground(x,y);
      double burial=(.44*rand01()-.32)*size.z;
      stones.push_back({{x,y,level+burial},size,{X*(1/s),Y*(1/w),Z*(1/z)},s,rand01(),rand01(),int(rand01()*128)});
    }
   }
   if(boulders>0){
     // Rubble piles: blocks of 3 to 30 m. At 1 the numbers follow the census of Bennu, about
     // 0.00026 blocks above 10 m per square meter, falling as diameter to the power -2.9
     // (DellaGiustina et al. 2019, doi 10.1038/s41550-019-0731-1). Places and shapes are invented.
     range=900;
     const double size[]={1.7,3.4,7.6},spread[]={210,380,620},number[]={1150,560,190};
     for(int k=0;k<3;k++){
       key=150000000u+9000000u*k;
       for(int i=0;i<int(number[k]*boulders);i++){
         double a=rand01()*2*PI,r=spread[k]*sqrt(rand01()),x=r*cos(a),y=r*sin(a),s=size[k]*pow(.45+.55*rand01(),-.7)*.8;
         double rot=rand01()*2*PI,tilt=(rand01()-.5)*1.1,u=cos(rot),v=sin(rot),c=cos(tilt),h=sin(tilt);
         double w=s*(.55+.42*rand01()),z=s*(.42+.45*rand01()),level=ground(x,y),sink=(.5*rand01()-.45);
         double steep=hypot(ground(x+s,y)-ground(x-s,y),ground(x,y+s)-ground(x,y-s))/(2*s);
         if(r<3.2*s+3||steep>1.1||(taken&&taken(x,y,s)))continue;
         V X{u*c,v*c,h},Y{-v,u,0},Z{-u*h,-v*h,c};
         V box{sqrt(sq(s*X.x)+sq(w*Y.x)+sq(z*Z.x)),sqrt(sq(s*X.y)+sq(w*Y.y)+sq(z*Z.y)),hypot(s*h,z*c)};
         stones.push_back({{x,y,level+sink*box.z},box,{X*(1/s),Y*(1/w),Z*(1/z)},s,rand01(),rand01(),int(rand01()*128)});
       }
     }
   }
   // Smaller spalls share lithology and cluster at the base of a parent.
   auto initial=stones.size();
   key=220000002;
   for(size_t j=0;j<initial;j++){
     Clast parent=stones[j];
     if(parent.scale<.065 || parent.center.dot(parent.center)>sq(32.))continue;
     int count=2+int(rand01()*9);
     double az=rand01()*PI*2;
     for(int i=0;i<count;i++){
       double angle=az+(rand01()-.5)*3.9;
       double dist=parent.scale*(.61+1.24*rand01());
       double size=parent.scale*(.035+.30*sq(rand01()));
       if(size<.009)continue;
       double x=parent.center.x+dist*cos(angle),y=parent.center.y+dist*sin(angle);
       double r=2*PI*rand01(),c=cos(r),h=sin(r),z=size*(.35+.46*rand01());
       stones.push_back({{x,y,ground(x,y)-.12*z},{size,size,z},
         {{c/size,h/size,0},{-h/(.69*size),c/(.69*size),0},{0,0,1/z}},
         size,.7*parent.tone+.3*rand01(),rand01(),int(rand01()*128)});
     }
   }
   if(!stones.empty())partition(0,stones.size());
 }
 // Clip an ellipsoid by fracture planes. Tracking the entering surface
 // provides a true face normal, including overhangs.
 bool intersect(int i,V o,V d,Hit &hit)const{
   const auto &s=stones[i];
   V q=o-s.center;
   double t=-q.dot(d);
   if(t< -1.02*s.scale || t>hit.t+1.02*s.scale)return false;
   V miss=q+d*t;
   if(miss.dot(miss)>1.03*sq(s.scale))return false;
   auto local=[&](V v){return V{v.dot(s.axis[0]),v.dot(s.axis[1]),v.dot(s.axis[2])};};
   V p=local(q),l=local(d);
   double a=l.dot(l),b=p.dot(l),disc=b*b-a*(p.dot(p)-1);
   if(disc<=0)return false;
   double tau=sqrt(disc),near=(-b-tau)/a,far=min(hit.t,(-b+tau)/a);
   if(far<=0 || near>=far)return false;
   V n=p+l*near;
   for(const auto &cut:cuts[s.shape]){
     double den=cut.normal.dot(l),gap=cut.offset-cut.normal.dot(p);
     if(den<0){
       if(gap<near*den){near=gap/den;n=cut.normal;}
     }else if(den>0)far=min(far,gap/den);
     else if(gap<0)return false;
     if(near>=far)return false;
   }
   // Only larger stones warrant sub-face geometry. Keep the analytic
   // envelope conservative, then trace inward to a chipped, bevelled face.
   if(s.scale>.062){
     auto field=[&](V r){
       double f=r.len()-1,bevel=.075+.145*s.tone;
       for(const auto &cut:cuts[s.shape]){
         double q=cut.normal.dot(r)-cut.offset;
         double h=max(0.,bevel-abs(q-f));
         f=max(f,q)+.25*h*h/bevel;
       }
       V u=r+V{2.32*s.shape,17*s.tone,4*s.dust};
       double seam=vol(u*2.7,3);
       for(int j:{1,8}){
         double along=cuts[s.shape][j].normal.dot(r)+.16-s.tone*.31;
         double depth=cuts[s.shape][j+4].normal.dot(r)*.26-.126-.18*(s.dust-.5);
         f=max(f,depth-abs(along+.076*seam));
       }
       double grit=vol(u*8.6,3);
       return f+max(.0,(.59+.30*s.dust)*(.084+.086*seam+.030*grit+.021*abs(vol(u*16.,2))));
     };
     double dt=1/sqrt(a);
     near=max(near,.00001);
     bool found=false;
     for(int k=0;k<36 && near<far;k++){
       V r=p+l*near;
       double f=field(r);
       if(f<.0025){
         if(k==0 && f<-.001)return false;
         double eps=.012;
         V x{eps,0,0},y{0,eps,0},z{0,0,eps};
         n=V{field(r+x)-field(r-x),field(r+y)-field(r-y),field(r+z)-field(r-z)};
         found=true;break;
       }
       near+=max(.0045,f*.65)*dt;
     }
     if(!found)return false;
   }
   if(near<1e-6)return false;
   hit={near,i,(s.axis[0]*n.x+s.axis[1]*n.y+s.axis[2]*n.z).unit()};
   return true;
 }
 Hit trace(V o,V d,double limit,bool any=false)const{
   Hit hit{limit};if(nodes.empty())return hit;
   if(d.z>=0 && o.z>nodes[0].high.z)return hit;
   auto inv=[](double t){return abs(t)<1e-14?1e20:1/t;};
   V r{inv(d.x),inv(d.y),inv(d.z)};
   int stack[48],top=0;stack[top++]=0;
   while(top){
     int k=stack[--top];const Node &p=nodes[k];
     V a=(p.low-o)*r,b=(p.high-o)*r;
     V m=lower(a,b),M=upper(a,b);
     if(max(max(0.,m.x),max(m.y,m.z))>min(min(hit.t,M.x),min(M.y,M.z)))continue;
     if(p.count){
       for(int i=p.start;i<p.start+p.count;i++)if(intersect(i,o,d,hit)&&any)return hit;
     }else{stack[top++]=p.right;stack[top++]=k+1;}
   }
   return hit;
 }
 bool blocks(V o,V d)const{return trace(o,d,range,true).index>=0;}
 template<class Shadow> V shade(Hit hit,V o,V d,V light,V rock,V deposit,V fill,Shadow blocked)const{
   const auto &s=stones[hit.index];
   V p=o+d*hit.t,n=hit.normal;
   V q=(p-s.center)*(1./s.scale);
   double layer=fb(q.x*4+q.y*2,q.z*9+q.x*.9,4);
   double grain=vol(p*73,4),chip=vol(q*14,4);
   double rind=vol(q*4.8,4);
   double flake=abs(vol(q*8+V{12,7,9},4));
   double dust=smooth(.05+.39*n.z+.34*layer+.57*s.dust+.20*grain+.62*rind-.17);
   V albedo=mix(rock*(.44+1.15*s.tone),deposit,dust*.84);
   double fissure=smooth((.055-abs(layer+.11*chip))/.055);
   albedo=albedo*clamp(1+.45*chip+.53*grain+.35*layer-.48*fissure+.27*rind,.24,1.51);
   V broken=V{chip+1.4*rind,grain+.96*layer,1.35*flake-.38};
   V N=(n+broken*.32+q*.16).unit();
   double mu=light.z>0?sat(N.dot(light)):0.;
   V org=p+n*(s.scale*.008);
   if(n.dot(light)<=0||(mu>0&&(blocks(org,light)||blocked(org))))mu=0;
   double response=.68*mu+.32*mu/(mu+max(.04,-N.dot(d))+.13);
   double contact=.24+.76*smooth(.36+q.z+.35*n.z);
   return albedo*(white*response+fill*contact);
 }
};
} // namespace fragments
