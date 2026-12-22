#pragma once
// Triangle models standing on the terrain. Included by render.cpp after V and its helpers.
namespace mesh {
struct Face { V a,e1,e2,color; double gloss; int id; };
struct Skin { float normal[9],uv[6],image; };
// A picture in linear light with its own smaller copies, so that distant models do not flicker.
struct Image {
 struct Size { int w,h; vector<float> c; };
 vector<Size> sizes;
 Image(int w,int h,const vector<uint8_t> &raw){
   Size s{w,h,vector<float>(raw.size())};
   for(size_t i=0;i<raw.size();i++){double c=raw[i]/255.;s.c[i]=c<=.04045?c/12.92:pow((c+.055)/1.055,2.4);}
   sizes.push_back(move(s));
   while(min(sizes.back().w,sizes.back().h)>1){
     const Size &b=sizes.back();Size n{b.w/2,b.h/2,vector<float>(size_t(b.w/2)*(b.h/2)*3)};
     for(int j=0;j<n.h;j++)for(int i=0;i<n.w;i++)for(int k=0;k<3;k++)
       n.c[(size_t(j)*n.w+i)*3+k]=.25f*(b.c[(size_t(2*j)*b.w+2*i)*3+k]+b.c[(size_t(2*j)*b.w+2*i+1)*3+k]
                                       +b.c[(size_t(2*j+1)*b.w+2*i)*3+k]+b.c[(size_t(2*j+1)*b.w+2*i+1)*3+k]);
     sizes.push_back(move(n));
   }
 }
 V at(double u,double v,double wide)const{ // wide is the width of a pixel in units of the image.
   const Size &s=sizes[clamp(int(log2(max(1.,wide*sizes[0].w))+.5),0,int(sizes.size())-1)];
   double x=(u-floor(u))*s.w-.5,y=(v-floor(v))*s.h-.5;int i=floor(x),j=floor(y);double a=x-i,b=y-j;
   auto g=[&](int i,int j){const float *q=&s.c[(size_t((j+s.h)%s.h)*s.w+(i+s.w)%s.w)*3];return V{q[0],q[1],q[2]};};
   return mix(mix(g(i,j),g(i+1,j),a),mix(g(i,j+1),g(i+1,j+1),a),b);
 }
};
struct Box { V low,high; int start,count,right; };
struct Hit { double t; int index=-1; };
struct Scene {
 vector<Face> faces;
 vector<Skin> skins; // By Face::id, or empty.
 vector<Image> images;
 vector<Box> nodes;
 int build(int a,int b){
   Box n{{1e30,1e30,1e30},{-1e30,-1e30,-1e30},a,b-a,0};
   auto grow=[&](V p){n.low={min(n.low.x,p.x),min(n.low.y,p.y),min(n.low.z,p.z)};
                      n.high={max(n.high.x,p.x),max(n.high.y,p.y),max(n.high.z,p.z)};};
   for(int i=a;i<b;i++){grow(faces[i].a);grow(faces[i].a+faces[i].e1);grow(faces[i].a+faces[i].e2);}
   int k=nodes.size();nodes.push_back(n);
   if(b-a>4){
     V s=n.high-n.low;
     auto mid=[&](const Face &f){V c=f.a*3+f.e1+f.e2;return s.x>=s.y&&s.x>=s.z?c.x:s.y>=s.z?c.y:c.z;};
     int m=(a+b)/2;
     nth_element(faces.begin()+a,faces.begin()+m,faces.begin()+b,[&](const Face &p,const Face &q){return mid(p)<mid(q);});
     build(a,m);int r=build(m,b);
     nodes[k].count=0;nodes[k].right=r;
   }
   return k;
 }
 void finish(){nodes.clear();if(!faces.empty())build(0,faces.size());}
 Hit trace(V o,V d,double limit,bool any=false)const{
   Hit hit{limit};if(nodes.empty())return hit;
   auto inv=[](double t){return abs(t)<1e-14?1e20:1/t;};
   V r{inv(d.x),inv(d.y),inv(d.z)};
   int stack[64],top=0;stack[top++]=0;
   while(top){
     int k=stack[--top];const Box &n=nodes[k];
     V p=(n.low-o)*r,q=(n.high-o)*r;
     double in=max({0.,min(p.x,q.x),min(p.y,q.y),min(p.z,q.z)});
     double out=min({hit.t,max(p.x,q.x),max(p.y,q.y),max(p.z,q.z)});
     if(in>out)continue;
     if(!n.count){stack[top++]=n.right;stack[top++]=k+1;continue;}
     for(int i=n.start;i<n.start+n.count;i++){
       const Face &f=faces[i];
       V h{d.y*f.e2.z-d.z*f.e2.y,d.z*f.e2.x-d.x*f.e2.z,d.x*f.e2.y-d.y*f.e2.x};
       double det=f.e1.dot(h);if(abs(det)<1e-14)continue;
       V s=o-f.a;double u=s.dot(h)/det;if(u<0||u>1)continue;
       V g{s.y*f.e1.z-s.z*f.e1.y,s.z*f.e1.x-s.x*f.e1.z,s.x*f.e1.y-s.y*f.e1.x};
       double v=d.dot(g)/det;if(v<0||u+v>1)continue;
       double t=f.e2.dot(g)/det;
       if(t>1e-4&&t<hit.t){hit={t,i};if(any)return hit;}
     }
   }
   return hit;
 }
 bool blocks(V o,V d)const{return !nodes.empty()&&trace(o,d,1e6,true).index>=0;}
 // Two-sided faces: open meshes and thin panels stay visible from behind.
 V normal(int i,V d)const{
   const Face &f=faces[i];
   V n=V{f.e1.y*f.e2.z-f.e1.z*f.e2.y,f.e1.z*f.e2.x-f.e1.x*f.e2.z,f.e1.x*f.e2.y-f.e1.y*f.e2.x}.unit();
   return n.dot(d)>0?n*-1:n;
 }
 // Color of the picture on a face, white without one. Turns n into the smooth normal there.
 V paint(int i,V p,double wide,V &n,V d)const{
   if(skins.empty())return white;
   const Face &f=faces[i];const Skin &s=skins[f.id];
   V q=p-f.a;double aa=f.e1.dot(f.e1),ab=f.e1.dot(f.e2),bb=f.e2.dot(f.e2),qa=q.dot(f.e1),qb=q.dot(f.e2),den=aa*bb-ab*ab;
   if(den<=0)return white;
   double u=clamp((bb*qa-ab*qb)/den,0.,1.),v=clamp((aa*qb-ab*qa)/den,0.,1.),w=1-u-v;
   V m{w*s.normal[0]+u*s.normal[3]+v*s.normal[6],w*s.normal[1]+u*s.normal[4]+v*s.normal[7],w*s.normal[2]+u*s.normal[5]+v*s.normal[8]};
   if(m.dot(m)>.01){m=m.unit();if(m.dot(n)<0)m=m*-1;if(m.dot(n)>.3&&m.dot(d)<0)n=m;}
   if(s.image<0)return white;
   const float *c=s.uv;
   double area=abs((c[2]-c[0])*(c[5]-c[1])-(c[4]-c[0])*(c[3]-c[1]));
   return images[int(s.image)].at(w*c[0]+u*c[2]+v*c[4],w*c[1]+u*c[3]+v*c[5],wide*sqrt(area/sqrt(den)));
 }
};
}
