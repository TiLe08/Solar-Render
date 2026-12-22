#pragma once
// Triangle models standing on the terrain. Included by render.cpp after V and its helpers.
namespace mesh {
struct Face { V a,e1,e2,color; double gloss; };
struct Box { V low,high; int start,count,right; };
struct Hit { double t; int index=-1; };
struct Scene {
 vector<Face> faces;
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
};
}
