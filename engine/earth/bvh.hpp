// Triangle meshes and many placed copies of them. Two levels of bounding boxes.
#pragma once
#include "../weather/core.hpp"
namespace bvh{
struct Box{
 V lo{1e30f,1e30f,1e30f},hi{-1e30f,-1e30f,-1e30f};
 void add(V p){lo={std::min(lo.x,p.x),std::min(lo.y,p.y),std::min(lo.z,p.z)};hi={std::max(hi.x,p.x),std::max(hi.y,p.y),std::max(hi.z,p.z)};}
 void add(const Box &b){add(b.lo);add(b.hi);}
 float area()const{V d=hi-lo;return d.x<0?0:d.x*d.y+d.y*d.z+d.z*d.x;}
};
struct Node{Box b;int left=0,count=0;}; // count>0: leaf with items from left. Else children left, left+1.
inline float enter(const Box &b,V o,V inv,float far){
 float a=(b.lo.x-o.x)*inv.x,c=(b.hi.x-o.x)*inv.x,n=std::min(a,c),f=std::max(a,c);
 a=(b.lo.y-o.y)*inv.y;c=(b.hi.y-o.y)*inv.y;n=std::max(n,std::min(a,c));f=std::min(f,std::max(a,c));
 a=(b.lo.z-o.z)*inv.z;c=(b.hi.z-o.z)*inv.z;n=std::max(n,std::min(a,c));f=std::min(f,std::max(a,c));
 return f>=std::max(n,0.f)&&n<far?std::max(n,0.f):1e30f;
}
inline V inverse(V d){auto k=[](float a){return 1/(std::abs(a)<1e-12f?(a<0?-1e-12f:1e-12f):a);};return {k(d.x),k(d.y),k(d.z)};}
// Binned surface area heuristic. Reorders the index list.
struct Tree{
 vector<Node> nodes;vector<int> order;
 void build(const vector<Box> &boxes,int leaf){
   int n=boxes.size();order.resize(n);for(int i=0;i<n;i++)order[i]=i;
   nodes.clear();nodes.reserve(2*n/std::max(1,leaf)+8);nodes.push_back({});
   if(!n){nodes[0].count=0;return;}
   struct Job{int node,a,b;};vector<Job> jobs{{0,0,n}};
   while(!jobs.empty()){
     auto [at,a,b]=jobs.back();jobs.pop_back();
     Box all,mid;for(int i=a;i<b;i++){const Box &q=boxes[order[i]];all.add(q);mid.add((q.lo+q.hi)*.5f);}
     nodes[at].b=all;
     V e=mid.hi-mid.lo;int ax=e.x>e.y?(e.x>e.z?0:2):(e.y>e.z?1:2);
     auto get=[&](V v){return ax==0?v.x:ax==1?v.y:v.z;};
     float lo=get(mid.lo),ex=get(e);
     if(b-a<=leaf||ex<=0){
       if(b-a<=std::max(leaf,8)){nodes[at].left=a;nodes[at].count=b-a;continue;}
     }
     int cut=(a+b)/2;
     if(ex>0){
       constexpr int K=12;Box bin[K];int num[K]={};
       auto slot=[&](int i){const Box &q=boxes[i];return std::min(K-1,int((get((q.lo+q.hi)*.5f)-lo)/ex*K));};
       for(int i=a;i<b;i++){int k=slot(order[i]);bin[k].add(boxes[order[i]]);num[k]++;}
       float best=1e38f;int pick=-1;Box r[K];int rn[K];Box acc;int cnt=0;
       for(int k=K-1;k>0;k--){acc.add(bin[k]);cnt+=num[k];r[k]=acc;rn[k]=cnt;}
       acc=Box();cnt=0;
       for(int k=0;k<K-1;k++){acc.add(bin[k]);cnt+=num[k];if(!cnt||!rn[k+1])continue;float c=acc.area()*cnt+r[k+1].area()*rn[k+1];if(c<best){best=c;pick=k;}}
       if(pick>=0)cut=std::partition(order.begin()+a,order.begin()+b,[&](int i){return slot(i)<=pick;})-order.begin();
     }
     int l=nodes.size();nodes.push_back({});nodes.push_back({});
     nodes[at].left=l;nodes[at].count=0;
     jobs.push_back({l,a,cut});jobs.push_back({l+1,cut,b});
   }
 }
};
// kind: 0 solid, 1 leaf or blade, 2 bark, 3 rock. ao: share of the sky that reaches this spot.
struct Tri{V a,u,v,color,soft;float ao=1;int kind=0;float gloss=0;int bent=-1;}; // bent: place of three corner normals in Mesh::normals.
struct Mesh{
 vector<Tri> tri;Tree tree;Box box;vector<std::array<V,3>> normals;
 // Normal of a curved surface where a ray meets its triangle.
 V curved(const Tri &t,V o,V d)const{V p=d.cross(t.v);float k=1/t.u.dot(p);V s=o-t.a;float a=std::clamp(s.dot(p)*k,0.f,1.f),b=std::clamp(d.dot(s.cross(t.u))*k,0.f,1.f);const auto &n=normals[t.bent];return n[0]*(1-a-b)+n[1]*a+n[2]*b;}
 void finish(){
   vector<Box> b(tri.size());for(size_t i=0;i<tri.size();i++){b[i].add(tri[i].a);b[i].add(tri[i].a+tri[i].u);b[i].add(tri[i].a+tri[i].v);}
   tree.build(b,3);vector<Tri> t(tri.size());for(size_t i=0;i<t.size();i++)t[i]=tri[tree.order[i]];tri.swap(t);
   box=tree.nodes[0].b;tree.order.clear();
 }
 int hit(V o,V d,float &far,bool any)const{
   if(tri.empty())return -1;
   V inv=inverse(d);int stack[64],n=0,found=-1;stack[n++]=0;
   if(enter(tree.nodes[0].b,o,inv,far)>1e29f)return -1;
   while(n){
     const Node &q=tree.nodes[stack[--n]];
     if(q.count){
       for(int i=q.left;i<q.left+q.count;i++){
         const Tri &t=tri[i];V p=d.cross(t.v);float det=t.u.dot(p);if(std::abs(det)<1e-14f)continue;
         float k=1/det;V s=o-t.a;float a=s.dot(p)*k;if(a<0||a>1)continue;
         V r=s.cross(t.u);float b=d.dot(r)*k;if(b<0||a+b>1)continue;
         float w=t.v.dot(r)*k;if(w>1e-4f&&w<far){far=w;found=i;if(any)return i;}
       }
     }else{
       float a=enter(tree.nodes[q.left].b,o,inv,far),b=enter(tree.nodes[q.left+1].b,o,inv,far);
       int first=a<=b?q.left:q.left+1;
       if(std::max(a,b)<1e29f)stack[n++]=first==q.left?q.left+1:q.left;
       if(std::min(a,b)<1e29f)stack[n++]=first;
     }
   }
   return found;
 }
};
struct Copy{V at,tint;float c,s,wide,tall;int mesh;float gx=0,gy=0;}; // gx, gy: slope of the ground that a low plant follows.
struct Hit{int copy=-1,tri=-1;};
struct Forest{
 vector<Mesh> meshes;vector<Copy> copies;Tree tree;
 void finish(){
   vector<Box> b(copies.size());
   #pragma omp parallel for
   for(size_t i=0;i<copies.size();i++){
     const Copy &c=copies[i];const Box &m=meshes[c.mesh].box;
     for(int k=0;k<8;k++)b[i].add(world(c,{k&1?m.hi.x:m.lo.x,k&2?m.hi.y:m.lo.y,k&4?m.hi.z:m.lo.z}));
   }
   tree.build(b,2);
   vector<Copy> t(copies.size());for(size_t i=0;i<t.size();i++)t[i]=copies[tree.order[i]];copies.swap(t);tree.order.clear();
 }
 static V world(const Copy &c,V p){p={p.x*c.wide,p.y*c.wide,p.z*c.tall};V q{p.x*c.c-p.y*c.s,p.x*c.s+p.y*c.c,p.z};q.z+=c.gx*q.x+c.gy*q.y;return c.at+q;}
 static V local(const Copy &c,V d){return {(d.x*c.c+d.y*c.s)/c.wide,(-d.x*c.s+d.y*c.c)/c.wide,(d.z-c.gx*d.x-c.gy*d.y)/c.tall};}
 static V normal(const Copy &c,V n){n={n.x/c.wide,n.y/c.wide,n.z/c.tall};return V{n.x*c.c-n.y*c.s-c.gx*n.z,n.x*c.s+n.y*c.c-c.gy*n.z,n.z}.unit();}
 Hit hit(V o,V d,float &far,bool any=false)const{
   Hit out;if(copies.empty())return out;
   V inv=inverse(d);int stack[96],n=0;stack[n++]=0;
   if(enter(tree.nodes[0].b,o,inv,far)>1e29f)return out;
   while(n){
     const Node &q=tree.nodes[stack[--n]];
     if(q.count){
       for(int i=q.left;i<q.left+q.count;i++){
         const Copy &c=copies[i];V p=o-c.at;
         V lo=local(c,p),ld=local(c,d);
         int t=meshes[c.mesh].hit(lo,ld,far,any);
         if(t>=0){out={i,t};if(any)return out;}
       }
     }else{
       float a=enter(tree.nodes[q.left].b,o,inv,far),b=enter(tree.nodes[q.left+1].b,o,inv,far);
       int first=a<=b?q.left:q.left+1;
       if(std::max(a,b)<1e29f)stack[n++]=first==q.left?q.left+1:q.left;
       if(std::min(a,b)<1e29f)stack[n++]=first;
     }
   }
   return out;
 }
};
}
