// Halos: sunlight through ice crystals, traced ray by ray. Rings, sundogs and arcs appear by themselves
// from the shape of the crystals, the way they float, and the height of the Sun.
//
// Three kinds of six-sided crystals: tumbling ones (the rings at 22 and 46 degrees), plates that float
// flat (sundogs, the arc overhead, the white circle at the height of the Sun) and pencils that float level
// (the arcs that touch the ring). Refractive index of ice: Warren and Brandt 2008.
#pragma once
#include "core.hpp"
namespace ice{
struct Crystal{ // Six side faces and two ends. The side is one edge long, half the length along z.
 V n[8];float r[8];
 explicit Crystal(float half){for(int i=0;i<6;i++){float a=i*PI/3;n[i]={std::cos(a),std::sin(a),0};r[i]=.8660254f;}n[6]={0,0,1};n[7]={0,0,-1};r[6]=r[7]=half;}
 // Where a line enters and leaves.
 bool cross(V o,V d,float &in,float &out,int &a,int &b)const{in=-1e9f;out=1e9f;a=b=-1;for(int i=0;i<8;i++){float c=n[i].dot(d),g=r[i]-n[i].dot(o);if(std::abs(c)<1e-9f){if(g<0)return false;continue;}float t=g/c;if(c<0){if(t>in){in=t;a=i;}}else if(t<out){out=t;b=i;}}return in<out;}
};
// One ray meets a face with normal n against it. Refracted direction, or a zero vector for total reflection.
inline float fresnel(V d,V n,float ratio,V &through){ // ratio: index before over index behind.
 float c=-d.dot(n),k=1-ratio*ratio*(1-c*c);if(k<=0){through={};return 1;}float t=std::sqrt(k);through=d*ratio+n*(ratio*c-t);
 return .5f*(sq((ratio*c-t)/(ratio*c+t))+sq((ratio*t-c)/(ratio*t+c)));
}
struct Halo{
 static constexpr int A=720,B=720,N=1800;static constexpr float RAD=57.29578f; // Quarter degrees from the Sun's azimuth and in height. Tenths of a degree for the ring.
 vector<V> map,ring;V sun;
 static V tint(float um){auto g=[&](float m,float s){return std::exp(-.5f*sq((um-m)/s));};return {g(.605f,.042f)/.1053f*.3f,g(.545f,.042f)/.1053f*.3f,g(.450f,.030f)/.0752f*.3f};}
 // sun: direction to the light. Shares of plates and pencils, the rest tumbles.
 void make(V to,float plates,float pencils,uint32_t seed,int rays=24000000){
   sun=to;map.assign(size_t(A)*B,{});ring.assign(N,{});float az=std::atan2(to.x,to.y);V east{std::cos(az),-std::sin(az),0};int parts=64;size_t kept=0;
   #pragma omp parallel
   {vector<V> m(map.size()),h(N);size_t hits=0;
   #pragma omp for schedule(dynamic)
   for(int part=0;part<parts;part++){Rng r{scramble(part*7919+13,seed)};auto bell=[&]{return std::sqrt(-2*std::log(r()+1e-9f))*std::cos(2*PI*r());};
     for(int k=0;k<rays/parts;k++){
       float um=.4f+.3f*r(),index=1.3194f+(um-.4f)*(-.0790f+(um-.4f)*.1240f),pick=r();bool plate=pick<plates,pencil=!plate&&pick<plates+pencils;
       Crystal c(plate?.12f+.15f*r():pencil?1.5f+1.5f*r():.5f+.8f*r());
       V axis;if(plate){axis=V{.020f*bell(),.020f*bell(),1}.unit();}else if(pencil){float a=2*PI*r();axis=V{std::cos(a),std::sin(a),.012f*bell()}.unit();}else{float z=2*r()-1,a=2*PI*r(),q=std::sqrt(1-z*z);axis={q*std::cos(a),q*std::sin(a),z};}
       V side=axis.cross(std::abs(axis.z)<.9f?V{0,0,1}:V{1,0,0}).unit(),up=axis.cross(side);float a=2*PI*r();V x=side*std::cos(a)+up*std::sin(a),y=axis.cross(x);
       float e=.00465f*std::sqrt(r()),b=2*PI*r();V s1=east,s2=to.cross(east);V d=(to*-1.f+(s1*std::cos(b)+s2*std::sin(b))*e).unit(); // Any point of the disk.
       auto in=[&](V v){return V{v.dot(x),v.dot(y),v.dot(axis)};};V D=in(d);
       V u=D.cross(std::abs(D.z)<.9f?V{0,0,1}:V{1,0,0}).unit(),v=D.cross(u);float R=std::sqrt(1+c.r[6]*c.r[6]),rr=R*std::sqrt(r()),bb=2*PI*r();V O=u*(rr*std::cos(bb))+v*(rr*std::sin(bb));
       float t0,t1;int f,g;if(!c.cross(O,D,t0,t1,f,g))continue;hits++;
       V T;float back=fresnel(D,c.n[f],1/index,T);V go;bool done=false;
       if(r()<back){go=D-c.n[f]*(2*D.dot(c.n[f]));done=true;}
       else{V P=O+D*t0;V G=T.unit();for(int q=0;q<9;q++){if(!c.cross(P+G*1e-4f,G,t0,t1,f,g))break;P=P+G*(1e-4f+t1);V n=c.n[g]*-1.f;float keep=fresnel(G,n,index,T);if(r()<keep)G=(G-n*(2*G.dot(n))).unit();else{go=T.unit();done=true;break;}}}
       if(!done)continue;
       V seen=(x*go.x+y*go.y+axis*go.z)*-1.f,w=tint(um);if(seen.dot(to)>.99992f)continue; // Straight through: that is the Sun itself.
       if(plate||pencil){float p=std::abs(std::atan2(seen.dot(east),seen.x*std::sin(az)+seen.y*std::cos(az)))*RAD,q=std::asin(std::clamp(seen.z,-1.f,1.f))*RAD;int i=std::min(A-1,int(p*4)),j=std::clamp(int((q+90)*4),0,B-1);m[size_t(j)*A+i]+=w;}
       else{float p=std::acos(std::clamp(seen.dot(to),-1.f,1.f))*RAD;h[std::min(N-1,int(p*10))]+=w;}
     }}
   #pragma omp critical
   {for(size_t i=0;i<map.size();i++)map[i]+=m[i];for(int i=0;i<N;i++)ring[i]+=h[i];kept+=hits;}}
   for(int j=0;j<B;j++){float solid=2*(.25f/RAD)*(std::sin(((j+1)*.25f-90)/RAD)-std::sin((j*.25f-90)/RAD));for(int i=0;i<A;i++)map[size_t(j)*A+i]=map[size_t(j)*A+i]*(1/(solid*kept));}
   for(int i=0;i<N;i++)ring[i]=ring[i]*(1/(2*PI*(std::cos(i*.1f/RAD)-std::cos((i+1)*.1f/RAD))*kept));
   // Smooth away the grain of the count where the light changes slowly.
   for(int turn=0;turn<2;turn++){vector<V> old=map;
     #pragma omp parallel for
     for(int j=0;j<B;j++)for(int i=0;i<A;i++){V sum{};float all=0,here=luma(old[size_t(j)*A+i]);int w=here<.03f?3:here<.2f?1:0;for(int q=-w;q<=w;q++)for(int p=-w;p<=w;p++){int a=std::abs(i+p),b=std::clamp(j+q,0,B-1);a=std::min(a,A-1);sum+=old[size_t(b)*A+a];all+=1;}map[size_t(j)*A+i]=sum*(1/all);}}
 }
 // Share of the light sent from the Sun toward the eye, per steradian, for a line of sight d.
 V at(V d)const{
   float az=std::atan2(sun.x,sun.y),p=std::abs(std::atan2(d.x*std::cos(az)-d.y*std::sin(az),d.x*std::sin(az)+d.y*std::cos(az)))*RAD*4-.5f,q=(std::asin(std::clamp(d.z,-1.f,1.f))*RAD+90)*4-.5f;
   p=std::clamp(p,0.f,A-1.001f);q=std::clamp(q,0.f,B-1.001f);int i=p,j=q;p-=i;q-=j;auto g=[&](int i,int j){return map[size_t(j)*A+i];};
   float c=std::clamp(std::acos(std::clamp(d.dot(sun),-1.f,1.f))*RAD*10-.5f,0.f,N-1.001f);int k=c;c-=k;
   return mix(mix(g(i,j),g(i+1,j),p),mix(g(i,j+1),g(i+1,j+1),p),q)+mix(ring[k],ring[k+1],c);
 }
};
}
