// Snow on the ground: wind drifts, hollows around trees, and single crystals that flash in the light.
#pragma once
#include "../weather/core.hpp"
#include <unordered_map>
namespace snow{
const V WHITE{.87f,.885f,.90f};
struct Well{float x,y,wide,deep;}; // Under a crown less snow falls, and the trunk melts a hollow.
struct Field{
 const Noise *noise=nullptr;V blow{1,0,0};float wind=4,depth=.5f;vector<Well> wells;std::unordered_map<int64_t,vector<int>> at;
 static constexpr float CELL=4;
 static int64_t key(int i,int j){return (int64_t(i)<<32)^uint32_t(j);}
 void sort(){at.clear();for(size_t k=0;k<wells.size();k++){const Well &w=wells[k];int r=std::ceil(2.2f*w.wide/CELL),i=std::floor(w.x/CELL),j=std::floor(w.y/CELL);for(int b=-r;b<=r;b++)for(int a=-r;a<=r;a++)at[key(i+a,j+b)].push_back(k);}}
 static float ridge(float v){return sq(1-std::min(1.f,2.2f*std::abs(v)));}
 // Height in m above the smooth ground. wood is 1 between trees, where snow falls softly and no wind carves it.
 float height(float x,float y,float wood,float cell)const{
   auto keep=[&](float l){return sat(l/(2.4f*cell)-1);};const Noise &n=*noise;
   float u=x*blow.x+y*blow.y,v=-x*blow.y+y*blow.x,open=1-wood,strong=std::clamp(wind/7,.35f,1.4f),h=0;
   h+=.30f*depth*n.fractal(x/23,y/23+5,3)*keep(8);
   // Long low drifts in the lee, steeper on the side that faces away from the wind.
   float warp=.8f*n(u/7+3,v/7),a=n(u/8.5f+.35f*warp+11,v/3.1f+warp),b=n(u/8.5f+.35f*warp+11.06f,v/3.1f+warp);
   h+=open*strong*.13f*(a+.9f*std::max(0.f,a-b)*3)*keep(3);
   // Sastrugi: ridges along the wind with broken, undercut noses, in patches.
   float patch=step(-.12f,.30f,n.fractal(x/19+7,y/19,3));
   if(patch>0&&open>0){
     float w=.22f*n(u/3.1f,v/1.4f+4),r=ridge(n(u/2.3f+w,v/.52f+1.3f*w)),q=ridge(n(u/.85f+w+9,v/.21f+2*w)),nose=step(-.05f,.20f,n(u/1.2f+31,v/.6f+w));
     h+=open*strong*patch*(.055f*r*nose*keep(.5f)+.016f*q*nose*keep(.2f));
   }
   // Ripples across the wind where the snow is loose.
   float loose=(1-patch)*step(.10f,.45f,n.fractal(x/5+17,y/5,2));
   if(loose>0&&open>0)h+=open*strong*loose*.0030f*std::sin(6.2832f*(u/.16f+1.2f*n(u/.7f,v/.35f)))*keep(.16f);
   // Pillows over stones, stumps and fallen branches.
   h+=(.25f+.75f*wood)*.09f*depth*(n.fractal(x/1.7f+2,y/1.7f,2)+.6f*std::max(0.f,n(x/.9f,y/.9f+8)))*keep(1);
   h+=.0022f*n.fractal(x*13,y*13,3)*keep(.05f);
   if(auto f=at.find(key(std::floor(x/CELL),std::floor(y/CELL)));f!=at.end())for(int k:f->second){const Well &w=wells[k];float d=std::hypot(x-w.x,y-w.y)/w.wide;h+=w.deep*depth*(.30f*std::exp(-sq((d-1.15f)/.35f))-std::exp(-sq(d/.62f)));}
   return h;
 }
};
// Share of the sunlit brightness that single crystals add in a patch of the size of a pixel. Plates of 1 mm, a million per square meter.
inline float sparkle(float x,float y,float foot,float size,uint32_t seed){
 if(foot>.06f)return 0;
 foot=std::exp2(std::floor(std::log2(foot)+.5f)); // Fixed cells, or a flash would smear along the line of sight.
 int i=std::floor(x/foot),j=std::floor(y/foot);uint32_t h=scramble(uint32_t(i)*73856093u^uint32_t(j)*19349663u,seed);
 float chance=1e6f*foot*foot*sq(size)/8;return unit(h)<chance?std::min(12.f,.05f/sq(size)*1e-6f/(foot*foot)*(.3f+1.4f*unit(scramble(h,5)))):0;
}
}
