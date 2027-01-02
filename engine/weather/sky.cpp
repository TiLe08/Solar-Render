// The sky of any world with air: gas, dust, clouds, fog, rain and any star. For renderers that draw the rest.
// Reads settings as "name numbers" lines on standard input and arrays from the folder in argument 1.
// Writes the file "air" into that folder, for engine/weather/layer.hpp. See engine/skies.py.
#include "heaven.hpp"
#include <iostream>
#include <map>
#include <sstream>
using namespace std;
map<string,vector<double>> conf;
double num(const string &k,double other){auto i=conf.find(k);return i==conf.end()||i->second.empty()?other:i->second[0];}
V vec(const string &k){auto &q=conf[k];return q.size()<3?V{}:V{float(q[0]),float(q[1]),float(q[2])};}
int main(int argc,char**argv){
 if(argc!=2)return 1;
 string line;while(getline(cin,line)){istringstream s(line);string k;double v;if(!(s>>k))continue;auto &q=conf[k];while(s>>v)q.push_back(v);}
 auto floats=[&](const string &k){auto &q=conf[k];return vector<float>(q.begin(),q.end());};
 int W=num("width",640),H=num("height",512),spp=num("spp",4);uint32_t seed=num("seed",84);
 float az=num("az",0)*PI/180,el=num("el",0)*PI/180,px=2*tan(num("hfov",60)*PI/360)/W;
 Noise noise;noise.make(scramble(seed,1));air::Air air;clouds::Sky deck;low::Air damp;weather::Heaven heaven;V eye{0,0,float(num("eye",2))};
 air::Setup a;a.radius=num("radius",6371000);a.aod=num("dust",0);a.haze=num("dust_height",1500);a.scale=num("gas_height",8400);a.rayleigh=max(1e-12,num("gas",0));
 a.ozone=num("ozone",0);a.top=num("top",100000);a.absorber=floats("absorber");a.cold=num("cold",1e9);a.above=num("above",1);a.star=num("star",0);a.soil=vec("soil");a.extinction=floats("extinction");a.albedo=floats("albedo");a.phase=floats("phase");a.angles=floats("angles");
 a.disk=num("star_disk",a.disk);
 air.init(a);
 const bool abyss=num("abyss",0)>0;vector<air::Source> sources;{auto &q=conf["sources"];for(size_t i=0;i+3<q.size();i+=4)sources.push_back({V{float(q[i]),float(q[i+1]),float(q[i+2])}.unit(),float(q[i+3])});}
 float wind=num("wind",4),from=num("wind_from",270)*PI/180;V blow{-sin(from),-cos(from),0};
 deck.R=a.radius;deck.src=sources;deck.a=&air;deck.pixel=px;deck.wind=blow;deck.speed=wind;damp.sky=&deck;damp.blow=blow;deck.read(conf["clouds"]);deck.open(string(argv[1])+"/grown");
 if(auto &f=conf["fall"];f.size()==3)deck.fall={float(f[0]),float(f[1]),float(f[2])};
 if(auto &t=conf["thermal"];t.size()==3&&a.star>0){
   // Ratio B_lambda(T)/B_lambda(star) relative to a white Lambertian
   // card at normal incidence. The illuminated stellar disk subtends
   // projected solid angle pi sin^2(alpha).
   deck.topOfAir=a.top;
   for(int k=0;k<=256;k++){
     double temp=max(t[2],t[0]-t[1]*a.top*k/(256*a.scale));
     air::S ratio{};
     for(int i=0;i<air::NL;i++){
       double x=1.4387769e7/air::wave(i);
       ratio[i]=expm1(x/a.star)/expm1(x/temp)/sq(sin(.5*a.disk));
     }
     deck.emission.push_back(air.rgb(ratio));
   }
 }
 {auto &q=conf["fog"];if(q.size()==4)damp.fog={float(q[0]),float(q[1]),float(q[2]),float(q[3])};}
 if(auto &q=conf["lightning"];q.size()>=5)heaven.strike=[&]{heaven.storm.make(deck,int(q[0]),float(q[1]),{float(q[2]),float(q[3]),0},{sin(az),cos(az),0},scramble(seed,71),[](float,float){return 0.f;},float(q[4]),q.size()>5?float(q[5]):0,eye.z);};
 heaven.make(air,deck,damp,noise,scramble(seed,9),eye,sources,a.soil,[](V){return V{};},{});
 V F{sin(az)*cos(el),cos(az)*cos(el),sin(el)},right{cos(az),-sin(az),0},up=right.cross(F);
 auto aim=[&](float x,float y){return (F+right*((x-.5f*W)*px)+up*((.5f*H-y)*px)).unit();};
 heaven.far=abyss;heaven.frame(air,eye,sources,W,H,aim);
 // Inside a giant planet the air on the way lies partly in the shadow of clouds: shafts of light. The stops of the veil cut
 // the way into pieces, and each gets the light that reaches it. The shafts are soft, so the coarse grid of the veil serves.
 bool shafts=abyss&&!deck.layers.empty();
 if(shafts){weather::Veil &v=heaven.veil;
   #pragma omp parallel for schedule(dynamic,2)
   for(int j=0;j<v.gh;j++)for(int i=0;i<v.gw;i++){
     Rng r{scramble(j*v.gw+i,seed+3)};V sofar{},last{};
     for(int k=0;k<v.n;k++){
       V &here=v.light[(size_t(j)*v.gw+i)*v.n+k],more=here-last;last=here;
       float from=k?v.stops[k-1]:0,to=v.stops[k];V see{};int m=to>8000?8:to>1500?3:1;
       for(int c=0;c<m;c++){
         V p=eye+aim((i+r()-.5f)*8,(j+r()-.5f)*8)*min(4e6f,from+(to-from)*(c+r())/m);float tau=sources.empty()?0:deck.shade(p,0),a,b,g=exp(-tau);V stain;deck.lids(p,a,b,stain);
         see+=stain*((g+(1-g)*.55f/(1+.11f*min(tau,2.4f*a)))/m);}
       sofar+=more*see;here=sofar;}
   }
 }
 // The picture: light added by air and clouds in front of the open sky, and the share of light from beyond that gets through.
 vector<float> sky(size_t(W)*H*6);double cloudy=0;
 vector<float> rays(size_t(W)*H,0);
 // more: rays on top of those the pixel has already, 0 for the first time.
 auto trace=[&](int i,int j,int more=0){
   V sum{},gate{};Rng r{scramble(j*W+i,seed+(more?17:0))};int n=more?more:heaven.weather?max(1,min(8,spp)):1;float a0=r(),b0=r(),c0=r();auto spread=[](float x){return x-floor(x);};
   float one=0,two=0,hidden=0;int done=0; // Mean and spread of brightness: a pixel that is smooth already gets no more rays.
   for(int q=0;q<n;q++){
     float u=n>1?spread(a0+q*.7548777f):.5f,v=n>1?spread(b0+q*.5698403f):.5f,start=spread(c0+q*.6180340f); // Evenly spread, so fewer rays serve.
V d=aim(i+u,j+v),L,T;heaven.veil.find(i+u,j+v,1e7f,L,T);
     // Inside a giant planet the view down ends in the glow of deeper air, which lies in the shade of the clouds too.
     float low=0;bool down=abyss&&d.z<0&&deck.ring(eye.z,d,0,low);float dim=1;if(down){L+=T*(heaven.dome.under+deck.thermal(0));T={};}
     auto in=[&](const clouds::Result &c){ // Something at c.far that lets part of the light through.
       if(c.through>=.9999f)return;V l,k;heaven.veil.find(i+u,j+v,c.far,l,k);float g=shafts?1:mix(heaven.gloom,dim,c.through);
       V rest=L-l;L=l*g+k*c.light+V{max(0.f,rest.x),max(0.f,rest.y),max(0.f,rest.z)}*(c.through*dim);dim=1;T=T*c.through;hidden+=1-c.through;};
     if(!deck.layers.empty())in(deck.march(eye,d,1e9,start,2));
     if(heaven.falling)in(damp.march(eye,d,1e9,r()));
     V got=L*dim;sum+=got;done++;float y=got.dot({.2126f,.7152f,.0722f});one+=y;two+=y*y;gate+=T*air.tint; // The disk of the star, drawn white by the renderer, gets its color here.
     if(!more&&done>=3&&done<n){float mean=one/done,error=sqrt(max(0.f,two/done-mean*mean)/(done-1));if(error<.012f*mean)break;}
   }
   size_t at=size_t(j)*W+i;float *o=&sky[at*6],had=more?rays[at]:0,all=had+done,add[6]={sum.x,sum.y,sum.z,gate.x,gate.y,gate.z};
   for(int k=0;k<6;k++)o[k]=(o[k]*had+add[k])/all;
   rays[at]=all;
   return hidden/done;
 };
 // Large pictures of soft clouds: every fourth pixel first. Where its neighbors agree, the pixels between them need no rays.
 int gap=abyss&&W>=1000?2:1;vector<float> seen(size_t(W)*H,0);
 #pragma omp parallel for schedule(dynamic,2)
 for(int j=0;j<H;j+=gap)for(int i=0;i<W;i+=gap)seen[size_t(j)*W+i]=trace(i,j);
 if(gap>1){
   #pragma omp parallel for schedule(dynamic,2)
   for(int j=0;j<H;j++)for(int i=0;i<W;i++){
     if(i%2==0&&j%2==0)continue;
     int a=i-i%2,b=i%2?a+2:a,c=j-j%2,d=j%2?c+2:c;size_t at=size_t(j)*W+i;
     if(b>=W||d>=H){seen[at]=trace(i,j);continue;}
     size_t from[4]={size_t(c)*W+a,size_t(c)*W+b,size_t(d)*W+a,size_t(d)*W+b};bool same=true;
     for(int k=0;k<6&&same;k++){float lo=1e30f,hi=0;for(size_t q:from){lo=min(lo,sky[q*6+k]);hi=max(hi,sky[q*6+k]);}same=hi-lo<=.03f*hi+(k<3?0:.002f);}
     if(!same){seen[at]=trace(i,j);continue;}
     for(int k=0;k<6;k++){float m=0;for(size_t q:from)m+=.25f*sky[q*6+k];sky[at*6+k]=m;}
     for(size_t q:from)seen[at]+=.25f*seen[q];
   }
 }
 // Edges of far decks are thinner than a pixel. Where a pixel stands out from its neighbors, chance decided, so it gets more rays.
 if(heaven.weather&&spp>=3){
   auto light=[&](int i,int j){const float *o=&sky[(size_t(j)*W+i)*6];return .2126f*o[0]+.7152f*o[1]+.0722f*o[2];};
   for(int round=0;round<2;round++){
     vector<int> odd;
     for(int j=1;j<H-1;j++)for(int i=1;i<W-1;i++){
       float n[8];int k=0;for(int b=-1;b<2;b++)for(int a=-1;a<2;a++)if(a||b)n[k++]=light(i+a,j+b);
       sort(n,n+8);float mid=.5f*(n[3]+n[4]);if(abs(light(i,j)-mid)>.03f*mid)odd.push_back(j*W+i);
     }
     #pragma omp parallel for schedule(dynamic,16)
     for(size_t k=0;k<odd.size();k++){int i=odd[k]%W,j=odd[k]/W;if(rays[odd[k]]==0)rays[odd[k]]=1;trace(i,j,round?12:6);}
     printf("odd_%d %.4f\n",round,odd.size()/(double(W)*H));
   }
 }
 for(float q:seen)cloudy+=q;
 heaven.storm.draw(sky,6,W,H,eye,F,right,up,px,[&](V d,float t,float x,float y){
   float k=deck.march(eye,d,t,.5f,1).through;if(heaven.falling)k*=damp.march(eye,d,t,.5f).through;V L,T;heaven.veil.find(x,y,t,L,T);return T*k;});
 // Shade of the clouds on the ground, for the first source.
 constexpr int S=192;const float side=num("shade_m",12000);vector<float> shade(S*S,1);
 if(heaven.weather&&!sources.empty()){
   #pragma omp parallel for
   for(int k=0;k<S*S;k++){V p{((k%S+.5f)/S-.5f)*side,((k/S+.5f)/S-.5f)*side,0};shade[k]=exp(-deck.shade(p,0)-(heaven.falling?damp.toward(p,sources[0].dir):0));}
 }
 V beam=sources.empty()?V{}:air.beam(eye.z,sources[0].dir,sources[0].power),over=heaven.dome.on({0,0,1});
 FILE *f=fopen((string(argv[1])+"/air").c_str(),"wb");if(!f)return 2;
 auto put=[&](const void *p,size_t n){if(fwrite(p,1,n,f)!=n)exit(3);};
 auto all=[&](const vector<V> &v){for(V q:v){float x[3]={q.x,q.y,q.z};put(x,12);}};
 int head[8]={W,H,weather::Dome::w,weather::Dome::h,heaven.veil.gw,heaven.veil.gh,heaven.veil.n,S};put(head,sizeof head);
 float rest[16]={F.x,F.y,F.z,right.x,right.y,right.z,up.x,up.y,up.z,px,beam.x,beam.y,beam.z,side,heaven.gloom,0};put(rest,sizeof rest);
 put(sky.data(),sky.size()*4);all(heaven.dome.a);all({heaven.dome.under});put(heaven.veil.stops.data(),heaven.veil.stops.size()*8);all(heaven.veil.light);all(heaven.veil.pass);put(shade.data(),shade.size()*4);
 if(fclose(f))return 3;
 for(size_t i=0;i<deck.layers.size();i++)printf("cover_%zu %.4f\n",i,deck.layers[i].found);
 printf("beam %.6g %.6g %.6g\nsky_light %.6g %.6g %.6g\ncloud_in_view %.4f\n",beam.x,beam.y,beam.z,over.x,over.y,over.z,cloudy/(double(W)*H));
}
