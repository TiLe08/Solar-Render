// Local, steady open-channel approximation. SI section data come from zeel.py.
struct Reach {
 struct Row { float depth, speed, froude, tangent, grade; };
 vector<Row> section;
 float start=0, spacing=1;
 Row at(float y)const{
   float r=clamp((y-start)/spacing,0.f,float(section.size()-1));
   int i=int(r);auto a=section[i],b=section[min(i+1,int(section.size()-1))];
   auto f=[&](float x,float z){return mix(x,z,r-i);};
   return {f(a.depth,b.depth),f(a.speed,b.speed),f(a.froude,b.froude),f(a.tangent,b.tangent),f(a.grade,b.grade)};
 }
 float displacement(float x,float y,float cell)const{
   auto a=at(y);float eddy=noise.fractal(x*.22f,y*.22f,3);
   float rapid=step(.38f,1.08f,a.froude+.32f*eddy);
   float l=clamp(2.f*a.depth,.45f,4.f),u=(y+eddy*.7f)/l,v=x/l;
   float phase=6.283185f*(u+.48f*noise.fractal(v*.81f,u*.64f,3));
   float near=step(100,77,abs(x))*step(175,140,abs(y))*step(.7f,.25f,cell);
   return near*rapid*(.038f*l*sin(phase)+.12f*eddy+.056f*noise.fractal(x*1.6f,y*1.6f,3));
 }
 // Filter unresolved roughness into slope variance for the Fresnel sampler.
 // Riffles and entrained air are a visual closure, not a free-surface solve.
 void riffles(V p,float foot,V &slope,float &rest,float &foam,V &albedo)const{
   auto a=at(p.y);
   if(a.depth<=0)return;
   float t=a.tangent,k=1/hypot(1.f,t);
   V along{t*k,k,0},across{k,-t*k,0};
   float eddy=noise.fractal(p.x*.22f,p.y*.22f,3);
   float rapid=step(.38f,1.08f,a.froude+.32f*eddy);
   float l=clamp(2.f*a.depth,.45f,4.f);
   float u=(p.y+eddy*.7f)/l,v=p.x/l;
   float phase=6.283185f*(u+.48f*noise.fractal(v*.81f,u*.64f,3));
   float roll=sin(phase),fine=noise.fractal(p.x*1.6f,p.y*1.6f,3);
   float strength=(.025f+.23f*rapid)*min(1.3f,a.speed*.55f);
   float resolved=step(.58f,.10f,foot/l);
   slope=slope+along*(a.grade+resolved*strength*(roll+.36f*fine))
              +across*(resolved*strength*(.65f*eddy+.45f*fine));
   rest+=sq(strength)*(.16f+.57f*(1-resolved*resolved));
   float lace=noise.fractal(p.x*4.f,p.y*2.7f,3)*step(.45f,.04f,foot);
   foam=rapid*step(.40f,1.06f,.22f*cos(phase)+.37f*roll+1.10f*fine+.77f*lace+.47f*rapid);
   float depth=a.depth*(.90f+.35f*eddy);
   V water{.009f,.042f,.048f},bed{.103f,.092f,.068f};
   V trans{exp(-1.6f*depth),exp(-.65f*depth),exp(-.51f*depth)};
   albedo=water+(bed-water)*trans;
 }
};

// Finite jet with condensed droplets advected by the same wind as the clouds.
// Integrate extinction to the first solid hit. The pool is at local z=0.
struct Jet {
 V base,wind,skyLight,beam,light;
 float speed=0,g=9.81f;
 V scatter(V eye,V ray,float far,V behind,float jitter)const{
   // Intersect a finite plume on both direct and reflected paths.
   float lo=0,hi=far;
   auto slab=[&](float start,float dir,float half){
     if(abs(dir)<1.e-6f)return abs(start)<half;
     float a=(-half-start)/dir,b=(half-start)/dir;
     lo=max(lo,min(a,b));hi=min(hi,max(a,b));return hi>lo;
   };
   V start=eye-base;
   if(!slab(start.x,ray.x,32)||!slab(start.y,ray.y,22)||!slab(start.z-17.5f,ray.z,17.5f))return behind;
   float mu=light.dot(ray),asym=.67f;
   float phase=(1-asym*asym)/pow(1+asym*asym-2*asym*mu,1.5f);
   float apex=.5f*speed*speed/g,tau=0;
   // A narrow jet and a billowing, rising condensate plume have different ages.
   for(float t=lo+.20f*jitter;t<hi;t+=.20f){
     V p=eye+ray*t-base;if(p.z<=0||p.z>35)continue;
     float height=p.z/apex,age=p.z/5.f;
     V q=p-wind*(age-1.6f*(1-exp(-age/1.6f)));
     float width=.9f+.205f*p.z;
     if(abs(q.x)>width*3.f+2.f&&abs(p.x)>4.f)continue;
     float shape=noise.at(p*.44f)+.52f*noise.at(p*1.1f)+.25f*noise.at(p*2.7f)+.14f*noise.at(p*6.6f);
     float steam=.215f*step(35,12,p.z)*exp(-.55f*(sq(q.x)+sq(q.y))/sq(width))*sat(.58f+shape);
     float ageJet=(speed-sqrt(max(0.f,speed*speed-2*g*p.z)))/g;
     V a=p-wind*(.12f*ageJet*ageJet);
     float spray=exp(-.65f*(sq(a.x)+sq(a.y))/sq(.36f+1.6f*height))
                 *step(1.06f,.76f,height+.15f*shape)*sat(.8f+shape);
     tau+=.20f*(steam+spray*(3.3f-2.f*height));
     if(tau>7)break;
   }
   float trans=exp(-tau);
   V source=skyLight*.82f+beam*(.25f*phase/(1+.38f*tau));
   return behind*trans+source*(1-trans);
 }
};
