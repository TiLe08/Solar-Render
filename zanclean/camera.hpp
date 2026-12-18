#include "canyon.hpp"
namespace noto {
void setup(){
 W=readnum();H=readnum();spp=readnum();
 camU=readnum();camV=readnum();double height=readnum();
 ang=readnum()*rad; pitch=readnum()*rad; hfov=readnum()*rad;
 double az=readnum()*rad,el=readnum()*rad;
 sun={cos(az)*cos(el),-sin(az)*cos(el),sin(el)};
 U0=readnum();H0=readnum();leftBank=readnum();rightBank=readnum();G=readnum();
 for(int n=readnum();n>0;n--)rim.push_back({readnum(),readnum()});
 for(int n=readnum();n>0;n--)line.push_back({readnum(),readnum()});
 seed=345;for(int i=0;i<1024*1024;i++)lut[i]=2*rnd(i)-1;
 camera={camU,-camV,rock(camU,camV)+height};
 forward={-sin(ang)*cos(pitch),-cos(ang)*cos(pitch),sin(pitch)};
 right=cross(forward,Z).unit();top=cross(right,forward);
 px=2*tan(hfov/2)/W;
}
void audit(bool terrain){
 // Unchanged mesh and pinhole. Count first hits down rays to the upper
 // water surface for a regularly sampled series of cross-stream points.
 double Q=0,mint=1e6,maxt=0,maxv=0,vmin=1e6;
 if(terrain)printf("{\"terrain_sightlines\":[");else printf(",\"eye_relative_to_crest_m\":%.3f,\"triangles\":%zu,\"geometry\":[",camera.z,tt.size());
 for(int row=0;row<4;row++){
  int count=0,framed=0,clear=0,flowing=0,visible=0;double x0=1e5,x1=-1e5,y0=1e5,y1=-1e5;
  for(int j=0;j<381;j++){
    double v=mix(leftBank,rightBank,(j+.5)/381.),s=headSpeed(v),t=fallTime(v);
    if(!row&&wet(v,0)){
      Q+=s*thickness(v)*(rightBank-leftBank)/381.;
      mint=min(mint,t);maxt=max(maxt,t);maxv=max(maxv,s);vmin=min(vmin,s);
    }
    double dx=s*t*(row==0?0:row==1?.69:row==2?.973:1.);
    V p={lip(v)+dx,-v,row==3?pool(lip(v)+dx,v):water(lip(v)+dx,v)},d=p-camera;
    double z=d.dot(forward),x=W/2.+d.dot(right)/(z*px),y=H/2.-d.dot(top)/(z*px);
    x0=min(x0,x);y0=min(y0,y);x1=max(x1,x);y1=max(y1,y);count++;
    if(x>=0&&y>=0&&x<W&&y<H&&z>0){
      framed++;
      bool open=!blocked(camera,d.unit(),d.len()-5,.004);
      if(open)clear++;
      if(wet(v,dx)&&wet(v,0)){flowing++;if(open)visible++;}
    }
  }
  printf("%s{\"flight_fraction\":%.3f,\"samples\":%d,\"in_frame\":%d,\"clear_to_5m\":%d,\"wet_in_frame\":%d,\"wet_clear\":%d,\"bounds_px\":[%.2f,%.2f,%.2f,%.2f]}",row?",":"",row==0?0:row==1?.69:row==2?.973:1.,count,framed,clear,flowing,visible,x0,y0,x1,y1);
 }
 if(terrain){printf("]");return;} printf("],\"Q_m3_s\":%.1f,\"t_range_s\":[%.2f,%.2f],\"speed_range_m_s\":[%.2f,%.2f]}\n",Q,mint,maxt,vmin,maxv);fflush(stdout);
}
}
