#include "camera.hpp"
#include "ice.hpp"
#include "../../bodies/enceladus/jets.hpp"
#include "../../bodies/titan/occultation.hpp"
#include "../../bodies/sun/arcade.hpp"
int main(int argc,char **argv){
    if(argc!=9)return 1;
    string name=argv[1];
    initialize(atoi(argv[2]),atoi(argv[3]),atoi(argv[4]));
    double pitch=atof(argv[5]),roll=atof(argv[6]),angle=atof(argv[7]);
    int level=atoi(argv[8]);
    vector<V> frame;
    if(name=="Pluto"||name=="Miranda"||name=="Enceladus"){
        ice::setup(name=="Pluto"?ice::PLUTO:name=="Miranda"?ice::MIRANDA:ice::ENCELADUS,level,pitch,roll,angle);
        if(name=="Pluto")frame=integrate(ice::plutoRay);
        if(name=="Miranda")frame=integrate(ice::mirandaRay);
        if(name=="Enceladus")frame=jets::render();
    }else if(name=="Titan")frame=limb::render(pitch,roll,angle);
    else if(name=="Sun")frame=loops::render(pitch,roll,angle);
    else return 2;
    vector<float> a;
    a.reserve(W*H*3);
    for(auto c:frame){a.push_back(c.x);a.push_back(c.y);a.push_back(c.z);}
    return fwrite(a.data(),sizeof(float),a.size(),stdout)==a.size()?0:3;
}
