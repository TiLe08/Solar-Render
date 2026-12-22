#include "../../engine/closeup/camera.hpp"
#include "../../engine/closeup/ice.hpp"
#include "../../bodies/enceladus/jets.hpp"
#include <cassert>
int main(){
    initialize(320,1,260);
    // Centers of all four source curves must lie in the terrain grooves.
    for(int r=0;r<4;r++)for(int k=-67;k<=67;k++){
        V p=polar::plane(k,polar::axis(k,r));
        auto loc=polar::locate(p.x,p.y);
        assert(abs(loc.dist)<1.e-8 && abs(loc.u-k)<1.e-8 && loc.row==r);
    }
    cam.aim({0,0,0},0,0,0,40);
    vector<float> z(W*H,100.);
    thin::Projector near,far;
    near.add({0,50,0},.2,1.,z);
    far.add({0,150,0},.2,1.,z);
    double total=0;
    for(int i=0;i<W;i++)for(int j=0;j<H;j++){
        assert(far.get(i,j)==0);
        total+=near.get(i,j);
    }
    assert(abs(total*sq(50*px)-1)<.01);
    ice::setup(ice::ENCELADUS,9,-2,22,40);
    auto image=jets::render();
    double lo=1e10,hi=0;
    for(V p:image){
        for(double c:{p.x,p.y,p.z}){
            assert(isfinite(c)&&c>=0);
            lo=min(lo,c);hi=max(hi,c);
        }
    }
    assert(hi>.05&&hi<40.&&lo<.001);
}
