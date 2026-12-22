"""New ground: grids, stones, settings, and the measured heights below it all."""
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np
from PIL import Image

from engine import place, run, surface
from observations import atlas

ROOT = Path(__file__).resolve().parents[1]
PROGRAM = r'''
#include "engine/rock/pyramid.hpp"
#include "engine/rock/erosion.hpp"
#include "engine/rock/craters.hpp"
#include "engine/rock/landforms.hpp"
#include "engine/rock/stones.hpp"
#include "engine/rock/relief.hpp"
#include <cstdio>
#include <cstdlib>
using namespace terra;
void need(bool ok,const char *what){if(!ok){std::printf("%s\n",what);std::exit(1);}}
int main(){
 auto hill=[](double x,double y){return 30*std::sin(x/90)*std::cos(y/70)+.02*x;};
 Pyramid g;g.build(.05,129,2000,hill,[](auto&,auto*,double,double,double&,double&){});
 // Without invented relief, every grid point holds the measured height.
 for(auto &l:g.levels)for(int j=0;j<l.n;j+=9)for(int i=0;i<l.n;i+=9){
   double x=(i-l.n/2)*l.step,y=(j-l.n/2)*l.step;if(std::max(std::abs(x),std::abs(y))<.85*l.half)need(std::abs(l.z[size_t(j)*l.n+i]-hill(x,y))<1e-3,"measured height changed");}
 // A ray ends on the ground, and nothing stands in its way before that.
 Dice d{5};int hits=0;
 for(int k=0;k<4000;k++){
   double a=d()*TAU,e=-.25+.35*d(),oz=g.height(0,0)+1.7,dx=std::sin(a)*std::cos(e),dy=std::cos(a)*std::cos(e),dz=std::sin(e),t=g.trace(0,0,oz,dx,dy,dz,1e9);
   if(t<0)continue;hits++;
   need(std::abs(oz+dz*t-g.height(dx*t,dy*t))<1e-3+1e-5*t,"ray does not end on the ground");
   for(int s=1;s<40;s++){double q=t*s/40.;need(oz+dz*q>g.height(dx*q,dy*q)-1e-3-1e-5*t,"ray went through a hill");}
 }
 need(hits>1000,"too few rays hit");
 // Stones cover the share of ground that was counted at landing sites, and small ones are more numerous.
 double cover=0;for(double a=.1;a<.8;a*=1.02){double b=a*1.02;cover+=census(a,b,.07,true)*.7*a*b;}
 double q=1.79+.152/.07;need(std::abs(cover/(.07*(std::exp(-q*.1)-std::exp(-q*.8)))-1)<.03,"stones cover the wrong area");
 need(census(.1,.2,.07,true)>census(.4,.5,.07,true),"large rocks outnumber small ones");
 // A stone is hit where it lies, and missed beside it.
 Field f;double kinds[4]={1,1,1,1};f.carve(kinds,3,32);Dice e{9};f.set(4,0,0,P{0,0,1},1.,.2,e,true);f.index();
 auto in=f.trace(0,0,.2,P{1,0,0},100),out=f.trace(0,0,.2,P{0,1,0},100);
 need(in.stone==0&&in.t>3&&in.t<4.6,"stone not hit");need(out.stone<0,"empty ground hit");
 need(std::abs(in.normal.dot(in.normal)-1)<1e-3&&in.normal.x<.3,"stone normal points away");
 for(int k=0;k<20000;k++){
   double x=d()*4e5,y=d()*4e5,z=d()*2000,c=craters(x,y,100,1,7),r=rock::carve(x,y,z,.2,{});
   need(std::isfinite(c)&&c>-25&&c<12,"crater out of range");need(std::isfinite(r)&&r>=0&&r<46*.6,"carve out of range");
   need(std::abs(ripples(x,y,2,1,0,3))<=1&&std::abs(gullies(x,y,20,.6,.2,3))<=2,"stripes out of range");}
 // Landforms of single worlds: finite, within their size, and without steps where nothing should break.
 Lineae net;net.make(100,-50,60000,.75,11);need(net.lines.size()>60,"too few lines on Europa");double tallest=0;
 for(int k=0;k<30000;k++){
   double x=d(-20000,20000),y=d(-20000,20000);auto q=net.at(x,y,2),w=net.at(x+.01,y,2);tallest=std::max(tallest,q.z);
   need(std::isfinite(q.z)&&std::abs(q.z)<=330&&q.stain>=0&&q.stain<=1,"line out of range");need(std::abs(q.z-w.z)<.3,"step in a ridge");
   auto b=chaos(x,y,2600,.9,5,2);need(std::isfinite(b.z)&&b.z>-120&&b.z<420&&b.plain>=0&&b.plain<=1,"ice block out of range");
   auto s=slabs(x*.01,y*.01,.7,5,.008);need(std::isfinite(s.z)&&std::abs(s.z)<2&&s.rock>=0&&s.rock<=1,"slab out of range");
   double z=dunes(x,y,2700,1,0,5);need(z>=0&&z<1.7,"dune out of range");}
 need(tallest>60&&tallest<=330,"ridges have the wrong height");need(net.at(100,-50,2,1).z==0||std::abs(net.at(100,-50,2,1).z)<1e-6,"invented ridge where heights are known");
 std::puts("fine");
}
'''


class GroundTests(unittest.TestCase):
    def test_shapes(self):
        with tempfile.TemporaryDirectory() as d:
            d = Path(d)
            (d/'t.cpp').write_text(PROGRAM)
            subprocess.run(['g++', '-std=c++20', '-O2', '-fopenmp', '-I', str(ROOT), str(d/'t.cpp'), '-o', str(d/'t')], check=True)
            r = subprocess.run([str(d/'t')], capture_output=True, text=True)
            self.assertEqual((r.returncode, r.stdout.strip()), (0, 'fine'))

    def test_settings(self):
        for ground in (dict(material='rock'), dict(material='ice', fragment_density=.2), dict(material='rock', haze=1.9), dict(material='rock', fragment_density=4)):
            s = surface.defaults(ground)
            surface.check(s)
            self.assertEqual(s['gullies'] > 0, 'haze' in ground)
        for bad in (dict(gully=1), dict(stones=2), dict(kinds=[1, 2]), dict(kinds=[0, 0, 0, 0]), dict(colors=[[1, 2, 3]]), dict(cliffs=True), dict(lineae=2), dict(stone_m=[.1, .05]), 3):
            with self.assertRaises(ValueError):
                surface.check(bad)
        self.assertEqual(surface.numbers(None, None, None, None, False, 640, 1, None), [0])

    def test_regions(self):
        titan = atlas.body('titan')
        plain, shore = place.local(titan, [30, 0])[1], place.local(titan, titan['places']['ligeia-shore'])[1]
        self.assertNotIn('liquid', plain)
        self.assertGreater(shore['liquid'], 0)
        self.assertGreater(place.local(titan, titan['places']['belet'])[1]['dunes'], 0)
        self.assertEqual(place.local(atlas.body('moon'), [0, 0])[1], atlas.body('moon').get('surface', {}))

    def test_island_of_heights(self):
        h, gap = np.full((65, 65), 5.), np.ones((65, 65), bool)
        gap[20:40, 20:40] = False
        h[20:40, 20:40] = np.arange(20)[:, None]+100
        full = atlas._onward(np.where(gap, np.nan, h), gap)
        self.assertTrue(np.allclose(full[~gap], h[~gap]))
        self.assertTrue((full > 95).all() and (full < 125).all())
        self.assertLess(abs(np.diff(full, axis=1)).max(), 6)

    def test_render(self):
        job = dict(site='apollo17', width=200, height=140, spp=1, camera=dict(az=12, el=-6, hfov=65), seed=8)
        on = surface.defaults(dict(material='rock'))
        with tempfile.TemporaryDirectory() as d:
            paths = run.run([job, dict(job, surface=on), dict(job, surface=on), dict(job, surface=dict(on, stones=0.))], d)
            old, new, again, bare = [np.asarray(Image.open(p)) for p in paths]
        self.assertTrue(np.array_equal(new, again))
        self.assertGreater(np.mean(np.any(old != new, axis=2)), .2)
        self.assertGreater(np.mean(np.any(bare != new, axis=2)), .002)
        self.assertGreater(new[-40:].mean(), 20)


if __name__ == '__main__':
    unittest.main()
