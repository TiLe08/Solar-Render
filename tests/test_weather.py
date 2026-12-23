"""Clouds, dust and the computed sky of any world with air."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from engine import aerosol, grown, library, skies
from observations import sky

MARS = json.loads((ROOT/'bodies/mars/body.json').read_text())['air']
EARTH = dict(gas_optical_depth=.097, gas_height_m=8400, ozone_du=300)


class Weather(unittest.TestCase):
    def view(self, el, weather='clear', air=MARS, star=0, look=None):
        with tempfile.TemporaryDirectory() as d:
            q = skies.compute(d, air, 3389500, [(sky.direction(270, el), 1)], dict(az=270, el=el if look is None else look, hfov=60), 96, 64, [.3, .165, .092], weather, star)
            return q, skies.picture(d)

    def test_mie(self):
        # Published efficiencies: Wiscombe 1979 for m=1.5, x=10, and 1.33+1e-5i, x=100.
        self.assertAlmostEqual(aerosol.sphere(10, 1.5+0j, np.array([1.]))[0], 2.881999, 4)
        ext, sca, _ = aerosol.sphere(100, 1.33+1e-5j, np.array([1.]))
        self.assertAlmostEqual(ext, 2.101321, 3)
        self.assertAlmostEqual(sca, 2.096594, 3)

    def test_phase_functions(self):
        d = MARS['dust']
        ext, albedo, phase = aerosol.table(d['radius_um'], d['variance'], d['index'], tuple(map(tuple, d['absorption'])))
        a = np.radians(aerosol.ANGLES)
        np.testing.assert_allclose(2*np.pi*np.trapezoid(phase*np.sin(a), a), 1, atol=1e-6)
        self.assertTrue((np.diff(albedo) > 0).all())  # Iron oxide absorbs blue.
        self.assertGreater(phase[1, 0], 2*phase[9, 0])  # Blue light stays closer to the Sun.

    def test_mars_has_a_tan_day_and_a_blue_sunset(self):
        _, day = self.view(40, look=20)
        r, g, b = day[5, 2, :3]
        self.assertGreater(r, 1.2*b)
        _, dusk = self.view(3)
        r, g, b = dusk[32, 48, :3]
        self.assertGreater(b, 1.15*r)

    def test_dust_dims_the_sun(self):
        calm, _ = self.view(40)
        storm, _ = self.view(40, 'dust-storm')
        self.assertLess(storm['beam'][1], .2*calm['beam'][1])

    def test_star_color(self):
        sun, a = self.view(40, air=EARTH, look=15)
        dwarf, b = self.view(40, air=EARTH, star=3200, look=15)
        self.assertGreater(a[5, 2, 2], 1.5*a[5, 2, 0])
        self.assertGreater(dwarf['beam'][0]/dwarf['beam'][2], 3*sun['beam'][0]/sun['beam'][2])

    def test_clouds_block_what_is_behind(self):
        q, a = self.view(40, dict(clouds=[dict(type='cumulus', cover=.4)]), look=20)
        self.assertAlmostEqual(q['cover_0'], .4, delta=.05)
        self.assertLess(a[..., 3].min(), .05)
        self.assertTrue(np.isfinite(a).all())

    def test_matter_colors_a_cloud(self):
        gray = dict(type='stratus', cover=1, thickness_m=600)
        white, a = self.view(40, dict(clouds=[gray]), air=EARTH, look=30)
        gold, b = self.view(40, dict(clouds=[dict(gray, color=[.99, .94, .8])]), air=EARTH, look=30)
        ratio = lambda p: p[..., 0].mean()/p[..., 2].mean()
        self.assertGreater(ratio(b), 1.2*ratio(a))

    def test_library(self):
        for name in skies.names():
            skies.check_type(name)
        for name in skies.names(skies.WEATHER):
            library.check_weather(name)
        for bad in ({'clouds': [{'type': 'nothing'}]}, {'clouds': [{'type': 'cumulus', 'cover': 3}]}, {'clouds': [{'type': 'cumulus', 'shape': 'storm-a'}]}, {'clouds': [{'type': 'cumulonimbus', 'shape': 'none'}]}, {'fog': {}}, {'lightning': {}}, {'lightning': {'flashes': 2.5}}, {'lightning': {'flashes': 1, 'at': [3]}}, {'clouds': [{'type': 'cirrostratus', 'halo': 2}]}, {'dust_optical_depth': 99}, {'color': 'red'}, 'no-such-weather'):
            with self.assertRaises(ValueError):
                skies.check_weather(bad)
        with self.assertRaises(ValueError):
            skies.check_air(dict(gas_optical_depth=.1))

    def test_no_bright_line_over_the_horizon(self):
        """The rows between level and the horizon of a low camera look like the sky just over them."""
        a = json.loads((ROOT/'bodies/mars/body.json').read_text())['air']
        with tempfile.TemporaryDirectory() as t:
            skies.compute(t, a, 6371000, [((-.62, -.1, .78), 1.)], dict(az=250, el=0, hfov=1.), 64, 48, [.1, .1, .1], dict(clouds=[dict(type='cumulus', cover=.2)]), eye=10., spp=2)
            rows = skies.picture(t)[..., 1].mean(1)
        self.assertLess(abs(rows[24:29]/rows[20]-1).max(), .05)

    def test_grown_clouds(self):
        kinds = set()
        for f in grown.GROWN.glob('*.cloud'):
            h, v = grown.read(f)
            kinds.add(h['kind'])
            d, q = v[:h['nz']*h['ny']], v[h['nz']*h['ny']:-h['ny']]
            self.assertGreater((d > 128).mean(), .02, f.name)
            self.assertEqual(int(q[d < (100 if h['kind'] == 'fair' else 87)].max(initial=0)), 0, f.name)  # Water ends two cells outside, five where lobes are added.
            for side in (d.reshape(h['nz'], h['ny'], h['nx'])[:, [0, -1]], d[:, [0, -1]]):
                self.assertLess(side.max(), 130, f.name+' is cut off')
        self.assertEqual(kinds, set(grown.KINDS))
        for i, name in enumerate(grown.shapes('storm')):
            row = skies.layers([dict(type='cumulonimbus', shape=name)], 0.)[0][0]
            self.assertEqual(len(row), 25)
            self.assertEqual(row[15], i+1)
        self.assertEqual(skies.layers([dict(type='cumulonimbus')], 0.)[0][0][15], 0)

    def test_cut_out_a_cloud(self):
        x, y, z = np.meshgrid(*[np.arange(n)*50. for n in (64, 64, 60)], indexing='ij')
        ball = np.where(((x+1500)%3200-1600)**2+(y-1600)**2+(z-1500)**2 < 700**2, .5, 0).transpose(2, 1, 0).astype('f4')  # Across the side of the box.
        try:
            (d, q, rain, start), = grown.cut(ball, 50., 'fair')
        except ImportError:
            self.skipTest('needs scipy')
        self.assertAlmostEqual(d.max(), 700, delta=90)
        self.assertLess(d[:, 0].max(), 0)
        self.assertAlmostEqual((q > 0).sum()*50**3/(4/3*np.pi*700**3), 1, delta=.05)

    def cpp(self, code):
        with tempfile.TemporaryDirectory() as d:
            (Path(d)/'a.cpp').write_text(code)
            subprocess.run(['g++', '-std=c++20', '-O2', '-fopenmp', '-I', str(ROOT/'engine/weather'), d+'/a.cpp', '-o', d+'/a'], check=True)
            return [float(x) for x in subprocess.run([d+'/a'], stdout=subprocess.PIPE, text=True, check=True).stdout.split()]

    def test_halo_ring(self):
        """Ice bends light by at least 21.8 degrees, so the inside of the ring is dark and its rim is red."""
        a = self.cpp('''#include "clouds.hpp"
#include <cstdio>
int main(){float e=.35f;ice::Halo h;h.make({0,std::cos(e),std::sin(e)},.3f,.2f,5);V s{0,std::cos(e),std::sin(e)},u{1,0,0},v{0,-std::sin(e),std::cos(e)};
for(float r:{17.f,21.6f,22.6f,30.f}){V sum{};for(int i=0;i<360;i++){float a=i*PI/180,b=r*PI/180;sum+=h.at(s*std::cos(b)+(u*std::cos(a)+v*std::sin(a))*std::sin(b))*(1/360.f);}printf("%g %g ",sum.x,sum.z);}}''')
        inside, red, blue = a[0]+a[1], a[2]/max(a[3], 1e-9), a[4]+a[5]
        self.assertGreater(blue, 3*inside)
        self.assertGreater(blue, a[6]+a[7])
        self.assertGreater(red, 1.1)

    def test_lightning_brings_its_light(self):
        """The lamps hold the light of the flashes, and the cloud glows near them."""
        storm = dict(clouds=[dict(type='cumulonimbus', shape='storm-a', at=[270, 15], cover=.02, rain_mm_h=40)])
        dark, a = self.view(-14, storm, air=EARTH, look=15)
        lit, b = self.view(-14, dict(storm, lightning=dict(flashes=2, shutter_s=4, at=[270, 14])), air=EARTH, look=15)
        cloud = b[..., 3] < .3
        self.assertGreater(cloud.mean(), .05)
        self.assertGreater(np.percentile(b[cloud, 1], 90), 5*np.percentile(a[cloud, 1], 90))  # The far side stays dark.
        self.assertTrue(np.isfinite(b).all())

    def test_rock_carving(self):
        code = '''#include "%s"
#include <cstdio>
int main(){rock::Style s;double sum=0;float top=0;int bad=0;for(int i=0;i<20000;i++){double x=i*.37,y=i*.11,z=i*.071;float c=rock::carve(x,y,z,.05f,s);bad+=!(c>=0)||c!=rock::carve(x,y,z,.05f,s);sum+=c;top=std::max(top,c);}
printf("%%d %%g %%g %%g",bad,sum/20000,top,rock::DEEPEST*s.block);}''' % (ROOT/'engine/rock/relief.hpp')
        with tempfile.TemporaryDirectory() as d:
            (Path(d)/'a.cpp').write_text(code)
            subprocess.run(['g++', '-std=c++17', '-O2', d+'/a.cpp', '-o', d+'/a'], check=True)
            bad, mean, top, most = map(float, subprocess.run([d+'/a'], stdout=subprocess.PIPE, text=True, check=True).stdout.split())
        self.assertEqual(bad, 0)
        self.assertLess(top, most)
        self.assertGreater(mean, .5)


if __name__ == '__main__':
    unittest.main()
