"""Offline checks for the mineral storm, ring scene and bipolar shells."""
import unittest
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import solar
from engine import dust, flight


def shot(name):
    args = solar.parser().parse_args(solar.expand([name]))
    args.name = args.command
    return solar.flight_plan(args, solar.read(args.file) if args.file else None)['flight']


class Cosmos(unittest.TestCase):
    def test_drag_balance(self):
        q = shot('ruby-storm')
        f = q['settling']
        m = flight.world(q['flight'])['condensate']
        r = 1.e-6*m['radius_um']
        density = f['gas_kg_m3']
        speed = f['speed_m_s']
        re = density * 2*r*speed/m['viscosity']
        drag = 6*np.pi*m['viscosity']*r*speed*(1+.15*re**.687)
        weight = 4/3*np.pi*r**3*m['gravity']*(m['grain_density']-density)
        self.assertAlmostEqual(drag/weight, 1)
        self.assertAlmostEqual(f['base_bar'], .057)
        self.assertAlmostEqual(f['drift_m'], f['depth_m']*m['relative_wind_m_s']/speed)
        self.assertLess(f['reynolds'], 800)
        for key in ('viscosity', 'gas_k', 'depth_m', 'radius_um'):
            with self.assertRaises(ValueError):
                flight.settling({**m, key:0}, .057)
        clear = flight.resolve(dict(flight='hat-p-7-b', weather='clear'))
        self.assertNotIn('settling', clear)

    def test_several_storms(self):
        q = shot('ruby-and-sapphire')
        storms = [c for c in q['weather']['clouds'] if c['type'] in ('alumina-front', 'sapphire-front')]
        self.assertEqual(len(storms), 2)
        self.assertAlmostEqual(q['settling']['base_bar'], .06)
        for change in (dict(base_bar=.07), dict(at=None)):  # Another height, or left to chance.
            odd = {k: v for k, v in {'type': 'sapphire-front', 'at': [10, 700], 'base_bar': .06, **change}.items() if v is not None}
            with self.assertRaises(ValueError):
                flight.resolve(dict(flight='hat-p-7-b', weather=dict(clouds=[dict(type='alumina-front', at=[150, 700], base_bar=.06), odd])))

    def test_projected_disk(self):
        cam = dict(az=0, el=0, hfov=60)
        # Integrate radiance times cos(theta) dOmega onto a normal card.
        n = 253
        px = 2*np.tan(np.pi/6)/n
        x = (np.arange(n)-n//2)*px
        cos4 = (1+x*x+x[:,None]**2)**-2
        disk = flight.disk_radiance(cam,[0,1,0],np.radians(26),n,n)
        flux = (disk*cos4[...,None]).sum((0,1))*px**2
        np.testing.assert_allclose(flux, np.pi, rtol=.003)
        self.assertTrue(np.all(disk[n//2,n//2] > disk[n//2,n//2+45]))
        a = np.radians(35)
        limb = flight.disk_radiance(cam,[np.sin(a),np.cos(a),0],np.radians(26),n,n)
        self.assertGreater(limb[:,-1].max(), 0)
        self.assertEqual(limb[:,:n//2].max(), 0)
        self.assertEqual(flight.disk_radiance(cam,[0,-1,0],.1,n,n), 0)

    def test_manual_light(self):
        self.assertEqual(shot('ring-break')['sun']['distance_au'],9.55)
        for case in (dict(flight='saturn'),dict(flight='hat-p-7-b',light=[10,20])):
            with self.assertRaises(ValueError):
                flight.resolve(dict(case,light_distance_au=2.))

    def test_flight_inputs(self):
        ruby = set(solar.flight_inputs(shot('ruby-storm')))
        saturn = set(solar.flight_inputs(shot('ring-break')))
        glass = set(solar.flight_inputs(shot('glass-current')))
        self.assertTrue(all((ROOT/f).is_file() for f in ruby | saturn | glass))
        self.assertIn('library/gases/hot-sodium.json', ruby & glass)
        self.assertIn('engine/weather/sky.cpp', ruby & saturn & glass)
        self.assertIn('library/worlds/hat-p-7.json', ruby - saturn - glass)
        self.assertIn('library/clouds/alumina-front.json', ruby - saturn - glass)
        self.assertIn('library/gases/methane.json', saturn - ruby)
        self.assertFalse(any('zeel' in f for f in ruby | saturn | glass))

    def test_hourglass(self):
        state = dust.solve('hourglass', 32, 3)
        self.assertTrue(np.all(state[0] >= 0))
        self.assertGreater(state[-1]['mean_diffuse'], 0)
        light = dust.render(state, 'hourglass', 128, 72, 21)
        self.assertTrue(np.isfinite(light).all())
        self.assertGreater(light.std(), 0)
