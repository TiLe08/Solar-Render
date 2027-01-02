"""The light tracer for mineral haze against cases with a known answer."""
import copy
import json
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from engine import mist


class Mist(unittest.TestCase):
    def setUp(self):
        self.m = copy.deepcopy(mist.world('hat-p-7-b')[0])

    def test_furnace(self):
        # Inside an even oven nothing can be told apart: light lost and scattered is replaced by heat, whatever the grains are.
        self.m.update(temperature=[[1, 1600], [1e-5, 1600]], star_k=50)
        pic, *_ = mist.trace(self.m, mist.sun(45, -84), dict(az=90, el=-60, hfov=30), 24, 16, 60, .05)
        wave = mist.FINE
        want = ((wave/550.)**-5/np.expm1(1.4387769e7/(wave*1600)))@mist.color()/mist.NW
        np.testing.assert_allclose(pic.mean((0, 1))[:2], want[:2], rtol=.05)

    def test_star(self):
        # Above all air the disk has its true size, a darker rim, and a black sky beside it.
        pic, _, star, _ = mist.trace(self.m, mist.sun(0, 0), dict(az=0, el=89, hfov=40), 81, 81, 12, 1.2e-5)
        seen = star@mist.EYE
        step = 2*np.tan(np.radians(20))/81
        wide = np.degrees(2*np.arctan(np.sqrt((seen > 0).sum()/np.pi)*step))
        self.assertAlmostEqual(wide, 2*np.degrees(np.arcsin(1/4.1502)), delta=.7)
        self.assertLess(seen[40, 14], .8*seen[40, 40])
        self.assertLess((pic@mist.EYE).max(), 1e-3*seen.max())

    def test_profile(self):
        z, p, t = mist.profile(self.m)
        h = mist.K*t/(self.m['molar_mass_g']*mist.AMU*self.m['gravity'])
        np.testing.assert_allclose(-np.diff(np.log(p))/np.diff(z), 1/h[:-1], rtol=.02)

    def test_minerals_are_solid(self):
        bar, kelvin = np.array(self.m['temperature']).T
        for name, span in (('corundum', (.0005, .1)), ('forsterite', (.01, .1)), ('iron', (.01, .1))):
            x = np.linspace(*np.log10(span), 30)
            a, b, c = self.m['condensation'][name]
            self.assertTrue(np.all(np.interp(-x, -np.log10(bar), kelvin) < 1e4/(a+b*x+c*x*x)), name)

    def test_clear_grains_scatter(self):
        _, albedo, phase, n = mist.grains(1., 1.5, (('corundum', 1),))
        self.assertGreater(albedo.min(), .999)
        self.assertAlmostEqual(float(n[5].real), 1.77, delta=.01)
        _, dark, _, _ = mist.grains(1., 1.5, (('iron', 1),))
        self.assertLess(dark.max(), .8)

    def test_quiet(self):
        # Grain goes, relief known to the guide stays, and light is neither made nor lost.
        rng = np.random.default_rng(3)
        row = np.arange(90)[:, None]*np.ones(160)
        ground = (row > 40).astype(float)
        light = ground*(1+.5*np.sin(row*.9))
        true = (.3+.5*light)[..., None]*np.ones(3)
        noisy = true*rng.gamma(1/2., 2., (90, 160, 3))
        out = mist.quiet(noisy, true**2*2, np.stack([light, ground], -1))
        np.testing.assert_allclose(out.mean((0, 1)), noisy.mean((0, 1)), rtol=.03)
        lower = slice(50, 85)
        self.assertLess(np.std((out-true)[lower]), .15*np.std((noisy-true)[lower]))
        crest = out[lower].mean((1, 2))
        self.assertGreater(np.ptp(crest), .8*np.ptp(true[lower].mean((1, 2))))

    def test_view_is_open(self):
        # The upper haze must not hide the clouds below the camera, and the camera stands above them.
        q = json.loads((ROOT/'library/expeditions/corundum-haze.json').read_text())
        _, facts = mist.state(self.m)
        self.assertLess(q['eye_bar'], facts['one_bar'])
        self.assertLess(facts['tau_at'](q['eye_bar']), .1)

    def test_bad_input(self):
        with self.assertRaises(ValueError):
            mist.resolve(dict(flight='hat-p-7-b', mist=True, eye_bar=5))
        with self.assertRaises(ValueError):
            mist.resolve(dict(flight='hd-189733-b', mist=True))


if __name__ == '__main__':
    unittest.main()
