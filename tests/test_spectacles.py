"""Comets, aurora, plumes, zodiacal light and black holes against numbers from outside the toolkit."""
import unittest

import numpy as np

from black_holes.portrait import portrait
from engine import aurora, library, ovals, plume
from observations import comets, earth, zodiacal


class Spectacles(unittest.TestCase):
    def test_library(self):
        for kind, name, check in library.entries():
            if kind in ('comet', 'aurora', 'plume', 'hole', 'giant aurora'):
                with self.subTest(name=name):
                    self.assertTrue(check(name))

    def test_shadow(self):
        """Edges of the shadow: 27^.5 without spin, -2 and +7 for the fastest spin seen from its equator."""
        n, px = 200, 16/5000/200
        for spin, left, right in ((0., -27**.5, 27**.5), (.998, -2.1, 7.)):
            hole = dict(kind='bare', spin=spin, tilt=90., distance=5000.)
            dark = portrait.trace(hole, (n, n), px, 1, 1)[2] < .5
            x = np.where(dark.any(0))[0]
            self.assertAlmostEqual((x[0]-n/2)*px*5000, left, delta=.12)
            self.assertAlmostEqual((x[-1]+1-n/2)*px*5000, right, delta=.12)

    def test_disk_heat(self):
        """All energy lost on the way to the last orbit leaves the disk as light."""
        self.assertAlmostEqual(portrait.innermost(0.)[0], 6.)
        r = np.geomspace(6.0001, 1e6, 200000)
        light = portrait.flux(r, .001)*4*np.pi*r*(1-2/r)/np.sqrt(1-3/r)  # Seen from far away.
        self.assertAlmostEqual(((light[1:]+light[:-1])/2*np.diff(r)).sum(), 1-(8/9)**.5, delta=.0003)

    def test_comet_place(self):
        """Position of Hale-Bopp at its perihelion keeps the energy and distance of its orbit."""
        o = comets.comets()['hale-bopp']['orbit']
        for days in (0, 40, -90):
            p, v = comets.kepler(o, o['perihelion_jd']+days)
            r = np.linalg.norm(p)
            self.assertAlmostEqual(v@v/2-comets.MU/r, -comets.MU*(1-o['e'])/2/o['q_au'], delta=1e-10)
            self.assertGreaterEqual(r, o['q_au']*(1-1e-9))

    def test_zodiacal_light(self):
        """Leinert et al. 1998, table 16, in tenth-magnitude stars per square degree, on the ecliptic."""
        eye = np.array([1., 0., 0.])  # The same direction in both systems.
        for away, value in ((60, 395), (90, 202), (120, 147), (180, 180)):
            a = np.radians(away)
            d = np.array([[-np.cos(a), np.sin(a), 0.]])@zodiacal.ECLIPTIC
            with self.subTest(away=away):
                self.assertAlmostEqual(float(np.ravel(zodiacal.light(eye, d))[0])/value, 1, delta=.3)

    def test_field_of_jupiter(self):
        """Strength at the clouds, Connerney et al. 2018: 4.2 gauss at the equator on average, up to 20 in the north."""
        lat, east = np.meshgrid(np.radians(np.arange(-88, 89, 4.)), np.radians(np.arange(0, 360, 4.)), indexing='ij')
        d = np.stack([np.cos(lat)*np.cos(east), np.cos(lat)*np.sin(east), np.sin(lat)], -1)
        flat = np.array([1, 1, 1/(1-.06487)])
        x = d/np.sqrt(((d*flat)**2).sum(-1, keepdims=True))
        strength = np.linalg.norm(ovals.field(x.reshape(-1, 3), ovals.preset('jupiter')['field']), axis=-1).reshape(lat.shape)/1e5
        self.assertAlmostEqual(strength.max(), 20, delta=1.5)
        self.assertGreater(np.degrees(lat.ravel()[strength.argmax()]), 30)

    def test_oval_of_jupiter(self):
        """Centers of the ovals in Hubble pictures: about 74 N 185 W and 82 S 32 W."""
        p = ovals.preset('jupiter')
        for side, lat, west in ((1, 74, 185), (-1, -82, 32)):
            xy = np.asarray(ovals.contour(p, side, .06487))
            self.assertEqual(xy.shape, (720, 2))
            x, y = np.radians((xy.max(0)+xy.min(0))/2)
            v = np.array([x, y, side*np.sqrt(max(0, 1-x*x-y*y))])
            a, b = np.radians(lat), np.radians(-west)
            truth = np.array([np.cos(a)*np.cos(b), np.cos(a)*np.sin(b), np.sin(a)])
            with self.subTest(side=side):
                self.assertLess(np.degrees(np.arccos(v@truth/np.linalg.norm(v))), 7)

    def test_winter_fill(self):
        """Ground that clouds hid looks like its snowy neighbors. A summer scene stays as it is."""
        n = 120
        def level():
            return dict(z=np.full((n, n), 50., 'f'), cover=np.full((n, n), 30, 'u1'), step=10., rgb=np.full((n, n, 3), (.05, .08, .03), 'f'))
        ok = np.ones((n, n), bool)
        ok[40:70, 40:70] = False
        snowy = np.where(ok[..., None], np.float32([.8, .8, .82]), np.float32([.05, .08, .03]))
        c, share = earth.winter(snowy.copy(), level(), ok)
        self.assertGreater(c[45:65, 45:65].min(), .5)
        self.assertAlmostEqual(share, 1)
        green = np.full((n, n, 3), (.05, .08, .03), 'f')
        c, share = earth.winter(green.copy(), level(), ok)
        self.assertTrue((c == green).all())
        self.assertEqual(share, 0)

    def test_jet(self):
        """The jet that comes closer is brighter. Slow jets look alike from the edge."""
        hole = dict(kind='radio gas', spin=.5, distance=2000., gas=dict(thickness=.3, slope=5, rough=0),
                    jet=dict(width=4, length=200, brightness=1, speed=.9))
        def halves(tilt):
            light = portrait.trace(dict(hole, tilt=tilt), (60, 60), 200/2000/60, 1, 1)[0][..., 0]
            return light[:22].sum(), light[-22:].sum()
        up, down = halves(50.)
        self.assertGreater(up, 5*down)
        up, down = halves(90.)
        self.assertAlmostEqual(up/down, 1, delta=.5)

    def test_wrong_input(self):
        for wrong in (lambda: aurora.preset('nothing'), lambda: aurora.preset('curtains,x'), lambda: plume.check('pele', 602),
                      lambda: portrait.render('nothing'),
                      lambda: ovals.check('jupiter', 699), lambda: ovals.check(dict(name='jupiter', light='radio'), 599),
                      lambda: portrait.check(dict(portrait.holes()['gaia-bh1'], jet={}))):
            with self.assertRaises(ValueError):
                wrong()


if __name__ == '__main__':
    unittest.main()
