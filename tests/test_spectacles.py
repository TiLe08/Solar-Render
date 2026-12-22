"""Comets, aurora, plumes, zodiacal light and black holes against numbers from outside the toolkit."""
import unittest

import numpy as np

from black_holes.portrait import portrait
from engine import aurora, library, plume
from observations import comets, zodiacal


class Spectacles(unittest.TestCase):
    def test_library(self):
        for kind, name, check in library.entries():
            if kind in ('comet', 'aurora', 'plume', 'hole'):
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

    def test_wrong_input(self):
        for wrong in (lambda: aurora.preset('nothing'), lambda: aurora.preset('curtains,x'), lambda: plume.check('pele', 602),
                      lambda: portrait.render('nothing')):
            with self.assertRaises(ValueError):
                wrong()


if __name__ == '__main__':
    unittest.main()
