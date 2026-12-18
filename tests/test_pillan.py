"""Numerical checks that run offline with only the base dependencies."""
import json
from pathlib import Path
import unittest
import numpy as np
from pillan import model, plume
import sky


class PillanTests(unittest.TestCase):
    def test_skin(self):
        temps = model.thermal([0., 1., 5., 37., 600.])
        self.assertAlmostEqual(temps[0], 1650.)
        self.assertTrue(np.all(np.diff(temps) < 0))
        self.assertGreater(temps[3], 1200.)
        self.assertLess(temps[3], 1400.)

    def test_spectrum(self):
        bands = model.radiance(np.arange(300,1901), .105)
        self.assertTrue(np.isfinite(bands).all())
        self.assertTrue(np.all(np.diff(bands, axis=0) > 0))
        self.assertTrue(np.all(np.diff(bands, axis=1) < 0))
        # At small angles, halving solar diameter quarters the reference white.
        np.testing.assert_allclose(model.radiance(1650, .0525), 4*bands[1350], rtol=1e-6)

    def test_plume_apex(self):
        speed = plume.vertical_speed(140.)
        self.assertAlmostEqual(speed, .68337, places=5)
        track = list(plume.trajectories(np.array([speed]), np.zeros(1)))
        self.assertAlmostEqual(max(float(z[0]) for _,z in track), 140., delta=.01)
        self.assertLess(track[-1][1][0], 2.)
        self.assertEqual(track[-1][0][0], 0.)

    def test_bearing(self):
        scene = json.loads((Path(model.__file__).parent/'site.json').read_text())
        geometry = sky.custom(scene, False)
        sun, planet = geometry['sun'], geometry['planet']
        self.assertLess(planet['el']+planet['diameter']/2, 0)
        self.assertAlmostEqual(sun['el'], 65.09, places=2)
        self.assertEqual(scene['camera']['az'], 342)
