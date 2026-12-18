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

    def test_floor_site(self):
        from pillan import ground
        station=json.loads((Path(model.__file__).parent/'station.json').read_text())
        g=sky.custom(station,False)
        self.assertAlmostEqual(g['sun']['el'],28.46,places=2)
        self.assertLess(g['planet']['el']+g['planet']['diameter']/2,0.)
        distance,az=ground.vent(station)
        self.assertAlmostEqual(distance,80.83,places=2)
        self.assertAlmostEqual(az,357.44,places=2)
        self.assertTrue(-38.<(az-station['camera']['az']+180)%360-180<0.)

    def test_ground_spectrum(self):
        from pillan import ground
        rgb=ground.spectrum(np.arange(300,1901),.104)
        self.assertTrue(np.all(np.isfinite(rgb)))
        self.assertTrue(np.all(rgb>=0))
        # Individual channels can lie outside the sRGB gamut at cool temperatures.
        luminance=rgb@np.array([.2126,.7152,.0722])
        self.assertTrue(np.all(np.diff(luminance)>0))
        self.assertTrue(np.all(np.diff(rgb[600:,:2],axis=0)>0))
        self.assertGreater(rgb[1000,0],rgb[1000,1])
        np.testing.assert_allclose(ground.spectrum(5772,180),np.full(3,.94))

    def test_e11_apex(self):
        track=plume.trajectories(np.array([plume.vertical_speed(118.)]),np.zeros(1))
        self.assertAlmostEqual(max(float(z[0]) for _,z in track),118.,delta=.01)

    def test_reflected_color(self):
        from pillan import materials as m
        np.testing.assert_allclose(m.W.sum(axis=0),np.ones(3),atol=1.e-9)
        np.testing.assert_allclose(np.full(len(m.NM),.18)@m.W,[.18]*3,atol=1.e-9)
        palette=m.palette()
        self.assertEqual(list(palette),['basalt','ash','dust','bedrock','stain'])
        self.assertTrue(all(np.all((v>0)&(v<1)) for v in palette.values()))
        self.assertLess(palette['ash'][2],palette['ash'][1])
        self.assertGreater(palette['dust'][0],palette['basalt'][0])

    def test_photopic_energy(self):
        from pillan import materials as m
        t=np.array([950.,1300.,1650.])
        ratio=np.expm1(14387770./(5772*m.NM))/np.expm1(14387770./(t[:,None]*m.NM))
        y=np.array([.2126,.7152,.0722])
        np.testing.assert_allclose(m.emission(t,180.)@y,.94*ratio@m.W@y)
        self.assertTrue(np.all(m.emission(t,.104)>=0))
