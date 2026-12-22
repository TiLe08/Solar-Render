"""Offline angular and projection checks. Embree is only needed to render."""
import unittest
from math import asin, degrees
import numpy as np
from bodies.earth.devonian.epoch import scenario, refr, atmosphere


class DevonianTests(unittest.TestCase):
    def test_distance_is_topocentric(self):
        sky = scenario()
        self.assertAlmostEqual(sky["range_km"], 369545.19, places=2)
        expected = 2 * degrees(asin(1737.4 / sky["range_km"]))
        self.assertAlmostEqual(sky["diameter"], expected)
        self.assertGreater(expected, scenario(distance=384400)["diameter"])

    def test_refraction_and_extinction(self):
        sky = scenario()
        self.assertGreater(refr(2), refr(4))
        self.assertLess(sky["vertical_diameter"], sky["diameter"])
        self.assertGreater(sky["apparent_el"], sky["geometric_el"])
        red, green, blue = sky["transmission"]
        self.assertGreater(red, green)
        self.assertGreater(green, blue)
        self.assertGreater(atmosphere(40)[1][2], blue)

    def test_lighting_and_attitude(self):
        sky = scenario()
        self.assertAlmostEqual(sky["fraction"], 0.983484, places=5)
        for key in ["moon", "sun", "light", "pole", "subearth", "apparent"]:
            self.assertAlmostEqual(np.linalg.norm(sky[key]), 1)
        self.assertAlmostEqual(np.dot(sky["moon"], sky["light"]), 1-2*sky["fraction"])
        self.assertTrue(-148 < sky["pole_clockwise_from_up"] < -145)
        self.assertTrue(-76 < sky["sun_clockwise_from_up"] < -73)

    def test_frustum(self):
        sky = scenario()
        self.assertEqual(sky["frame"]["state"], "inside frame")
        xy = sky["frame"]["center_px"]
        np.testing.assert_allclose(xy, [2799.53, 1022.13], atol=.01)
        np.testing.assert_allclose(scenario(2100,1400)["frame"]["center_px"],
                                   np.array(xy) / 2)

    def test_false_positive_guard(self):
        from bodies.earth.devonian.audit import measure
        image = np.full((800, 1200, 3), 140, dtype=np.uint8)
        scene = scenario(1200, 800)
        self.assertFalse(measure(scene, image)['bright_disk'])
        u, v = scene['frame']['center_px']
        y, x = np.ogrid[:800,:1200]
        image[(x-u)**2 + (y-v)**2 < 5.5**2] = 211
        obs = measure(scene, image)
        self.assertTrue(obs['bright_disk'])
        self.assertTrue(90 < obs['geometric_footprint_px'] < 110)
