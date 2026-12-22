"""Analytic checks for the optional Hadean summit, no renderer required."""
import unittest
from math import asin, degrees
import numpy as np
from bodies.earth.hadean import orbit as o

class Summit(unittest.TestCase):
    def test_radius_and_phase(self):
        e=o.scenario(92.65)
        self.assertAlmostEqual(e['diameter'], degrees(2*asin(o.RM/e['range_km'])))
        self.assertGreater(e['diameter'],3.49)
        self.assertLess(e['range_km'],o.D)
        self.assertGreater(e['eclipse_clearance_deg'],0)
        self.assertLess(e['vertical_diameter'],e['diameter'])
        self.assertAlmostEqual(e['fraction'],.98825,4)

    def test_pressure_and_rays(self):
        self.assertGreater(o.DEEP['summit_bar'],40)
        self.assertLess(o.THIN['summit_bar'],.6)
        self.assertTrue(np.all(np.diff(o.TRUE)>0))
        self.assertTrue(np.all(o.TRUE<o.APP))
        self.assertTrue(np.all(np.diff(o.AIR)<0))
        self.assertLess(np.exp(-o.DEEP['tau'][0]*10),1e-14)
        r,g,b=o.scenario(92.65)['transmission']
        self.assertTrue(.5>r>g>b>0)

    def test_site_search_and_obstruction(self):
        a=np.linspace(-19,19,3801)
        profile=np.column_stack([a,np.full_like(a,.62)])
        e=o.choose(profile,960)
        self.assertAlmostEqual(e['clearance_deg'],.052,5)
        self.assertEqual(e['frame']['state'],'inside frame')
        self.assertLess(o.gap(e,profile+[0,.1])['clearance_deg'],0)
        self.assertLess(o.gap(o.scenario(e['hour']-.09),profile)['clearance_deg'],0)

    def test_equal_pixel_control(self):
        from bodies.earth.hadean.audit import measure
        e=o.scenario(92.65,640)
        pixels=np.full((448,640,3),77,np.uint8)
        m=measure(e,pixels)
        self.assertEqual(m['red_difference'],0)
        self.assertLess(m['predicted_height_px'],m['predicted_width_px'])
        self.assertLess(e['deep_straight_chord']['transmission'][0],1e-20)
