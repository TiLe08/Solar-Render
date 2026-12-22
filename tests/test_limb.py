from pathlib import Path
import math
import sys
import unittest
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from engine import limb
from observations import sky
from engine import framing

class LimbTests(unittest.TestCase):
    def test_sphere(self):
        for az in (0,38,227):
            for el in (-33,0,50):
                c=sky.direction(az,el)
                r=limb.lower_radius(c,[0,0,1],11,[2,2],[0,0,1])
                self.assertAlmostEqual(r,math.degrees(math.asin(2/11)),places=10)

    def test_axes_and_zenith(self):
        c=np.array([0,1,0])
        r=limb.lower_radius(c,[0,0,1],10,[4,3],[0,0,1])
        self.assertAlmostEqual(r,math.degrees(math.atan(3/math.sqrt(84))))
        with self.assertRaises(ValueError):
            limb.lower_radius([0,0,1],[0,0,1],10,[4,3],[0,0,1])
        with self.assertRaises(ValueError):
            limb.lower_radius(c,[0,0,1],2,[4,3],[0,0,1])

    def test_horizon_and_frame(self):
        p=dict(az=0,el=11,diameter=23.1,radii_km=[2,1.4],distance_km=10,pole_enu=[0,0,1])
        camera=dict(az=0,el=11,hfov=47)
        report=framing.disk(p,camera,640,480)
        self.assertTrue(report['oblate']['full_disk_clear'])
        self.assertGreater(report['oblate']['central_lower_limb_elevation_deg'],0)
        camera.update(hfov=16)
        self.assertFalse(limb.oblate_margins(p,camera,640,480)['full_disk_clear'])

    def test_cached_site(self):
        args=[72.2860835,44.4945025,1.6,"2024-02-03T17:49Z",False]
        p=sky.table(501,599,*args)
        sky.orient(p,sky.table(501,10,*args),599)
        self.assertAlmostEqual(p['el']-limb.radius_for(p),2.93383869,places=6)
        top,bottom=limb.silhouette(p,6.5,49.5,3840,2880)
        self.assertGreater(np.nanmin(top),0)
        self.assertAlmostEqual(np.mean(bottom[1919:1921]),1699.55777,places=3)
        self.assertTrue(np.isnan(bottom[0]))
