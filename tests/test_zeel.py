"""Low-cost regression checks. No full images, network requests or display required."""
import unittest
from unittest.mock import patch

import numpy as np
from scipy.ndimage import label

from engine import expedition, zeel
import solar


def recipe(name):
    return expedition.plan(solar.parser().parse_args(['zeel', name]))['expedition']


class Hydraulics(unittest.TestCase):
    def test_rectangle(self):
        # Use a known depth and invert the independently calculated discharge.
        w,h,n,s,g = 9.,1.4,.037,.005,9.80665
        radius = w*h/(w+2*h)
        v = radius**(2/3)*np.sqrt(s)/n
        got = zeel.sections(w,s,w*h*v,n,g)
        np.testing.assert_allclose(got,[h,v,v/np.sqrt(g*h)],rtol=1.e-9)
        np.testing.assert_allclose(zeel.sections(2*w,s,2*w*h*v,n,g,2),got)
        for width, slope in ((0.,.04),(w,-.01)):
            with self.assertRaises(ValueError):
                zeel.sections(width,slope,w*h*v,n,g)

    def test_continuity(self):
        for name in ('braid','rush'):
            p = recipe(name)
            y = np.linspace(-500,2500,10001)
            self.assertTrue(np.all(np.diff(zeel.stage(y,p))>0))
            wet = np.zeros((101,101),np.uint8)
            wet[:,16:82] = zeel.earth.WATER
            wet[64:85,41:55] = 30
            grid = dict(step=.5,cover=wet)
            profile,stats = zeel.hydraulic_profile(grid,p)
            self.assertEqual(stats['missing_stations'],0)
            self.assertLess(stats['max_discharge_error_m3_s'],1.e-6)
            self.assertTrue(np.all(profile[:,0]>0))
            wet[80,:]=30
            with self.assertRaises(ValueError):
                zeel.hydraulic_profile(grid,p)

    def test_rapid_geometry(self):
        p = recipe('rush')
        with patch.object(zeel.earth,'SIZE',257):
            lv = zeel.grids(p['seed'],'rush',p)[0]
        self.assertNotEqual(lv['cover'][128,128],zeel.earth.WATER)
        wet = lv['cover'][128:]==zeel.earth.WATER
        components,_ = label(wet,structure=np.ones((3,3)))
        self.assertTrue(set(components[0]) & set(components[-1]) - {0})
        ref = zeel.stage(.5*np.arange(129),p)[:,None]
        np.testing.assert_allclose(lv['z'][128:][wet],np.broadcast_to(ref,wet.shape)[wet],atol=2.e-6)
        _,stats = zeel.hydraulic_profile(lv,p)
        self.assertLess(stats['froude'][0],1)
        self.assertGreater(stats['froude'][1],1)


class Presets(unittest.TestCase):
    def test_shared_engine(self):
        for name in ('braid','rush','moor','ice','vent','veil'):
            p=recipe(name)
            self.assertEqual(p['renderer'],'landscape')
            self.assertGreater(p['gravity'],0)
            self.assertGreater(p['blade_m'],0)
            self.assertTrue(p['fictional'])
            self.assertEqual(p['samples'],2)
            self.assertIn('assumptions',p)

    def test_pool_and_frost(self):
        for name in ('ice','vent','moor','veil'):
            p=recipe(name)
            with patch.object(zeel.earth,'SIZE',257):
                levels=zeel.grids(p['seed'],name,p)
            for lv in levels:
                self.assertTrue(np.isfinite(lv['z']).all())
                self.assertTrue(np.isfinite(lv['rgb']).all())
                self.assertTrue(np.all((lv['rgb']>=0)&(lv['rgb']<=1)))
            near=levels[0]
            self.assertNotEqual(near['cover'][128,128],zeel.earth.WATER)
            if name=='vent':
                x,y,z=p['vent']
                iy,ix=128+int(y/near['step']),128+int(x/near['step'])
                self.assertEqual(near['cover'][iy,ix],zeel.earth.WATER)
                self.assertAlmostEqual(near['z'][iy,ix],z)
            if name=='ice':
                self.assertTrue(np.any(levels[1]['cover']==70))
            if name=='moor':
                self.assertFalse(np.any(near['cover']==zeel.earth.WATER))

    def test_feature_visibility_warnings(self):
        image={'image.png':dict(dark=.1, saturated=0.,width=720,height=405)}
        meta=dict(contrast_levels=220,audit=dict(water_fraction=0.,leaf_fraction=0.))
        for name in ('ice','vent','veil','rush','moor','braid'):
            warnings=solar.review(dict(expedition=recipe(name)),image,meta)
            self.assertTrue(warnings,name)

    def test_glacier_interior(self):
        p=recipe('ice')
        with patch.object(zeel.earth,'SIZE',257):
            lv=zeel.grids(p['seed'],'ice',p)[1]
        y,x=(np.indices(lv['z'].shape)-128)*lv['step']
        interior=(abs(x)<100)&(y>=625)&(y<=1000)
        self.assertTrue(np.all(lv['cover'][interior]==70))
        self.assertTrue(np.all(lv['z'][interior]>0))
