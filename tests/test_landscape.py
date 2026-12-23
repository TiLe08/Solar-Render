"""Present-day Earth: decoding of the archives, geometry, scene rules and a small render. No network."""
import json
from pathlib import Path
import struct
import tempfile
import unittest
from unittest import mock
import zlib

import numpy as np

from engine import landscape
from observations import earth, satellite, sky, weather
from observations.raster import Tiff
from tests.test_places import Memory

ROOT = Path(__file__).resolve().parents[1]
SCENE = dict(landscape='earth', lat=47., east=11., utc='2024-06-20T10:00Z')


def levels(z=lambda x, y: 0*x, rgb=(.05, .08, .03), cover=60, water=None):
    """Synthetic nested grids like earth.land() returns them."""
    n, out = earth.SIZE//2, []
    for s in earth.STEPS:
        y, x = np.mgrid[-n:n+1, -n:n+1].astype('f')*s
        c = np.full(x.shape, cover, 'u1')
        if water:
            c[water(x, y)] = earth.WATER
        out.append(dict(step=s, z=z(x, y).astype('f'), rgb=np.full((*x.shape, 3), rgb, 'f2'), cover=c, trees=np.zeros(x.shape, 'u1')))
    return out


def body(az, el, diameter, km, **more):
    return dict(az=az, el=el, diameter=diameter, au=1., axes_km=[km]*3, observer_axes_km=[6378.1, 6378.1, 6356.8], **more)


def picture(folder, name, land, sun_el=35., **scene):
    """Render a synthetic site. Returns linear light and the record."""
    moon = body(300., -30., .5, 1737.4, id=301, lit=.5, sub_east=0., sub_lat=0., sub_lon=0., pole_pa=0., solar_pa=90., phase=90.,
                pole_enu=[0., 0., 1.], solar_enu=[1., 0., 0.], radii_km=[1737.4]*2, distance_km=385000.)
    g = dict(site='custom', lat=47., east=11., utc=SCENE['utc'], body=399, observer_m=1.6, sun=body(90., sun_el, .53, 695700.), planet=None,
             targets=[moon], irradiance_W_m2=1361.)
    meta = dict(radius_m=6371000., spacing_m=30, bare_earth_product=False, trees_found=0, sources=[])
    with mock.patch.object(earth, 'land', lambda *a, **k: (land, np.zeros((0, 4), 'f'), meta)), \
            mock.patch.object(sky, 'custom', lambda *a: json.loads(json.dumps(g))), \
            mock.patch.object(weather, 'at', side_effect=ValueError('test')):
        q = landscape.plan(dict(SCENE, color='year', width=96, height=64, spp=4, linear=True, seed=3, stones=0, grass=0, roughness=0, **scene))
        record = landscape.draw(q, Path(folder)/(name+'.png'))
    return np.load(Path(folder)/(name+'.npy'))/record['exposure'], record


class Shore(unittest.TestCase):
    def test_surf(self):
        """Waves bring foam to a beach. Without the setting the same sea has none, and sand stays dry above the water."""
        land = lambda: levels(z=lambda x, y: np.maximum(0, -y*.1), rgb=(.05, .05, .05), water=lambda x, y: y > 0)
        with tempfile.TemporaryDirectory() as d:
            scene = dict(weather='clear', camera=dict(az=0, el=-25, hfov=70), eye=22)
            calm, _ = picture(d, 'calm', land(), sun_el=50., **scene)
            surf, record = picture(d, 'surf', land(), sun_el=50., surf=dict(height_m=1.5), **scene)
        y = np.array([.2126, .7152, .0722])
        self.assertLess(np.mean(calm[20:40]@y > .35), .02)
        self.assertGreater(np.mean(surf[20:]@y > .35), .05)
        self.assertTrue(any('Breaking waves' in x for x in record['modeled']))

    def test_rules(self):
        for bad in (dict(), dict(height_m=9), dict(height_m=1, color=2), dict(height_m=1, sand=[.1, .2]), 1.5):
            with self.assertRaises(ValueError, msg=str(bad)):
                landscape.validate(dict(SCENE, surf=bad))


class Archives(unittest.TestCase):
    def test_lz4_with_overlapping_copy_and_long_run(self):
        # Three literals, then copy 20 bytes from 3 back, then five last literals.
        block = bytes([0x3F])+b'abc'+struct.pack('<H', 3)+bytes([1])+bytes([0x50])+b'hello'
        self.assertEqual(weather.lz4(block, 28), (b'abc'*8)[:23]+b'hello')

    def test_compressed_strips(self):
        a = np.arange(7*5, dtype='u1').reshape(7, 5)
        strips = [zlib.compress(a[i:i+3].tobytes()) for i in (0, 3, 6)]
        head, places = 8, []
        blob = b''
        for s in strips:
            places.append(head+len(blob))
            blob += s
        extra = head+len(blob)
        extra += extra % 2
        blob = blob.ljust(extra-head, b'\0')+struct.pack('<3I', *places)+struct.pack('<3I', *map(len, strips))
        tags = [(256, 3, 1, 5), (257, 3, 1, 7), (258, 3, 1, 8), (259, 3, 1, 8), (262, 3, 1, 1), (273, 4, 3, extra), (277, 3, 1, 1),
                (278, 3, 1, 3), (279, 4, 3, extra+12), (339, 3, 1, 1)]
        ifd = head+len(blob)
        data = b'II*\0'+struct.pack('<I', ifd)+blob+struct.pack('<H', len(tags))
        for tag, kind, n, v in tags:
            data += struct.pack('<HHI', tag, kind, n)+(struct.pack('<HH', v, 0) if kind == 3 else struct.pack('<I', v))
        Memory.files = {'strips': data+bytes(4)}
        with mock.patch('observations.raster.Remote', Memory):
            np.testing.assert_array_equal(Tiff('strips').read(np.array([1, 3, 6]), (1, 4))[..., 0], a[[1, 3, 6], 1:4])

    def test_offset_already_removed(self):
        """Some scene records ask to subtract 1000 a second time, which would turn the ground black."""
        grid = (np.full((9, 9), 47.), np.full((9, 9), 9.), 10.)
        for level, expected in ((300., 0), (1300., 1000)):
            with mock.patch.object(satellite, 'window', lambda *a, level=level, **k: (np.full((3, 3), level, 'f'), {})):
                self.assertEqual(satellite.true_offset('x/', 1000, grid, (32, 'T', 'MT'), False), expected)


    def test_mountain_shadow_is_no_ground_color(self):
        level = dict(step=10., cover=np.full((60, 60), 60, 'u1'), rgb=np.full((60, 60, 3), (.10, .12, .08), 'f'))
        c = np.full((60, 60, 3), (.11, .12, .09), 'f')
        c[:, 30:] = .003, .005, .012
        out = earth.lit_color(c, level, np.ones((60, 60), bool))
        np.testing.assert_allclose(out[30, 50], (.10, .12, .08), atol=.005)
        np.testing.assert_allclose(out[30, 5], (.11, .12, .09), atol=.001)
        # A slope that is dark in every pass borrows from the lit land next to it.
        level['rgb'][:, 30:] = .002, .01, .025
        np.testing.assert_allclose(earth.mean_color(level)[30, 40], (.10, .12, .08), atol=.01)


class Geometry(unittest.TestCase):
    def test_utm_and_square(self):
        # The central meridian is 500 km east. Zurich lies in square 32TMT.
        x, y = satellite.utm(np.array([0., 47.]), np.array([9., 9.]), 32)
        np.testing.assert_allclose(x, 500000, atol=.01)
        self.assertAlmostEqual(float(y[0]), 0, places=2)
        self.assertAlmostEqual(float(y[1])/1000, 5205.1, delta=1.)
        self.assertEqual(satellite.tile(47.37, 8.54), (32, 'T', 'MT'))

    def test_east_and_north_in_meters(self):
        la, ea = earth.geodetic(60., 10., np.array([0., 1000.]), np.array([1000., 0.]))
        self.assertAlmostEqual((la[0]-60)*111412, 1000, delta=1)
        self.assertAlmostEqual((ea[1]-10)*55800, 1000, delta=1)

    def test_refraction(self):
        # About 34 arcminutes at the horizon, one at 45 degrees, none that matters below ground.
        self.assertAlmostEqual((landscape.lifted(-.57, 1013, 10)+.57)*60, 34, delta=3)
        self.assertAlmostEqual((landscape.lifted(45, 1013, 10)-45)*60, 1, delta=.1)
        self.assertEqual(landscape.lifted(-20, 1013, 10), -20)

    def test_viewpoint_faces_the_far_mountain(self):
        peak = levels(lambda x, y: 3000*np.exp(-((x-12000)**2+y**2)/3000**2))
        self.assertAlmostEqual(landscape.choose(peak, None)['az'], 90, delta=7)


class Rules(unittest.TestCase):
    def test_wrong_scenes_are_refused(self):
        for change in (dict(lat=89.), dict(utc='yesterday'), dict(weather='storm'), dict(weather=dict(cloud_low=2)), dict(typo=1),
                       dict(aod=-1), dict(width=10.5), dict(camera=dict(roll=3)), dict(camera={}, compose=dict(target=10)), dict(compose=dict(target=599))):
            with self.assertRaises(ValueError, msg=str(change)):
                landscape.validate({**SCENE, **change})
        landscape.validate(SCENE)

    def test_ready_scenes_are_valid(self):
        files = sorted((ROOT/'bodies/earth/scenes').glob('*.json'))
        self.assertTrue(files)
        for f in files:
            landscape.validate(json.loads(f.read_text()))


class Render(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.temp.cleanup)

    def test_white_ground_and_blue_sky(self):
        """A white plain reflects all light that falls on it. The sky away from the Sun is blue."""
        a, record = picture(self.temp.name, 'white', levels(rgb=(1., 1., 1.), cover=60), camera=dict(az=270, el=0, hfov=60))
        s = record['audit']
        fall = np.array(s['sky_light'])+np.array(s['sun_light'])
        np.testing.assert_allclose(a[-8:].mean((0, 1)), fall, rtol=.12)
        top = a[:8].mean((0, 1))
        self.assertGreater(top[2], 1.5*top[0])
        self.assertAlmostEqual(s['ground_fraction'], .5, delta=.03)

    def test_no_square_shadow_edges(self):
        """Rays that start outside a fine grid and pass over it must see the same ground."""
        shaded = levels(lambda x, y: .15*np.clip(x, -2000, 2000)+400*np.exp(-((x-900)/150)**2))
        a, _ = picture(self.temp.name, 'shaded', shaded, sun_el=12., camera=dict(az=270, el=-8, hfov=50))
        ground = a.mean(-1).reshape(8, 8, 8, 12).mean((1, 3))[5:]  # The nearest 30 m. Averages out single grains.
        self.assertLess(ground.max()/ground.min(), 1.5)

    def test_clouds_cover_and_dim(self):
        wide = dict(camera=dict(az=0, el=60, hfov=90), weather=dict(cloud_low=1.))
        dull, gray = picture(self.temp.name, 'gray', levels(), **wide)
        self.assertGreater(gray['audit']['cloud_in_sky'], .95)
        down = dict(az=0, el=-60, hfov=60)
        under, _ = picture(self.temp.name, 'under', levels(), **dict(wide, camera=down))
        clear, _ = picture(self.temp.name, 'clear', levels(), camera=down)
        self.assertLess(under.mean(), .6*clear.mean())
        self.assertGreater(under.mean(), .03*clear.mean())
        self.assertGreater(dull.min(), 0)

    def test_partial_cover(self):
        """Clouds hide the share of the sky that the weather record gives, counted straight overhead."""
        up = dict(az=0, el=90, hfov=115)
        for kind, share in (('cloud_low', .3), ('cloud_mid', .3), ('cloud_mid', .6)):
            _, s = picture(self.temp.name, f'{kind}{share}', levels(), camera=up, weather={kind: share})
            with self.subTest(kind=kind, share=share):
                self.assertAlmostEqual(s['audit']['cover_0'], share, delta=.03)
                self.assertGreater(s['audit']['cloud_in_sky'], .1)

    def test_middle_cloud_takes_its_base_from_the_record(self):
        record = dict(cloud_low=0., cloud_mid=.5, cloud_high=0., cloud_base_m=3700, model_ground_m=1600, cloud_water_kg_m2=.01, rain_mm_h=0.)
        self.assertEqual(landscape.kinds(record, 1700, 37)[0]['base_asl_m'], 5300)


if __name__ == '__main__':
    unittest.main()
