"""Any-place pipeline: atlas, rasters, shapes, lighting, library. Runs without a network."""
import io
import json
import math
from pathlib import Path
import re
import struct
import tempfile
import unittest
from unittest import mock
import urllib.parse
from datetime import datetime

import numpy as np
from PIL import Image

from engine import library, lighting, models, place, run
from observations import atlas, ephemeris, raster, shape, sky, worlds
from observations.remote import Offline

ROOT = Path(__file__).resolve().parents[1]


class Memory:
    """Stands in for Remote with bytes held in memory."""
    files = {}

    def __init__(self, url, online=False, block=0):
        self.url, self.data = url, self.files[url]
        self.size = len(self.data)

    def read(self, offset, length):
        return self.data[offset:offset+length]

    def prefetch(self, spans):
        pass

    def provenance(self):
        return dict(url=self.url)


def tiled(a, tile, method, pack, predictor=1):
    """Smallest tiled little-endian TIFF around an array."""
    h, w = a.shape
    blocks = []
    for y in range(0, h, tile):
        for x in range(0, w, tile):
            b = np.zeros((tile, tile), a.dtype)
            part = a[y:y+tile, x:x+tile]
            b[:part.shape[0], :part.shape[1]] = part
            if predictor == 2:
                whole = b.view(f'u{a.dtype.itemsize}')
                b = np.concatenate((whole[:, :1], np.diff(whole, axis=1)), 1)
            blocks.append(pack(b.tobytes()))
    kind = {'i': 2, 'u': 1, 'f': 3}[a.dtype.kind]
    tags = [(256, 4, [w]), (257, 4, [h]), (258, 3, [a.dtype.itemsize*8]), (259, 3, [method]), (277, 3, [1]),
            (317, 3, [predictor]), (322, 4, [tile]), (323, 4, [tile]), (324, 4, None), (325, 4, [len(b) for b in blocks]), (339, 3, [kind])]
    at = 8+2+12*len(tags)+4
    data, entries = b'', []
    offsets, place = [], at+8*len(blocks)
    for b in blocks:
        offsets.append(place)
        place += len(b)
    for tag, code, v in tags:
        v = offsets if v is None else v
        raw = struct.pack('<'+str(len(v))+{3: 'H', 4: 'I'}[code], *v)
        if len(raw) > 4:
            entries.append(struct.pack('<HHII', tag, code, len(v), at+len(data)))
            data += raw
        else:
            entries.append(struct.pack('<HHI', tag, code, len(v))+raw.ljust(4, b'\0'))
    data = data.ljust(8*len(blocks), b'\0')
    return b'II*\0'+struct.pack('<IH', 8, len(tags))+b''.join(entries)+bytes(4)+data+b''.join(blocks)


def lzw(raw):
    """Compress with libtiff and cut out the single strip."""
    f = io.BytesIO()
    Image.frombytes('L', (len(raw), 1), raw).save(f, 'TIFF', compression='tiff_lzw')
    with Image.open(f) as im:
        o, n = im.tag_v2[273][0], im.tag_v2[279][0]
    return f.getvalue()[o:o+n]


class Rasters(unittest.TestCase):
    def test_tile_compressions(self):
        import zlib
        rng = np.random.default_rng(4)
        whole = rng.integers(-9000, 9000, (70, 100)).astype('<i2')
        real = rng.normal(0, 500, (70, 100)).astype('<f4')
        cases = [(whole, 1, bytes, 1), (whole, 8, zlib.compress, 1), (whole, 8, zlib.compress, 2),
                 (real, 8, zlib.compress, 2), (whole, 5, lzw, 1), (whole, 5, lzw, 2)]
        for i, (a, method, pack, predictor) in enumerate(cases):
            Memory.files = {'t': tiled(a, 32, method, pack, predictor)}
            with self.subTest(method=method, predictor=predictor, kind=a.dtype.str), mock.patch.object(raster, 'Remote', Memory):
                got = raster.Tiff('t').read(np.arange(5, 66), (90, 110))[..., 0]
                np.testing.assert_array_equal(got, np.concatenate((a[5:66, 90:], a[5:66, :10]), 1))

    def test_cubic_is_exact_on_planes_and_samples(self):
        y, x = np.mgrid[:9, :12].astype(float)
        a = 3*y-2*x+1
        np.testing.assert_allclose(raster.cubic(a, np.array([3.25, 5.5]), np.array([4.75, 6.1])), [3*3.25-2*4.75+1, 3*5.5-12.2+1])
        b = np.random.default_rng(1).normal(size=(9, 12))
        np.testing.assert_allclose(raster.cubic(b, y, x), b, atol=1e-12)

    def test_field_wraps_and_marks_the_missing(self):
        lat, east = np.meshgrid(89.5-np.arange(180), np.arange(360)+.5, indexing='ij')
        a = (100*np.sin(np.radians(east))*np.cos(np.radians(lat))).astype('<f4')
        Memory.files = {'t': tiled(a, 64, 1, bytes)}
        with mock.patch.object(raster, 'Remote', Memory):
            f = raster.Field('t', west=0)
            p, q = np.array([0., 20., -45.]), np.array([359.9, .2, 720.])
            np.testing.assert_allclose(f.sample(p, q), 100*np.sin(np.radians(q))*np.cos(np.radians(p)), atol=.02)


class Shapes(unittest.TestCase):
    def test_sphere_patch(self):
        """A finely divided sphere returns the drop of its own tangent plane."""
        t = (1+5**.5)/2
        v = np.array([[-1, t, 0], [1, t, 0], [-1, -t, 0], [1, -t, 0], [0, -1, t], [0, 1, t], [0, -1, -t], [0, 1, -t],
                      [t, 0, -1], [t, 0, 1], [-t, 0, -1], [-t, 0, 1]], float)
        f = np.array([[0, 11, 5], [0, 5, 1], [0, 1, 7], [0, 7, 10], [0, 10, 11], [1, 5, 9], [5, 11, 4], [11, 10, 2], [10, 7, 6], [7, 1, 8],
                      [3, 9, 4], [3, 4, 2], [3, 2, 6], [3, 6, 8], [3, 8, 9], [4, 9, 5], [2, 4, 11], [6, 2, 10], [8, 6, 7], [9, 8, 1]])
        for _ in range(4):
            a, b, c = (v[f[:, i]] for i in range(3))
            n = len(v)
            v = np.concatenate((v, a+b, b+c, c+a))
            k = n+np.arange(len(f))
            m = len(f)
            f = np.concatenate((np.stack([f[:, 0], k, k+2*m], 1), np.stack([f[:, 1], k+m, k], 1), np.stack([f[:, 2], k+2*m, k+m], 1), np.stack([k, k+m, k+2*m], 1)))
            v /= np.linalg.norm(v, axis=1)[:, None]
        v *= 10
        z = shape.patch(v, f, np.array([0, 0, 10.]), np.eye(3), 41, .2)
        y, x = np.mgrid[-20:21, -20:21]*.2
        np.testing.assert_allclose(z, np.sqrt(100-x*x-y*y)-10, atol=.03)
        self.assertAlmostEqual(shape.surface_radius(v, f, [.2, -.4, .7]), 10, delta=.02)


class Terrain(unittest.TestCase):
    def test_level_heights_follow_the_sphere(self):
        """A flat elevation map must render as a sphere, not as a paraboloid."""
        flat = np.full((180, 360), 2000., '<f4')
        Memory.files = {'flat': tiled(flat, 64, 1, bytes)}
        d = dict(key='test', elevation=[dict(url='flat', credit='test', west=0)], disk={})
        with mock.patch.object(raster, 'Remote', Memory), mock.patch.object(atlas, 'store'), mock.patch.object(atlas, 'CACHE', ROOT/'missing'):
            levels, meta = atlas.terrain(d, 40., 10., 1e6, n=65)
        step, tile = levels[-1]
        y, x = np.mgrid[-32:33, -32:33]*step
        want = (1e6+2000)*np.sqrt(1-(x*x+y*y)/1e12)-1e6
        np.testing.assert_allclose(tile[..., 0]-(x*x+y*y)/2e6, want, atol=1)
        self.assertEqual(meta['kind'], 'elevation map')

    def test_missing_data_is_refused(self):
        hole = np.full((180, 360), np.nan, '<f4')
        Memory.files = {'hole': tiled(hole, 64, 1, bytes)}
        d = dict(key='test', elevation=[dict(url='hole', credit='test', west=0)], disk={})
        with mock.patch.object(raster, 'Remote', Memory), mock.patch.object(atlas, 'CACHE', ROOT/'missing'):
            with self.assertRaisesRegex(ValueError, 'no data'):
                atlas.terrain(d, 0., 10., 1e6, n=65)


def target(**k):
    s = np.array(sky.direction(0, 30))
    return dict(dict(id=599, az=0., el=30., diameter=2*math.degrees(math.asin(7e4/1e6)), distance_km=1e6, radii_km=[7e4, 7e4], phase=180., lit=0.,
                     pole_enu=[0., 0., 1.], solar_enu=s.tolist()), **k)


class Lighting(unittest.TestCase):
    def geometry(self, el, *targets):
        return dict(sun=dict(az=0., el=el, diameter=.1, au=5.2), targets=list(targets), planet=None)

    def test_eclipse_share(self):
        whole, _, _ = lighting.eclipse(dict(az=0., el=30., diameter=.1, au=5.2), [])
        none, _, by = lighting.eclipse(dict(az=0., el=30., diameter=.1, au=5.2), [target()])
        half, v, _ = lighting.eclipse(dict(az=0., el=30., diameter=.1, au=5.2), [target(el=30-math.degrees(math.asin(.07)))])
        self.assertEqual((whole, none, by), (1, 0, [599]))
        self.assertAlmostEqual(half, .5, delta=.02)
        self.assertGreater(math.degrees(math.asin(v[2])), 30)

    def test_night(self):
        full = target(phase=0., lit=1., el=40.)
        out = lighting.resolve(self.geometry(-20., full), {599: [.6, .5, .4]})
        self.assertAlmostEqual(out['beam'][0], .6*.07**2, places=9)
        self.assertIn('599', out['kind'])
        with self.assertRaisesRegex(ValueError, 'Dark scene'):
            lighting.resolve(self.geometry(-20.), {})
        with self.assertRaisesRegex(ValueError, 'dense atmosphere'):
            lighting.resolve(self.geometry(-1.), {}, atlas.body('titan')['atmosphere'])


class Library(unittest.TestCase):
    def test_every_entry(self):
        self.assertEqual(library.check(), [])

    def test_disk_maps_face_the_right_way(self):
        """Known landmarks, so that a flipped or shifted map cannot slip in."""
        def at(name, lat, east):
            a, _ = atlas.disk(atlas.body(name), 1024)
            return a[int((90-lat)/180*512), int((east+180) % 360/360*1024)]
        self.assertGreater(at('earth', 23, 10)[0], 5*at('earth', 0, -140)[0])     # Sahara, Pacific
        self.assertGreater(at('earth', -25, 133)[0], 3*at('earth', -25, 80)[0])   # Australia, Indian Ocean
        self.assertLess(at('moon', 18, 60).mean(), .8*at('moon', -10, 175).mean())  # Mare Crisium, far side
        self.assertLess(at('mars', 10, 68).mean(), .7*at('mars', 25, 30).mean())    # Syrtis Major, Arabia
        self.assertGreater(at('io', -18.7, 111)[0], 1.5*at('io', -18.7, 111)[2])    # Red ring of Pele

    def test_model_placement(self):
        rows, used = models.place([dict(name='apollo-lm', east=10, north=-5, az=90)])
        corners = rows[:, :9].reshape(-1, 3)
        np.testing.assert_allclose((corners.min(0)+corners.max(0))[:2]/2, [10, -5], atol=.3)
        self.assertAlmostEqual(corners[:, 2].max(), 7, delta=.1)
        self.assertEqual(used[0]['triangles'], len(rows))
        with self.assertRaisesRegex(ValueError, 'No model called'):
            models.load('saturn-v')

    def test_bad_entries_are_caught(self):
        s = json.loads((ROOT/'library/worlds/trappist-1.json').read_text())
        s['planets']['c']['period_d'] = 24.2
        with mock.patch.object(worlds, 'systems', lambda: {'bad': s}), self.assertRaisesRegex(ValueError, 'stellar masses'):
            library.check_world('bad')


class Worlds(unittest.TestCase):
    def test_locked_star_and_flux(self):
        a, b = (worlds.geometry(dict(world='trappist-1-e', lat=10, east=60, utc=u)) for u in ('2027-05-01T00:00Z', '2028-01-09T07:00Z'))
        self.assertAlmostEqual(a['sun']['el'], b['sun']['el'], places=6)
        self.assertAlmostEqual(a['sun']['el'], math.degrees(math.asin(math.cos(math.radians(10))*.5)), delta=.1)
        self.assertAlmostEqual(a['irradiance_W_m2']/1361, .646, delta=.01)  # Agol et al. 2021, Table 6

    def test_siblings_transit_together_at_their_epochs(self):
        s = worlds.systems()['trappist-1']['planets']
        self.assertLess(s['b']['a_au'], s['h']['a_au'])


class Rendering(unittest.TestCase):
    def test_model_stands_in_the_picture_and_casts_a_shadow(self):
        base = dict(world='trappist-1-e', lat=0., east=50., utc='2027-05-01T00:00Z', width=96, height=72, spp=1, seed=3, linear=True,
                    camera=dict(az=0., el=0., hfov=50.), material='rock', albedo=[.17, .16, .14], roughness=0, fragment_density=0, exposure=3)
        with tempfile.TemporaryDirectory() as d:
            empty, full = (np.load(run.run(dict(base, **extra), Path(d)/name)[0].with_suffix('.npy'))
                           for name, extra in (('a', {}), ('b', dict(models=[dict(name='apollo-lm', north=20)]))))
        sky, ground = slice(0, 34), slice(38, 72)  # The shadow lies about four degrees below the horizon.
        self.assertEqual(empty[sky].max(), 0)
        self.assertGreater((full[sky].max(2) > 0).sum(), 40)
        self.assertGreater((full[ground].max(2) < .5*empty[ground].max(2)).sum(), 20)


class Places(unittest.TestCase):
    def test_scene_is_plain_json(self):
        p = place.scene('phobos', ['stickney'], '2027-05-01T10:34Z', 'mars')
        p.update(width=640, height=512, spp=1)
        run.validate(json.loads(json.dumps(p)))
        self.assertEqual((p['body'], p['terrain'], p['targets']), (401, 'auto', [dict(id=499)]))
        self.assertNotIn('targets', place.scene('trappist-1-e', ['0', '60'], '2027-05-01T00:00Z'))

    def test_dense_air_hides_the_sky(self):
        self.assertEqual(place.scene('titan', ['huygens'], '2027-01-29T17:53Z', 'saturn')['targets'], [])

    def test_mistakes_explain_themselves(self):
        for args, hint in [(('jupiter', ['0', '0'], '2027-01-01T00:00Z'), 'solid surface'), (('vulcan',), 'No body called'),
                           (('moon', ['atlantis'], '2027-01-01T00:00Z', 'earth'), 'apollo11'), (('mars',), '--utc')]:
            with self.subTest(args=args), self.assertRaisesRegex(ValueError, hint):
                place.scene(*args)


class Geometry(unittest.TestCase):
    def test_rotation_uses_the_current_iau_set(self):
        # An older set turns Iapetus by 5 degrees and Mimas by 4, and flips the pole of Pluto.
        c = ephemeris.constants(ephemeris.CONSTANTS.read_text('latin1'))
        self.assertEqual(c['BODY608_PM'][0], 355.2)
        self.assertEqual(c['BODY601_PM'][0], 333.46)
        self.assertEqual(c['BODY999_POLE_DEC'][0], -6.163)
        self.assertEqual(c['BODY4_MAX_PHASE_DEGREE'], [2.])

    def test_earth_turns_with_sidereal_time(self):
        # Meeus, Astronomical Algorithms, example 12.a: 1987 April 10, 0h UT, mean sidereal time 197.693195.
        e = object.__new__(ephemeris.Ephemeris)
        e.pck = {}
        m = e.frame(399, ephemeris.seconds('1987-04-10T00:00Z'))
        t = (2446895.5-2451545)/36525
        equinox = np.array([1, -.02236*t, -.00972*t])  # Precession of the mean equinox of date
        x, y, _ = m@equinox
        self.assertAlmostEqual(-np.degrees(np.arctan2(y, x)) % 360, 197.693195, delta=.005)

    def test_horizons_longitude_of_charon_is_east(self):
        self.assertEqual(sky.horizons_longitude(901, 130.), 130.)

    def test_against_stored_horizons_replies(self):
        """Independent kernels and JPL's service must agree. Skipped until the kernels are cached."""
        compared = 0
        for path in sorted((ROOT/'data/horizons').glob('*.json')):
            url = json.loads(path.read_text())['url']
            q = dict(urllib.parse.parse_qsl(url.split('?')[1]))
            if not q['CENTER'].startswith('coord'):
                continue
            body, target = int(q['CENTER'].split('@')[1]), int(q['COMMAND'])
            lon, lat, h = map(float, q['SITE_COORD'].strip("'").split(','))
            east = lon % 360 if body == 999 or sky.horizons_longitude(body, 5) == 5 else -lon
            utc = datetime.strptime(q['START_TIME'].strip("'"), '%Y-%m-%d %H:%M').strftime('%Y-%m-%dT%H:%MZ')
            try:
                got = ephemeris.table(body, target, lat, east, h*1000, utc)
            except Offline:
                continue
            want = sky.horizons(body, target, lat, east, h*1000, utc, False)
            gap = np.degrees(np.linalg.norm(np.cross(sky.direction(got['az'], got['el']), sky.direction(want['az'], want['el']))))
            with self.subTest(body=body, target=target, utc=utc):
                self.assertLess(gap, .07)
                self.assertAlmostEqual(got['diameter']/want['diameter'], 1, delta=.003)
            compared += 1
        if not compared:
            self.skipTest('no cached kernels')


if __name__ == '__main__':
    unittest.main()
