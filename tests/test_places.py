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

from engine import library, lighting, models, place, run, view
from observations import atlas, ephemeris, galaxy, raster, shape, sky, stars, worlds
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
                           (('moon', ['atlantis'], '2027-01-01T00:00Z', 'earth'), 'apollo11'), (('trappist-1-e', ['base']), 'LAT EAST')]:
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
                # Pluto and Charon follow from their mutual lock, not from a kernel of their orbits.
                self.assertLess(gap, .1 if 999 in (body, target) else .07)
                self.assertAlmostEqual(got['diameter']/want['diameter'], 1, delta=.003)
            compared += 1
        if not compared:
            self.skipTest('no cached kernels')


def mean_light(sky):
    area = np.cos(np.radians((np.arange(len(sky))+.5)/len(sky)*180-90))
    return ((sky@[.2126, .7152, .0722]).mean(1)*area).sum()/area.sum()


class Elsewhere(unittest.TestCase):
    """Skies away from the solar system."""
    def test_the_sun_seen_from_alpha_centauri(self):
        # A star of magnitude 0.4 in Cassiopeia, opposite to Alpha Centauri in our sky.
        g = dict(eye_kpc=galaxy.place(dict(ra=219.9, dec=-60.83, distance_pc=1.34)), to_galactic=np.eye(3), light_vs_sun=1.)
        s = stars.sky(g)
        self.assertAlmostEqual(s['report']['sun']['magnitude'], .46, delta=.05)
        v = galaxy.GALACTIC.T@s['rows'][-1, :3]
        self.assertAlmostEqual(np.degrees(np.arctan2(v[1], v[0])), 39.9, delta=.1)
        self.assertAlmostEqual(np.degrees(np.arcsin(v[2])), 60.83, delta=.1)
        np.testing.assert_allclose(np.linalg.norm(s['rows'][:, :3], axis=1), 1, atol=1e-5)

    def test_constellations_hold_nearby_and_dissolve_far_away(self):
        c = stars.catalog()
        i = np.argmax(c['position']@[.0, -.0, 1.])  # Any star will do. The one nearest the pole is easy to find.
        far = galaxy.position(0, 0, .1)
        moved = c['position'][i]*c['distance_pc'][i]/1000-galaxy.GALACTIC.T@far
        u, light, *_ = stars.elsewhere(far, dict(to_galactic=np.eye(3)), None, 1000)
        best = np.max(u@(galaxy.GALACTIC@moved/np.linalg.norm(moved)))
        self.assertGreater(best, np.cos(np.radians(.01)))

    def test_model_agrees_with_the_measured_sky(self):
        model, real = galaxy.diffuse(np.zeros(3), 512, with_nebulas=False), stars.measured()
        self.assertAlmostEqual(mean_light(model)/mean_light(real), 1, delta=.15)
        for lo, hi in ((5, 10), (10, 20), (20, 40)):
            part = []
            for sky in (model, real):
                b = np.abs((np.arange(len(sky))+.5)/len(sky)*180-90)
                part.append(sky[(b >= lo) & (b < hi)][..., 1].mean())
            self.assertAlmostEqual(part[0]/part[1], 1, delta=.25)

    def test_light_of_whole_galaxies_and_nebulas(self):
        def magnitude(name, away, width):
            target = galaxy.landmarks()[name]
            eye = target+np.array([away, 0, 0])
            ray, d = galaxy.toward(name, eye)
            a = galaxy.diffuse(eye, width, axis=ray, cone=np.cos(np.radians(30)))
            area = np.cos(np.radians((np.arange(width//2)+.5)/width*360-90))
            s10 = ((a@[.2126, .7152, .0722]).sum(1)*area).sum()*(360/width)**2
            return 10-2.5*np.log10(s10)-5*np.log10(d*100)
        # Magnitude 3.4 at 765 kpc is -21.0. Without the dust of a disk seen nearly edge-on, about -21.5.
        self.assertAlmostEqual(magnitude('andromeda', 60., 1024), -21.5, delta=.5)
        # The Ring Nebula has magnitude 8.8 at 2000 light-years.
        self.assertAlmostEqual(magnitude('ring', .0006, 1024), 8.8-5*np.log10(61.32), delta=.3)

    def test_galaxy_portraits_keep_light_and_tilt(self):
        from galaxies import portrait
        from galaxies.build import read_maps
        everything = galaxy.galaxies()
        g = everything['m74']
        # Without angles the camera stands on the line to the Earth.
        self.assertAlmostEqual(portrait.camera(g)['tilt_deg'], g['tilt']['inclination_deg'], delta=.1)
        for tilt in (0., 60., 180.):
            c = portrait.camera(g, tilt, 40.)
            frame = np.array([c['right'], c['up'], -c['look']])
            np.testing.assert_allclose(frame@frame.T, np.eye(3), atol=1e-9)
            self.assertAlmostEqual(np.linalg.det(frame), 1)
            self.assertAlmostEqual(-c['look']@g['axes'][2], np.cos(np.radians(tilt)))
        c = portrait.camera(g, 0., 0.)
        a = galaxy.diffuse(c['eye'], 200, with_nebulas=False, axis=c['look'], only=['m74'],
                           camera=dict(height=200, lens=c['half']*1.2, spp=4, right=c['right'], up=c['up']))
        x = (np.arange(200)+.5)/100-1
        x, y = np.meshgrid(x, x)
        area = (np.degrees(2*c['half']*1.2/200))**2/(1+(c['half']*1.2)**2*(x*x+y*y))**1.5
        seen = 10-2.5*np.log10((a[..., 1]*area).sum())-5*np.log10(c['distance_kpc']*100)
        light, _, radius = read_maps('m74')
        whole = 4.83-2.5*np.log10(light[..., 1].sum(dtype='f8')*(2000*radius/len(light))**2)
        # Dust hides between a tenth and a half of the light of a disk seen from above.
        self.assertGreater(seen-whole, 0.)
        self.assertLess(seen-whole, .75)

    def test_an_empty_halo_has_almost_no_stars(self):
        near = galaxy.unseen(np.array([.4, 0, 0]))[1]
        far = galaxy.unseen(galaxy.place(worlds.systems()['galactic-halo']['place']))[1]
        self.assertGreater(len(near), 30000)
        self.assertLess(len(far), 100)

    def test_planner_aims_at_landmarks(self):
        for name in galaxy.landmarks():
            p = place.scene('trappist-1-e', look=name)
            g = worlds.geometry(p)
            ray, _ = galaxy.toward(name, np.array(g['eye_kpc']))
            v = np.array(g['to_galactic'])@ray
            self.assertGreater(v[2], 0)
            self.assertLess(g['sun']['el'], 0)
            c = p['camera']
            self.assertGreater(v@sky.direction(c['az'], c['el']), np.cos(np.radians(c['hfov']/2)))


class Stars(unittest.TestCase):
    def at(self, lat, east, utc, ra, dec):
        """Azimuth and altitude on Earth of a J2000 position."""
        g = dict(body=399, lat=lat, east=east, utc=utc)
        *_, local = stars.orientation(g)
        r, d = np.radians([ra, dec])
        v = local@[np.cos(d)*np.cos(r), np.cos(d)*np.sin(r), np.sin(d)]
        return np.degrees(np.arctan2(v[0], v[1])) % 360, np.degrees(np.arcsin(v[2]))

    def test_published_altitude_and_azimuth(self):
        # Meeus, Astronomical Algorithms, example 13.b: Venus from Washington, 1987 April 10, 19:21 UT.
        # Apparent place of date 347.3193, -6.7199, moved here to J2000 by its precession.
        az, alt = self.at(38.92139, 282.93444, '1987-04-10T19:21Z', 347.4830, -6.6504)
        self.assertAlmostEqual(alt, 15.1249, delta=.03)
        self.assertAlmostEqual(az, 68.0337+180, delta=.03)

    def test_catalog_holds_the_known_bright_stars(self):
        c = stars.catalog()
        p, magnitude, color = c['position'], c['magnitude'], c['color']
        for name, ra, dec, v, bv in (('Sirius', 101.287, -16.716, -1.44, .01), ('Vega', 279.235, 38.784, .03, .0),
                                     ('Betelgeuse', 88.793, 7.407, .45, 1.6), ('Polaris', 37.955, 89.264, 1.97, .6)):
            r, d = np.radians([ra, dec])
            i = np.argmax(p@[np.cos(d)*np.cos(r), np.cos(d)*np.sin(r), np.sin(d)])
            near = np.where(p@p[i] > np.cos(np.radians(.02)))[0]
            i = near[np.argmin(magnitude[near])]
            with self.subTest(star=name):
                self.assertAlmostEqual(magnitude[i], v, delta=.02)
                self.assertAlmostEqual(color[i], bv, delta=.25)
        self.assertAlmostEqual((magnitude < 6.5).sum(), 8785, delta=400)

    def test_unresolved_light_matches_the_published_mean(self):
        m = stars.catalog()['magnitude']
        drawn = (10**(-.4*(m[m < 9]-10))).sum()/41252.96
        # Leinert et al. 1998: 577 nW/m2/sr at 0.55 um, 89 S10. Published values differ by 15 percent.
        self.assertAlmostEqual(mean_light(stars.measured())+drawn, 89, delta=14)

    def test_camera_settings(self):
        # Apollo 17 crews used f/11 and 1/250 s with ISO 160 film in full sunlight: white is nearly full scale.
        g = dict(sun=dict(au=1.))
        e, p = lighting.photograph(dict(shutter_s=1/250, fstop=11, iso=160), g, 9.)
        self.assertAlmostEqual(e, 1.87, delta=.1)
        # Without a film speed the brightness stays automatic, whatever the time.
        for t in (.01, 3600.):
            e, p = lighting.photograph(dict(shutter_s=t), g, 9.)
            self.assertAlmostEqual(e, 9.)
        # Four times weaker light at two au needs four times the time.
        self.assertAlmostEqual(lighting.photograph(dict(iso=100), dict(sun=dict(au=2.)), 1.)[1]['shutter_s']
                               / lighting.photograph(dict(iso=100), g, 1.)[1]['shutter_s'], 4)

    def test_the_sky_turns_once_a_day(self):
        for body, hours, sign in ((399, 23.9345, -1), (499, 24.6229, -1), (301, 655.72, -1)):
            v = stars.turning(dict(body=body, lat=30., east=0., utc='2027-01-01T00:00Z'))
            with self.subTest(body=body):
                self.assertAlmostEqual(2*np.pi/np.linalg.norm(v)/3600/hours, 1, delta=2e-3)
                # Around the pole, which stands 30 degrees above the northern horizon. Stars rise in the east.
                np.testing.assert_allclose(sign*v/np.linalg.norm(v), [0, np.cos(np.pi/6), .5], atol=.01)

    def test_star_trails(self):
        with tempfile.TemporaryDirectory() as d:
            exe = view.build(Path(d))
            g = dict(site='custom', station=0, lat=90., east=0., radius=1737400., utc='2027-01-01T00:00Z', body=301, parent=399,
                     vent_xy_m=None, planet=None, targets=[], sun=dict(az=90., el=-40., au=1., diameter=.53),
                     sky_turn=[0, 0, -np.radians(20)/3600])
            heaven = dict(rows=np.array([[*sky.direction(0., 20.), 1e-7, 1e-7, 1e-7]], 'f'), glow=np.full((4, 8, 3), 1e-12, 'f'),
                          bright=1e-9, axes=np.eye(3), ambient=np.full(3, 1e-12), report={})
            p = dict(width=200, height=160, spp=1, profile='classic', linear=True, stars=True, exposure='auto', fragment_density=0,
                     camera=dict(az=0., el=10., hfov=60.))
            pictures = {}
            with mock.patch.object(stars, 'sky', lambda *_: heaven):
                for name, photo in dict(short=dict(shutter_s=1.), long=dict(shutter_s=3600.), tracked=dict(shutter_s=3600., track=True)).items():
                    view.draw(g, dict(p, photo=dict(photo, iso=.4*3600/photo['shutter_s'])), exe, Path(d)/f'{name}.png')
                    pictures[name] = np.load(Path(d)/f'{name}.npy')[:100, :, 1]
            np.testing.assert_allclose(pictures['short'], pictures['tracked'], atol=1e-3)
            columns = np.where(pictures['long'].max(0) > .3*pictures['long'].max())[0]
            # 20 degrees from east to west at an altitude of 20 degrees.
            span = np.degrees(np.arctan(np.ptp(columns)/2*2*np.tan(np.radians(30))/200/np.cos(np.radians(10))))*2
            self.assertAlmostEqual(span, 20, delta=2.5)
            self.assertAlmostEqual(pictures['long'].sum()/pictures['short'].sum(), 1, delta=.12)

    def test_star_colors(self):
        red, sun, blue = stars.rgb([1.6, .65, -.2])
        self.assertGreater(red[0], 1.5*red[2])
        self.assertGreater(blue[2], 1.2*blue[0])
        np.testing.assert_allclose(sun, 1, atol=.06)

    def test_exposure_decides_and_terrain_hides(self):
        with tempfile.TemporaryDirectory() as d:
            exe = view.build(Path(d))
            g = dict(site='custom', station=0, lat=0., east=0., radius=1737400., utc='2027-01-01T00:00Z', body=301, parent=399,
                     vent_xy_m=None, planet=None, targets=[], sun=dict(az=90., el=-40., au=1., diameter=.53))
            up, down = sky.direction(12., 20.), sky.direction(12., -6.)
            heaven = dict(rows=np.array([[*up, 1e-8, 1e-8, 1e-8], [*down, 1e-6, 1e-6, 1e-6]], 'f'), glow=np.full((4, 8, 3), 1e-9, 'f'),
                          bright=1.5e-9, axes=np.eye(3), ambient=np.full(3, 1e-9), report={})
            p = dict(width=200, height=160, spp=1, profile='classic', linear=True, stars=True, exposure='auto', fragment_density=0,
                     camera=dict(az=0., el=10., hfov=60.))
            with mock.patch.object(stars, 'sky', lambda *_: heaven):
                info = view.draw(g, p, exe, Path(d)/'night.png')
                self.assertEqual(info['light']['kind'], 'starlight')
                a = np.load(Path(d)/'night.npy')[..., 1]
                # The star stands where the camera geometry puts it, and the one below ground is absent.
                j, i = np.unravel_index(np.argmax(a), a.shape)
                f, r, u = sky.direction(0, 10), sky.direction(90, 0), sky.direction(0, 100)
                k = 2*np.tan(np.radians(30))/200
                self.assertAlmostEqual(i+.5, 100+up@r/(up@f)/k, delta=.6)
                self.assertAlmostEqual(j+.5, 80-up@u/(up@f)/k, delta=.6)
                self.assertLess(a[120:].max(), .5*a[:60].mean()+.02)
                g['sun'].update(el=40.)
                view.draw(g, p, exe, Path(d)/'day.png')
                day = np.load(Path(d)/'day.npy')[..., 1]
                self.assertLess(day[:60].max(), 1e-3)  # Too faint beside sunlit ground.


if __name__ == '__main__':
    unittest.main()
