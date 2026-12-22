"""Search, tested shots, importer, orbits and gravity. Everything here runs offline."""
import contextlib
import io
import json
from pathlib import Path
import struct
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

import solar
from engine import adopt, guide, models, place, setup
from observations import ephemeris, orbits, shape, worlds

ROOT = Path(solar.ROOT)


def names(text):
    return [r[1] for r in guide.find(text)]


class Search(unittest.TestCase):
    def test_words_of_a_request(self):
        for text, want in (('land on a comet', 'comet-cliffs'), ('curiosity rover on mars', 'curiosity-gale'), ('osiris-rex sample site', 'bennu-nightingale'),
                           ('black hole', 'shadow-of-m87'), ('falling into a black hole infall', 'last-sky'), ('exoplanet in the habitable zone', 'red-dwarf-day'), ('olympus mons', 'olympus-mons')):
            self.assertIn(want, names(text)[:3], text)

    def test_misspelled_names(self):
        self.assertIn('bennu', names('bennue')[:3])
        with self.assertRaisesRegex(ValueError, 'Did you mean bennu'):
            solar.main(['benu', '--plan'])

    def test_filler_alone(self):
        with self.assertRaises(ValueError):
            guide.find('a picture of the')

    def test_shot_expands_and_takes_more_options(self):
        words = solar.expand(['mars-over-phobos', '--plan'])
        self.assertEqual((words[0], words[-1]), ('phobos', '--plan'))
        self.assertEqual(solar.expand(['phobos']), ['phobos'])


class Setup(unittest.TestCase):
    def test_enters_own_environment_only_when_needed(self):
        with tempfile.TemporaryDirectory() as t:
            python = Path(t)/'python'
            python.touch()
            for have, there, runs in ((True, python, 0), (False, python, 1), (False, Path(t)/'none', 0)):
                with patch.object(setup, 'ready', return_value=have), patch.object(setup, 'PYTHON', there), \
                        patch.object(setup.sys, 'prefix', '/usr'), patch.object(setup.os, 'execv') as go:
                    setup.enter()
                self.assertEqual(go.call_count, runs)


class Park(unittest.TestCase):
    def test_model_stands_in_the_frame(self):
        m, = place.park([dict(name='curiosity')], 90., 50.)
        az = np.degrees(np.arctan2(m['east'], m['north'])) % 360
        self.assertLess(abs(az-90), 20)
        self.assertGreater(np.hypot(m['east'], m['north']), 5)
        given = dict(name='curiosity', east=1., north=2., az=3.)
        self.assertEqual(place.park([given], 0., 50.), [given])
        with self.assertRaisesRegex(ValueError, 'The library has'):
            place.park([dict(name='nothing')], 0., 50.)


class Worlds(unittest.TestCase):
    def test_chosen_moment_shows_the_star(self):
        with contextlib.redirect_stdout(io.StringIO()):
            p = place.scene('toi-700-d', utc='2027-01-01T00:00Z')
        sun = worlds.geometry(p)['sun']
        self.assertTrue(5 < sun['el'] < 40)
        self.assertAlmostEqual(p['camera']['az'], sun['az'], 5)

    def test_transit_at_the_published_epoch(self):
        # 55 Cnc e: the transit seen by Hubble in 2015 must follow from the epoch of 2011.
        q = worlds.systems()['55-cancri']['planets']['e']
        turns = (2457063.2096-q['t0_bjd'])/q['period_d']
        self.assertLess(abs(turns-round(turns)), .01)


class Small(unittest.TestCase):
    def test_orbit_table(self):
        # Position and velocity must agree through the close pass of 2029, where the Earth bends the orbit most.
        d = next(d for d in orbits.small().values() if d['key'] == 'apophis')
        t, step = ephemeris.seconds('2029-04-13T21:46Z'), 60.
        at, v = (np.asarray(x) for x in orbits.state(d, t)[:2])
        ahead, behind = (np.asarray(orbits.state(d, t+k)[0]) for k in (step, -step))
        np.testing.assert_allclose((ahead-behind)/(2*step), v, rtol=1e-4)
        self.assertTrue(.9 < np.linalg.norm(at)/149597870.7 < 1.1)

    def test_gravity_of_a_ball(self):
        # A finely divided sphere pulls like a point, straight down.
        n = 24
        lat, lon = np.meshgrid(np.linspace(-90, 90, n), np.arange(2*n)*180/n, indexing='ij')
        v = np.stack([np.cos(np.radians(lat))*np.cos(np.radians(lon)), np.cos(np.radians(lat))*np.sin(np.radians(lon)), np.sin(np.radians(lat))], -1).reshape(-1, 3)
        f = []
        for i in range(n-1):
            for j in range(2*n):
                a, b, c, d = i*2*n+j, i*2*n+(j+1) % (2*n), (i+1)*2*n+j, (i+1)*2*n+(j+1) % (2*n)
                f += [[a, b, d], [a, d, c]]
        g = shape.pull(v, np.array(f), np.array([0., 0., 1.3]), 1.)
        self.assertLess(np.hypot(g[0], g[1]), 1e-6)
        self.assertAlmostEqual(g[2], -1/1.3**2, delta=.003)


class Adopt(unittest.TestCase):
    def triangle_glb(self, path):
        v = np.array([[0, 0, 0], [2, 0, 0], [0, 1, 0], [0, 0, 4]], '<f4')
        f = np.array([0, 2, 1, 0, 1, 3, 0, 3, 2, 1, 2, 3], '<u2')
        data = v.tobytes()+f.tobytes()
        j = dict(asset=dict(version='2.0'), scene=0, scenes=[dict(nodes=[0])], nodes=[dict(mesh=0)],
                 meshes=[dict(primitives=[dict(attributes=dict(POSITION=0), indices=1, material=0)])],
                 materials=[dict(pbrMetallicRoughness=dict(baseColorFactor=[.2, .4, .6, 1]))],
                 accessors=[dict(bufferView=0, componentType=5126, count=4, type='VEC3'), dict(bufferView=1, componentType=5123, count=12, type='SCALAR')],
                 bufferViews=[dict(buffer=0, byteOffset=0, byteLength=48), dict(buffer=0, byteOffset=48, byteLength=24)], buffers=[dict(byteLength=72)])
        text = json.dumps(j).encode()
        text += b' '*(-len(text) % 4)
        path.write_bytes(b'glTF'+struct.pack('<II', 2, 28+len(text)+len(data))+struct.pack('<I4s', len(text), b'JSON')+text+struct.pack('<I4s', len(data), b'BIN\0')+data)

    def test_scale_axes_and_front(self):
        with tempfile.TemporaryDirectory() as t:
            root = Path(t)
            self.triangle_glb(root/'a.glb')
            with patch.object(adopt, 'ROOT', root), patch.object(models, 'LIBRARY', root/'library/models'):
                adopt.adopt(root/'a.glb', 'thing', length=8.)
                models.load.cache_clear()
                tri, _, info = models.load('thing')
                models.load.cache_clear()
            self.assertEqual(info['size_m'], [4.0, 8.0, 2.0])
            self.assertAlmostEqual(float(tri[..., 2].min()), 0, 3)
            # glTF +z, the front, becomes +y. The peak at z=4 is the only point there.
            front = tri.reshape(-1, 3)[tri.reshape(-1, 3)[:, 1] > 3.99]
            self.assertTrue(len(front) and np.ptp(front, 0).max() < .01)
            self.assertEqual(info['materials'][next(iter(info['materials']))]['color'], [.2, .4, .6])


if __name__ == '__main__':
    unittest.main()
