"""Flights inside the air of planets without ground."""
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from engine import flight, library, skies
from observations import atlas, worlds

WORLDS = ['jupiter', 'saturn', 'uranus', 'neptune', 'hd-189733-b']


class Flight(unittest.TestCase):
    def draw(self, **p):
        with tempfile.TemporaryDirectory() as d:
            q = flight.resolve(dict(dict(light=[30, 90], camera=dict(az=0, el=5, hfov=60), width=96, height=54, spp=1), **p))
            meta = flight.draw(q, d+'/a.png')
            return meta, np.asarray(Image.open(d+'/a.png'), float)

    def test_worlds(self):
        for name in WORLDS:
            self.assertTrue(flight.flies(name))
            library.check_flight(flight.world(name))
        for name in ('mars', 'earth', 'io', 'trappist-1-e', 'nowhere'):
            self.assertFalse(flight.flies(name))

    def test_pressure(self):
        d = flight.world('jupiter')
        self.assertAlmostEqual(flight.height(d['air'], 1.), 0)
        self.assertLess(flight.height(d['air'], 2.), 0)
        low, high = [c['base_m'] for c in flight.decks(d, dict(clouds=[dict(type='hydrosulfide-deck'), dict(type='ammonia-deck')]))['clouds']]
        self.assertLess(low, high)
        with self.assertRaises(ValueError):
            flight.decks(d, dict(clouds=[dict(type='ammonia-deck', base_bar=50)]))

    def test_bad_flights(self):
        for bad in (dict(flight='mars'), dict(flight='jupiter', height_km=9000), dict(flight='jupiter', camera=dict(az=0, el=0, hfov=170)), dict(flight='jupiter', speed=3)):
            with self.assertRaises(ValueError):
                flight.resolve(dict(dict(light=[30, 90]), **bad))
        with self.assertRaises(ValueError):
            skies.check_clouds([dict(type='ammonia-deck', color=[2, 1, 1])])

    def test_locked_star(self):
        q = flight.resolve(dict(flight='hd-189733-b', lat=0, east=-60))
        self.assertAlmostEqual(q['sun']['el'], 30, 1)
        self.assertAlmostEqual(q['sun']['az'], 90, 1)
        s, own = worlds.find('hd-189733-b')
        g = worlds.geometry(dict(world='hd-189733-b', lat=0, east=-60, utc='2027-01-01T00:00Z'))
        self.assertAlmostEqual(g['sun']['el'], 30, delta=3)  # Seen from the surface instead of the center.
        self.assertAlmostEqual(g['sun']['diameter'], flight.world('hd-189733-b')['star']['diameter_deg'], delta=.6)

    def test_methane_makes_neptune_blue_and_ammonia_jupiter_cream(self):
        _, blue = self.draw(flight='neptune', height_km=30, weather='clear', camera=dict(az=0, el=-30, hfov=60))
        r, g, b = blue.mean((0, 1))
        self.assertGreater(b, 1.3*r)
        meta, cream = self.draw(flight='jupiter', height_km=60, camera=dict(az=0, el=-30, hfov=60))
        r, g, b = cream.mean((0, 1))
        self.assertGreater(r, 1.05*b)
        self.assertGreater(meta['cloud_in_view'], .6)

    def test_rings(self):
        full = lambda k: dict(atlas.body(k), radius_m=atlas.body(k)['air']['radius_m'])
        d = full('saturn')
        q = flight.resolve(dict(flight='saturn', lat=25, light=[40, 180], height_km=100, camera=dict(az=180, el=20, hfov=90)))
        empty = np.concatenate([np.zeros((90, 160, 3)), np.ones((90, 160, 3))], 2)
        lit = flight.rings(d, q, empty, 0.)
        self.assertGreater(lit.max(), .05)
        # Rings lie over the equator: seen from the north they stand in the south only.
        north = flight.rings(d, dict(q, camera=dict(az=0, el=20, hfov=60)), empty, 0.)
        self.assertEqual(north.max(), 0)
        self.assertEqual(flight.rings(full('jupiter'), q, empty, 0.).max(), 0)

    def test_lightning_of_a_deep_storm(self):
        w = dict(clouds=[dict(type='jupiter-storm', shape='storm-c', at=[0, 200])], wind_from=270)
        scene = dict(flight='jupiter', light=[-25, 0], height_km=36, camera=dict(az=0, el=4, hfov=60))
        dark, _ = self.draw(weather=w, **scene)
        lit, _ = self.draw(weather=dict(w, lightning=dict(flashes=2, shutter_s=8, energy_mj=6000)), **scene)
        self.assertLess(lit['exposure'], .2*dark['exposure'])


if __name__ == '__main__':
    unittest.main()
