"""Moons of planets at other stars: orbits, places in the sky, and a small render. No network."""
import copy
import json
from pathlib import Path
import tempfile
import unittest
from unittest import mock

import numpy as np

from engine import exomoon, landscape
from observations import atlas, earth
from tests.test_landscape import levels

ROOT = Path(__file__).resolve().parents[1]
SCENE = json.loads((ROOT/'library/exomoons/scenes/ember-sunset.json').read_text())
EMBER = exomoon.load('ember')


class Orbits(unittest.TestCase):
    def test_known_system(self):
        """Io, Jupiter and the Sun give the known month, year and sizes."""
        q = dict(star=dict(mass_sun=1, radius_sun=1, teff_k=5772), planet=dict(mass_jupiter=1, radius_jupiter=1, a_au=5.2044),
                 moon=dict(mass_earth=.015, radius_earth=.286, a_km=421800))
        f = exomoon.facts(q)
        self.assertAlmostEqual(f['month_days'], 1.769, delta=.01)
        self.assertAlmostEqual(f['year_days'], 4333, delta=5)
        self.assertAlmostEqual(f['light_received_earth'], 1/5.2044**2, places=5)
        self.assertAlmostEqual(f['planet_diameter_deg'], 19.5, delta=.1)

    def test_lost_moons_are_refused(self):
        for a in (60000, 1.2e6):
            q = copy.deepcopy(EMBER)
            q['moon']['a_km'] = a
            with self.assertRaises(ValueError):
                exomoon.facts(q)


class Sky(unittest.TestCase):
    def test_planet_stays_and_star_sets_in_the_west(self):
        a, b = (exomoon.sky_at(EMBER, 30, 40, el) for el in (2, 25))
        self.assertAlmostEqual(a['planet']['az'], b['planet']['az'])
        self.assertAlmostEqual(a['star']['el'], 2)
        self.assertTrue(250 < a['star']['az'] < 290)
        self.assertTrue(70 < exomoon.sky_at(EMBER, 30, 40, 2, evening=False)['star']['az'] < 110)
        self.assertGreater(exomoon.sky_at(EMBER, 0, 0, 40)['planet']['el'], 89.9)

    def test_phase_follows_distance_from_star(self):
        s = exomoon.sky_at(EMBER, 0, 50, 0.)
        self.assertAlmostEqual(s['planet']['lit'], (1-np.cos(np.radians(s['planet']['from_star'])))/2)
        self.assertLess(s['planet']['lit'], .2)

    def test_turn_moves_all_alike(self):
        a, b = (exomoon.sky_at(EMBER, 50, 45, 3, turn=t) for t in (0, 25))
        for k in ('star', 'planet'):
            self.assertAlmostEqual((b[k]['az']-a[k]['az']) % 360, 25, places=6)
            self.assertAlmostEqual(b[k]['el'], a[k]['el'], places=6)

    def test_hidden_star(self):
        self.assertEqual(exomoon.sky_at(EMBER, 0, 88, 2)['star']['visible'], 0)
        self.assertEqual(exomoon.sky_at(EMBER, 60, 45, 2)['star']['visible'], 1)
        share = [exomoon.sky_at(EMBER, 60, 45, el)['star']['visible'] for el in (17.2, 16.9, 16.7, 16.5, 16.2)]
        self.assertEqual(share, sorted(share))
        self.assertTrue(0 < share[2] < 1, share)


class Scenes(unittest.TestCase):
    def test_rules(self):
        landscape.validate(SCENE)
        for change in (dict(utc='2024-01-01T00:00Z'), dict(weather='real'), dict(world=dict(name='nowhere', lat=0, east=0, star_el=1)), dict(plants=[dict(type='oak', at=[0, 5], height_m=1)]),
                       dict(crop=[.5, 0, .2, 1]), dict(world=dict(name='ember'))):
            with self.assertRaises(ValueError, msg=str(change)):
                landscape.validate({**SCENE, **change})

    def test_picture(self):
        """The planet stands where geometry puts it, and its lit edge faces the star."""
        land = levels(rgb=(.05, .08, .03), cover=earth.FOREST)
        meta = dict(radius_m=6371000., spacing_m=30, bare_earth_product=False, trees_found=0, sources=[])
        q = dict(copy.deepcopy(SCENE), weather='clear', width=160, height=100, spp=4, linear=True, grass=0, stone_share=0, roughness=0, tree_height=2, plants=[], eye=40)
        with tempfile.TemporaryDirectory() as d, mock.patch.object(earth, 'land', lambda *a, **k: (copy.deepcopy(land), np.zeros((0, 4), 'f'), meta)), \
                mock.patch.object(atlas, 'disk', lambda *a: (np.full((32, 64, 3), .5, 'f'), dict(credit='test'))):
            plan = landscape.plan(q)
            record = landscape.draw(plan, Path(d)/'a.png')
            a = np.load(Path(d)/'a.npy')@np.array([.2126, .7152, .0722])
        p, s, cam = plan['geometry']['planet'], plan['geometry']['sun'], plan['camera']

        def pixel(v):
            az, el = (np.radians(cam[k]) for k in ('az', 'el'))
            f, r = np.array([np.sin(az)*np.cos(el), np.cos(az)*np.cos(el), np.sin(el)]), np.array([np.cos(az), -np.sin(az), 0])
            v = np.asarray(v)/np.linalg.norm(v)
            k = 2*np.tan(np.radians(cam['hfov']/2))/160
            return 80+v@r/(v@f)/k, 50-v@np.cross(r, f)/(v@f)/k
        center, light = np.array(p['direction']), np.array(s['direction'])
        side = light-center*(light@center)
        side = side/np.linalg.norm(side)*np.tan(p['radius'])
        bright, dark, beyond = (a[int(y), int(x)] for x, y in (pixel(center+side*k) for k in (.95, -.5, 1.15)))
        self.assertGreater(bright, 1.5*beyond)
        self.assertGreater(bright, 1.5*dark)
        self.assertGreater(record['audit']['sun_pixels'], 0)
        # Red light, but not colored twice: the tint of the star keeps some blue.
        tint = record['audit']['star_tint']
        self.assertTrue(tint[0] > tint[1] > tint[2] > .3)

    def test_night(self):
        """The full planet lights the ground, and the moon's own shadow falls where the star, the moon and the planet put it."""
        land = levels(rgb=(.05, .08, .03), cover=earth.FOREST)
        meta = dict(radius_m=6371000., spacing_m=30, bare_earth_product=False, trees_found=0, sources=[])
        q = dict(copy.deepcopy(SCENE), weather='clear', width=200, height=200, spp=4, linear=True, grass=0, stone_share=0, roughness=0, rills=0, tree_height=2, plants=[], eye=40)
        q['world'].update(star_el=-19.5, evening=False)
        q['camera'] = dict(az=229.4, el=19.9, hfov=26)
        with tempfile.TemporaryDirectory() as d, mock.patch.object(earth, 'land', lambda *a, **k: (copy.deepcopy(land), np.zeros((0, 4), 'f'), meta)), \
                mock.patch.object(atlas, 'disk', lambda *a: (np.full((32, 64, 3), .5, 'f'), dict(credit='test'))):
            plan = landscape.plan(q)
            record = landscape.draw(plan, Path(d)/'a.png')
            a = np.load(Path(d)/'a.npy')@np.array([.2126, .7152, .0722])
        self.assertEqual(plan['sources'], [])
        size = plan['geometry']['planet']['radius']
        # A bright ball sends back between a third and all of the light that its disk could.
        self.assertTrue(.33 < record['audit']['planet_light']/(np.sin(size)**2*.85) < 1, record['audit']['planet_light'])
        planet, star = np.array(plan['geometry']['planet']['direction']), np.array(plan['geometry']['sun']['direction'])
        moon = np.array([0, 0, -EMBER['moon']['radius_earth']*exomoon.EARTH_KM/plan['geometry']['planet']['distance_km']])
        away = moon-planet
        along = away@star
        point = moon-star*(along-np.sqrt(along**2-away@away+np.sin(size)**2))
        az, el = np.radians(229.4), np.radians(19.9)
        f, r = np.array([np.sin(az)*np.cos(el), np.cos(az)*np.cos(el), np.sin(el)]), np.array([np.cos(az), -np.sin(az), 0])
        k = 2*np.tan(np.radians(13))/200
        x, y = 100+point@r/(point@f)/k, 100-point@np.cross(r, f)/(point@f)/k
        around = [a[int(y+16*np.sin(t)), int(x+16*np.cos(t))] for t in np.arange(0, 6.2, .8)]
        self.assertLess(a[int(y), int(x)], .4*np.median(around))

    def test_eclipse(self):
        """With the star behind the planet only the rim next to it glows, and real stars come out."""
        land = levels(rgb=(.05, .08, .03), cover=earth.FOREST)
        meta = dict(radius_m=6371000., spacing_m=30, bare_earth_product=False, trees_found=0, sources=[])
        q = dict(copy.deepcopy(SCENE), weather='clear', width=240, height=240, spp=16, linear=True, grass=0, stone_share=0, roughness=0, rills=0, tree_height=2, plants=[], eye=40)
        q['world'].update(star_el=17.45, season=52)
        q['camera'] = dict(az=229.1, el=19.9, hfov=26)
        with tempfile.TemporaryDirectory() as d, mock.patch.object(earth, 'land', lambda *a, **k: (copy.deepcopy(land), np.zeros((0, 4), 'f'), meta)), \
                mock.patch.object(atlas, 'disk', lambda *a: (np.full((32, 64, 3), .5, 'f'), dict(credit='test'))):
            plan = landscape.plan(q)
            record = landscape.draw(plan, Path(d)/'a.png')
            a = np.load(Path(d)/'a.npy')@np.array([.2126, .7152, .0722])
        self.assertEqual(plan['sources'], [])
        # Brighter than a hundredth of our full Moon (2.5e-6 of sunlight), dimmer than ten of them.
        self.assertTrue(2.5e-8 < record['audit']['rim_light'] < 2.5e-5)
        self.assertGreater(record['audit']['stars_traced'], 20)
        y, x = np.unravel_index(np.argsort(a.ravel())[-40:], a.shape)
        k = 2*np.tan(np.radians(13))/240
        off = np.degrees(np.arctan(np.hypot(x+.5-120, y+.5-120)*k))
        self.assertTrue(np.all((off > 8.9) & (off < 9.9)), off)
        # The star hides to the lower right of the middle of the planet.
        self.assertGreater(np.mean(x), 120+40)
        self.assertGreater(np.mean(y), 120)


if __name__ == '__main__':
    unittest.main()
