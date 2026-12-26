"""Asteroids with moons: rounded shape models, invented relief, tilted orbits and the camera in space. Tests that need the Sun are skipped until its place is cached."""
import functools
import tempfile
import unittest
from pathlib import Path

import numpy as np
from PIL import Image

from engine import hover, library
from observations import ephemeris, minerals, orbits, relief, shape
from observations.remote import Offline

HEKTOR, KLEOPATRA, CLEOSELENE, SKAMANDRIOS, PSYCHE = 2000624, 2000216, 220000216, 120000624, 2000016


def needs_sun(test):
    """The place of the Sun comes from a large file that is fetched in pieces. Without them such a test is skipped."""
    @functools.wraps(test)
    def run(self):
        try:
            test(self)
        except Offline as why:
            self.skipTest(str(why))
    return run


def closed(v, t):
    pair = np.sort(np.stack((t, np.roll(t, -1, 1)), 2), 2).reshape(-1, 2)
    return (np.unique(pair[:, 0]*len(v)+pair[:, 1], return_counts=True)[1] == 2).all()


def volume(v, t):
    a, b, c = v[t].transpose(1, 0, 2)
    return np.einsum('ij,ij->i', a, np.cross(b, c)).sum()/6


class Relief(unittest.TestCase):
    def setUp(self):
        self.body = orbits.small()[KLEOPATRA]
        self.v, self.t, _ = shape.coarse(self.body)

    def test_rounding_keeps_the_measured_corners(self):
        smooth, _ = relief.rounded(self.v, self.t, 3)
        move = np.linalg.norm(smooth[:len(self.v)]-self.v, axis=1)
        self.assertLess(np.percentile(move, 95), 1.)  # Facets are 9 km wide.

    def test_long_edges_are_halved_without_holes(self):
        v, t = relief.even(self.v, self.t, 4.)
        self.assertTrue(closed(v, t))
        self.assertLessEqual(np.linalg.norm(v[t]-v[np.roll(t, -1, 1)], axis=2).max(), 4.)
        self.assertAlmostEqual(volume(v, t)/volume(self.v, self.t), 1, delta=.05)

    def test_relief_repeats_and_stays_small(self):
        p, t = relief.detailed(self.v, self.t, self.body['shape']['relief'], 3.)
        q, _ = relief.detailed(self.v, self.t, self.body['shape']['relief'], 3.)
        self.assertTrue((p == q).all())
        self.assertTrue(closed(p, t))
        self.assertAlmostEqual(volume(p, t)/volume(self.v, self.t), 1, delta=.03)

    def test_invented_moon_has_the_size_asked_for(self):
        v, t = relief.invented([4, 3, 2.5], 10)
        self.assertTrue(closed(v, t))
        np.testing.assert_allclose((v.max(0)-v.min(0))/2, [4, 3, 2.5])


class History(unittest.TestCase):
    def setUp(self):
        self.body = orbits.small()[PSYCHE]
        self.v, self.t, _ = shape.coarse(self.body)

    def test_size_agrees_with_the_radar_model(self):
        # Shepard et al. 2021: 222 km, volume 5.75 +- 0.19 million km3.
        self.assertAlmostEqual(volume(self.v, self.t)/5.75e6, 1, delta=.04)
        value = shape.tones(self.body)[1]
        self.assertTrue(.6 < value.min() < 1 < value.max() < 1.4)

    def test_counts_are_those_of_a_surface_full_of_craters(self):
        r = 2*relief.scars(self.v, self.t, 2., 1., 30., 1, np.zeros(len(self.t)))[:, 3]
        self.assertAlmostEqual(np.log((r > 3).sum()/(r > 9).sum())/np.log(3), 2, delta=.35)

    def test_oldest_craters_come_first_and_large_ones_last_longer(self):
        a = relief.scars(self.v, self.t, 4., 1., 30., 1, np.zeros(len(self.t)))
        age = a[:, 4]**(1/.55)*a[:, 3]
        self.assertTrue((np.diff(age) <= 1e-9).all())

    def test_close_view_is_fine_only_in_the_frame_and_closed(self):
        view = dict(eye=[0, -400, 0], axes=[[0, 1, 0], [1, 0, 0], [0, 0, 1]], wide=.1, high=.1, pixel=.005)
        p, t, ground = relief.lived(self.v, self.t, self.body['shape']['relief'], .5, view)
        self.assertTrue(closed(p, t))
        self.assertAlmostEqual(volume(p, t)/volume(self.v, self.t), 1, delta=.03)
        edge = np.linalg.norm(p[t[:, 0]]-p[t[:, 1]], axis=1)
        front, back = p[t[:, 0]][:, 1] < -80, p[t[:, 0]][:, 1] > 60
        seen = front & (abs(p[t[:, 0]][:, 0]) < 15) & (abs(p[t[:, 0]][:, 2]) < 15)
        self.assertGreater(np.median(edge[back]), 3*np.median(edge[seen]))
        fresh, lean = ground.T
        self.assertTrue(0 <= fresh.min() and .3 < fresh.max() <= 1 and 20 < lean.max() < 90)

    @needs_sun
    def test_season_agrees_with_the_mission_plan(self):
        # NASA maps the south from late 2029 because the Sun stands there, and the north in 2031.
        e = ephemeris.shared(False)
        for utc, low, high in (('2029-12-01T00:00Z', -45, -25), ('2031-08-15T00:00Z', 0, 15)):
            _, axes, sun = hover.places(e, [self.body], ephemeris.seconds(utc))
            lat = np.degrees(np.arcsin(axes[0][2]@sun/np.linalg.norm(sun)))
            self.assertTrue(low < lat < high, lat)


class Moons(unittest.TestCase):
    def test_orbit_closes_and_reaches_both_ends(self):
        q = dict(a_km=1000., e=.3, i=30., node=40., peri=50., peri_jd=2451545., period_d=2.)
        pole = np.array([0, 0, 1.])
        r = [orbits.moon(q, 86400*d, pole) for d in (0, 1, 2)]
        self.assertAlmostEqual(np.linalg.norm(r[0]), 700, places=3)
        self.assertAlmostEqual(np.linalg.norm(r[1]), 1300, places=3)
        np.testing.assert_allclose(r[0], r[2], atol=1e-6)

    def test_orbits_agree_with_the_mass_of_the_asteroid(self):
        small = orbits.small()
        for i, d in small.items():
            q = d['orbit'].get('elements')
            if q:  # Close to a long asteroid, moons run a few percent faster than around a ball.
                gm = small[d['orbit']['around']]['shape']['gm_km3s2']
                self.assertAlmostEqual(4*np.pi**2*q['a_km']**3/(q['period_d']*86400)**2/gm, 1, delta=.09, msg=d['name'])

    def test_skamandrios_is_farther_out_than_the_printed_623_km(self):
        # Marchis et al. 2014 list it up to 1160 km from Hektor in projection.
        e, far = ephemeris.shared(False), []
        for hour in range(0, 72, 3):
            et = ephemeris.seconds(f'2006-07-{16+hour//24}T{hour%24:02}:00Z')
            far.append(np.linalg.norm(e.state(SKAMANDRIOS, et)[0]-e.state(HEKTOR, et)[0]))
        self.assertGreater(max(far), 1160)

    def test_unknown_place_on_the_orbit_is_said(self):
        self.assertEqual(orbits.doubts([CLEOSELENE], '2008-09-21T07:00Z'), [])
        self.assertIn('CleoSelene', orbits.doubts([CLEOSELENE], '2027-01-01T00:00Z')[0])


class Hover(unittest.TestCase):
    @needs_sun
    def test_moon_in_front_and_asteroid_behind_are_both_in_frame(self):
        q = hover.resolve(dict(hover='kleopatra', beside='cleoselene', utc='2008-09-21T07:00Z'))
        rows = {b['key']: b for b in q['bodies']}
        self.assertTrue(rows['kleopatra']['in_frame'] and rows['cleoselene']['in_frame'])
        self.assertLess(rows['cleoselene']['distance_km'], rows['kleopatra']['distance_km'])
        self.assertGreater(np.dot(q['axes'][2], q['sun']), 0)  # Light from above, or craters look like domes.

    def test_wrong_requests_are_explained(self):
        for p in (dict(hover='mars'), dict(hover='kleopatra', beside='skamandrios'), dict(hover='kleopatra', speed=3), dict(hover='kleopatra', away_km=20)):
            with self.assertRaises(ValueError, msg=str(p)):
                hover.resolve(p)

    @needs_sun
    def test_low_camera_sees_ground_and_horizon(self):
        p = dict(hover='psyche', at=[-5, 150], altitude_km=75, lens=[130, -68, 55], utc='2030-06-15T00:00Z')
        q = hover.resolve(dict(p, width=96, height=60, spp=2))
        with tempfile.TemporaryDirectory() as folder:
            meta = hover.draw(q, Path(folder)/'image.png', 'preview')
        self.assertTrue(.4 < meta['bodies'][0]['share_of_frame'] < .95)
        for wrong in (dict(p, tilt=30), {k: v for k, v in p.items() if k != 'altitude_km'}, dict(p, altitude_km=1)):
            with self.assertRaises(ValueError, msg=str(wrong)):
                hover.resolve(wrong)

    @needs_sun
    def test_what_if_is_labeled_and_leaves_the_real_body_alone(self):
        p = dict(hover='psyche', utc='2029-08-15T03:03Z', tilt=115, turn=250, width=160, height=100, spp=1)
        with tempfile.TemporaryDirectory() as folder:
            q = hover.resolve(dict(p, what_if='bare-metal'))
            meta = hover.draw(q, Path(folder)/'a.png', 'preview')
            plain = hover.draw(hover.resolve(p), Path(folder)/'b.png', 'preview')
            image = Image.open(Path(folder)/'a.png')
            corner = np.asarray(image.convert('L'))[-14:, :90]
        self.assertIn('SPECULATIVE', image.info['Description'])
        self.assertGreater(corner.max(), 90)  # The words in the picture.
        self.assertTrue(.15 < meta['bodies'][0]['bare_metal_share'] < .5)
        self.assertNotIn('bare_metal_share', plain['bodies'][0])
        self.assertIn('speculative', hover.notes(q, meta, dict(summary=''), 'again').split('## Measured')[0])
        self.assertTrue(hover.summary(q).startswith('SPECULATIVE'))
        with self.assertRaises(ValueError):
            hover.resolve(dict(p, what_if='gold'))

    def test_colors_of_minerals_and_films(self):
        r, g, b = minerals.powder('goethite')
        self.assertTrue(r > 1.5*g > 3*b)  # Rust.
        np.testing.assert_allclose(minerals.color(np.full(31, .5)), .5, atol=.01)
        bare, straw, purple, blue = minerals.film('magnetite', [0, 20, 42, 65])
        np.testing.assert_allclose(bare, [.53, .51, .49], atol=.02)  # Plain iron.
        self.assertTrue(straw[0] > straw[1] > 1.5*straw[2])
        self.assertTrue(purple[1] < min(purple[0], purple[2]))
        self.assertTrue(blue[2] > 1.5*blue[1] > 1.5*blue[0])

    def test_compounds_keep_the_measured_color(self):
        real = hover.body('psyche')
        d = hover.variant(real, 'metal-compounds')
        v, t, ground = relief.mesh(d, 2.5)
        more, shares = relief.painted(d, v[t].mean(1), ground[t].mean(1))
        color = (more*d['disk']['color']).mean(0)
        plain = np.array(real['disk']['color'])
        np.testing.assert_allclose(color/color[1], plain/plain[1], atol=.03)
        np.testing.assert_allclose(color, plain, rtol=.08)
        self.assertTrue(.015 < shares['goethite'] < .035)

    @needs_sun
    def test_stretched_colors_are_marked(self):
        p = dict(hover='psyche', what_if='metal-compounds', utc='2029-08-15T03:03Z', tilt=115, turn=250, width=160, height=100, spp=1)
        chroma = []
        with tempfile.TemporaryDirectory() as folder:
            for k in (1, 3):
                q = hover.resolve(dict(p, stretch=k))
                meta = hover.draw(q, Path(folder)/'a.png', 'preview')
                a = np.asarray(Image.open(Path(folder)/'a.png')).astype(float)
                chroma.append((a.max(2)-a.min(2)).mean())
        self.assertGreater(chroma[1], 1.5*chroma[0])
        self.assertIn('3 times stronger', hover.summary(q))
        self.assertIn('3 times stronger', hover.notes(q, meta, dict(summary=''), 'again'))
        with self.assertRaises(ValueError):
            hover.resolve(dict(p, stretch=.5))

    @needs_sun
    def test_roll_turns_the_picture_and_nothing_else(self):
        a, b = (hover.resolve(dict(hover='psyche', utc='2029-08-15T03:03Z', tilt=115, turn=250, away_km=1000, roll=r)) for r in (0, 90))
        np.testing.assert_allclose(a['eye_km'], b['eye_km'])
        np.testing.assert_allclose(a['axes'][2], -np.array(b['axes'][1]), atol=1e-9)

    @needs_sun
    def test_picture_and_caption(self):
        q = hover.resolve(dict(hover='hektor', beside='skamandrios', utc='2006-07-16T18:42Z', width=96, height=60, spp=1))
        with tempfile.TemporaryDirectory() as folder:
            meta = hover.draw(q, Path(folder)/'image.png', 'preview')
            a = np.asarray(Image.open(Path(folder)/'image.png').convert('L'))
        self.assertGreater((a > 60).mean(), .08)
        self.assertGreater((a < 10).mean(), .4)
        self.assertTrue(all(b['share_of_frame'] > .005 and b['share_lit'] > .3 for b in meta['bodies']))
        text = hover.notes(q, meta, dict(summary=''), 'again')
        measured, modeled = text.split('## Modeled or assumed')
        self.assertIn('Large shape of Hektor', measured)
        self.assertIn('The whole shape of Skamandrios', modeled)

    def test_tested_shots_are_valid(self):
        for name in ('kleopatra-and-cleoselene', 'hektor-and-skamandrios', 'psyche-portrait', 'psyche-low-orbit', 'psyche-bare-metal', 'psyche-bare-metal-low-orbit'):
            library.check_shot(name)


if __name__ == '__main__':
    unittest.main()
