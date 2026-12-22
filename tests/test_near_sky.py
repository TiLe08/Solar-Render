"""Earth seen from space and blocks on neighboring asteroids. Everything here runs offline."""
import json
import unittest

import numpy as np

from engine import rubble
from observations import atlas, clouds


class Clouds(unittest.TestCase):
    def test_shipped_day_is_used_as_it_is(self):
        path, day, note = clouds.pick('2025-04-13T12:00Z')
        self.assertEqual((path.stem, str(day), note), ('2025-04-13', '2025-04-13', 'clouds of that day'))

    def test_other_days_get_the_same_season_and_say_so(self):
        for utc, month in (('2029-04-13T21:46Z', '04'), ('1972-12-30T00:00Z', '01'), ('2031-07-30T00:00Z', '07'), ('2040-10-01T00:00Z', '10')):
            _, day, note = clouds.pick(utc)
            self.assertEqual(str(day)[5:7], month, utc)
            self.assertIn('not of the day', note)

    def test_map_is_complete_and_plausible(self):
        for path in clouds.FOLDER.glob('*.jpg'):
            a, _ = clouds.chart(path.stem+'T00:00Z', 1000)
            cover = a[..., 0]
            weight = np.cos(np.radians(90-(np.arange(len(a))+.5)*180/len(a)))[:, None]
            mean = float((cover*weight).sum()/(weight.sum()*a.shape[1]))
            self.assertTrue(.2 < mean < .75, (path.name, mean))
            # No seam where the map closes, and no blank rows.
            self.assertLess(abs(cover[:, 0]-cover[:, -1]).mean(), .08, path.name)
            self.assertGreater(cover.max(1).min(), .05, path.name)


class Blocks(unittest.TestCase):
    blocks = dict(per_km2=353, size_m=16.5, slope=3.6, largest_m=93)

    def test_counts_follow_the_paper(self):
        d = rubble.sizes(self.blocks, 100, 8, np.random.default_rng(2))
        self.assertAlmostEqual((d >= 16.5).sum()/35300, 1, delta=.03)
        self.assertAlmostEqual((d >= 33).sum()/(35300*2**-3.6), 1, delta=.08)
        self.assertTrue(d.max() <= 93 and d.min() >= 7.99)

    def test_blocks_sit_on_the_ground_and_face_outward(self):
        v, t = rubble.ball(3)
        p, n, tone, number = rubble.strew(v*400, t, self.blocks, np.array([5000., 0, 0]), np.array([0, 0, 1.]), 10)
        self.assertGreater(number, 200)
        self.assertEqual((len(p), len(p)), (len(n), len(tone)))
        r = np.linalg.norm(p.reshape(-1, 3), axis=1)
        self.assertTrue(330 < r.min() and r.max() < 500, (r.min(), r.max()))
        flat = np.cross(p[:, 1]-p[:, 0], p[:, 2]-p[:, 0])
        self.assertGreater((np.einsum('ij,ij->i', flat, n.mean(1)) > 0).mean(), .99)

    def test_published_counts_are_complete(self):
        for name in ('didymos', 'dimorphos'):
            b = json.loads((atlas.ROOT/'bodies'/name/'body.json').read_text())['shape']['blocks']
            self.assertIn('doi', b['credit'])


if __name__ == '__main__':
    unittest.main()
