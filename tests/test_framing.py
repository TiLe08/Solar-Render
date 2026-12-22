from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from engine import cloud
from engine import framing
from engine import run


class CameraTests(unittest.TestCase):
    def check_disk(self, az, el=15, diameter=4):
        target = dict(az=az, el=el, diameter=diameter)
        return framing.disk(target, dict(az=0, el=15, hfov=60), 800, 600)

    def test_center_and_wrap(self):
        for az in (0, 360):
            d = self.check_disk(az)
            self.assertEqual(d['state'], 'inside frame')
            self.assertAlmostEqual(d['center_px'][0], 400)
            self.assertAlmostEqual(d['center_px'][1], 300)
        self.assertLess(self.check_disk(359)['center_px'][0], 400)

    def test_edges(self):
        self.assertEqual(self.check_disk(31)['state'], 'possibly clipped')
        self.assertEqual(self.check_disk(0, 1)['state'], 'crosses horizontal')
        self.assertEqual(self.check_disk(0, -5)['state'], 'below horizontal')
        behind = self.check_disk(180)
        self.assertIsNone(behind['center_px'])
        self.assertEqual(behind['state'], 'outside frame')

    def test_catalog_offline(self):
        for scene in cloud.CATALOG:
            with self.subTest(scene=scene):
                report = list(run.inspect_sky(cloud.catalog(scene), dict(width=640, height=512, spp=1)))
                self.assertGreater(len(report), 0)
                if scene == 'Hili-24':
                    self.assertEqual(len(report), 24)
                if scene == 'Pluto':
                    self.assertEqual(report[0]['framing']['targets'][0]['state'], 'below horizontal')
                if scene == 'Hili':
                    p = report[0]['framing']['targets'][0]
                    self.assertEqual(p['id'], 899)
                    self.assertAlmostEqual(p['frame_margin_deg'], 4.384, places=2)
        with self.assertRaises(ValueError):
            cloud.catalog('not-a-catalog-scene')
