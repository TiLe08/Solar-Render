"""Offline geometry, physical units, camera path and real C++ rendering."""
import subprocess
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from black_holes.lensing.fit import derive
from black_holes.lensing.geometry import check
from black_holes.lensing.render import crossing, MODEL, prepare, trace


class LensTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.fit = json.loads(MODEL.read_text())

    def test_orbit(self):
        fit = self.fit
        self.assertEqual(fit["rv_count"], 76)
        self.assertAlmostEqual(fit["rv_rms_kms"], fit["orbit"]["rms_rv_kms"], places=8)
        for key, value in derive(fit["star"], fit["orbit"]).items():
            self.assertAlmostEqual(fit[key] / value, 1, places=10)
        self.assertAlmostEqual(fit["q_au"], 3.78783, places=5)
        self.assertAlmostEqual(fit["rg_km"], 4.17146, places=5)

    def test_exterior_rays(self):
        for d, angle, shadow in [(72000, .87705494, .01724786), (285000, .43952772, .00435754)]:
            check_angles = check(self.fit, d, 1.6)
            self.assertAlmostEqual(check_angles["einstein_deg"], angle, places=7)
            self.assertAlmostEqual(check_angles["capture_deg"], shadow, places=7)
        with self.assertRaises(ValueError):
            check(self.fit, 72000, 12)

    def test_crossing(self):
        poses = crossing()
        self.assertEqual(poses.shape, (300, 6))
        radius = np.hypot(poses[:, 3], poses[:, 4])
        self.assertTrue(np.allclose(radius, radius[::-1]))
        self.assertGreater(radius[0], 1)
        self.assertLess(radius[150], .25)
        self.assertEqual(np.count_nonzero(np.diff(radius < 1)), 2)
        check(self.fit, 72000, radius.max())

    def test_renderer(self):
        # A centred star forms an annulus. Moving it outside the axis opens two arcs.
        with TemporaryDirectory() as tmp:
            work = Path(tmp)
            prepare(work, self.fit)
            poses = [(4.2, 0, 0, x, 0, 1) for x in (0, 1.5, 0)]
            raw, _ = trace(work, self.fit, 72000, poses, (256, 200, 2, 256), subprocess.PIPE)
            ring, arcs, repeat = np.frombuffer(raw, np.uint8).reshape(3, 200, 256, 3)
            np.testing.assert_array_equal(ring, repeat)
            self.assertLess(ring[100, 128].mean(), 65)
            self.assertGreater(ring[47, 128].mean(), 180)
            self.assertLess(arcs[47, 128].mean(), 70)
            self.assertGreater(arcs[100, 20:120].max(), 180)
            self.assertGreater(arcs[100, 140:].max(), 180)
