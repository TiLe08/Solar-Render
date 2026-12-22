from pathlib import Path
import json
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from PIL import Image

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from engine import run
from observations import sky


class SurfaceTests(unittest.TestCase):
    def test_fragment_input(self):
        for value in (0, 0.25, 4):
            run.validate(dict(site="apollo17", fragment_density=value))
        for value in (-1, float("nan"), 4.1, True):
            with self.assertRaises(ValueError):
                run.validate(dict(site="apollo17", fragment_density=value))

    def test_fragment_visibility(self):
        job = dict(site="apollo17", width=256, height=160, spp=1,
                   camera=dict(az=12, el=-6, hfov=65), seed=8)
        with tempfile.TemporaryDirectory() as d:
            paths=run.run([dict(job,fragment_density=f) for f in [0,2,2]],d)
            old, new, again = [np.asarray(Image.open(p)) for p in paths]
            # Geometry changes on the ground, never in the high sky.
            self.assertTrue(np.array_equal(new,again))
            self.assertTrue(np.array_equal(old[:8],new[:8]))
            self.assertGreater(np.mean(np.any(old[-65:]!=new[-65:],axis=2)),.005)
            self.assertEqual(json.loads(paths[1].with_suffix('.json').read_text())['fragment_density'],2)

    def test_observer_longitudes(self):
        self.assertAlmostEqual(sky.horizons_longitude(501,40.01636),-40.01636)
        self.assertAlmostEqual(sky.horizons_longitude(501,-321.2),-38.8)
        mars = run.parse("Mars")
        g=sky.custom(mars,False)
        self.assertGreater(g['sun']['el'],30)
        cached=sky.ROOT/'data'/'horizons'/g['sun']['source']
        changed=cached.read_text().replace('282.55, 18.42','77.45, 18.42')
        with patch.object(Path,'read_text',return_value=changed):
            with self.assertRaisesRegex(ValueError,'observer'):
                sky.custom(mars,False)
