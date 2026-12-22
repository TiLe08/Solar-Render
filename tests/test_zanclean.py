"""Offline registration, section, pinhole and solar checks for Noto Canyon."""
import math
import unittest
import numpy as np
from bodies.earth.zanclean import survey
from bodies.earth.zanclean import drive


class NotoTests(unittest.TestCase):
    def test_map(self):
        np.testing.assert_allclose(survey.georef(114,193), [15,36+50/60])
        np.testing.assert_allclose(survey.matrix.T@survey.matrix, np.eye(2), atol=1e-12)
        for uv,pixel in zip(survey.rim, survey.data['break_xy']):
            np.testing.assert_allclose(survey.geo(*uv), survey.georef(*pixel), atol=1e-11)
        # Interpolate the active head only on its monotonic transverse interval.
        self.assertTrue(np.all(np.diff(survey.rim[4:,1])>0))

    def test_seismic(self):
        q=survey.profile
        self.assertEqual(len(q),25)
        self.assertTrue(np.all(np.diff(q[:,0])>0))
        self.assertEqual(q[12,0],0)
        self.assertAlmostEqual(q[12,1],(639-537)*3/344*750)
        self.assertGreater(np.interp(430,*q.T)-q[12,1],700)

    def test_camera(self):
        e=drive.config(3840,7)
        self.assertEqual(e['height'],2400)
        np.testing.assert_allclose(e['lon_lat_deg'], [15.29521,36.79296],atol=5e-6)
        np.testing.assert_allclose(drive.solar(),[106.68344,35.11293],atol=.00001)
        a=drive.args(e)
        self.assertEqual(a[0:3],[3840,2400,7])
        self.assertEqual(a[16],len(survey.rim))
        self.assertEqual(len(a),18+2*(len(survey.rim)+len(survey.profile)))
        # Nominal crest at local origin should lie inside the camera cone.
        u,v=e['uv_m']
        theta=(65+math.degrees(math.atan2(-v,-u)))%360
        self.assertLess(abs(theta-e['azimuth_deg']),e['hfov_deg']/2)
        self.assertGreater(e['nominal_speed_m_s']**2,e['gravity_m_s2']*e['nominal_depth_m'])

    def test_reference_projection(self):
        import json
        archive=survey.ROOT.parents[2]/'gallery'
        bounds=json.loads((archive/'footprint-results.txt').read_text())
        self.assertEqual(bounds['total'],bounds['inside'])
        self.assertGreater(bounds['total'],500000)
        x0,y0,x1,y1=bounds['extent_px']
        self.assertTrue(0 < x0 < x1 < 3840)
        self.assertTrue(0 < y0 < y1 < 2400)
        self.assertLess(x0,750)
        self.assertGreater(y1,2100)

    def test_control_exports(self):
        import tempfile
        from pathlib import Path
        from bodies.earth.zanclean import controls
        with tempfile.TemporaryDirectory() as dest:
            controls.write(Path(dest))
            for name in ['Noto.geojson','CIR-07.csv']:
                self.assertEqual((Path(dest)/name).read_text(),(survey.ROOT/name).read_text())
