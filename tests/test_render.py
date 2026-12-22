import sys, tempfile,unittest,contextlib,io
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from engine import cloud, run as r
import numpy as np
from PIL import Image

class Regression(unittest.TestCase):
 def test_hili(self):
    g=r.solution('hili',0)
    target=g['planet']
    self.assertAlmostEqual(target['az'],322.83661,4)
    self.assertAlmostEqual(target['el'],26.40675,4)
    self.assertAlmostEqual(target['diameter'],8.01835,4)
    self.assertAlmostEqual(target['lit'],.1556901,6)
    self.assertAlmostEqual(np.linalg.norm(g['vent_xy_m']),20999.16,1)
    self.assertAlmostEqual(r.degrees(2*r.asin(target['radii_km'][0]/target['distance_km'])),target['diameter'],2)
    s=r.direction(g['sun']['az'],g['sun']['el'])
    self.assertGreater(s@target['solar_enu'],.999)
    self.assertAlmostEqual(np.linalg.norm(target['pole_enu']),1.,6)
 def test_coverage(self):
    for k in r.SITES:
        for i in range(1 if k=='apollo17' else 6):
            g=r.solution(k,i);a,sp,sources,dem=r.grid(g,r.ROOT/'data'/(k+'.npz'))
            self.assertTrue(sources)
            self.assertEqual(dem,k=='apollo17')
            self.assertGreater(np.ptp(a[:,:,1]),0)
            if dem:self.assertGreater(np.ptp(a[:,:,0]),1000)
 def test_general(self):
    plans=[r.json.loads((r.ROOT/'bodies'/n/'scenes/default.json').read_text()) for n in cloud.WORLDS]
    for p in plans:
        r.validate(p);g=r.custom(p,False)
        self.assertGreater(g['sun']['el'],0)
        if p['body']==499:
            pack=r.terrain.fetch(g,False)
            a,_,_,dem=r.grid(g,r.ROOT/'data'/(pack+'.npz'))
            self.assertTrue(dem)
            self.assertTrue(-3600<a[256,256,0]<-1000)
 def test_sites(self):
    self.assertAlmostEqual(r.horizons_longitude(499,77.45),-77.45)
    self.assertEqual(r.horizons_longitude(801,-7),353)
    self.assertEqual(r.horizons_longitude(301,-7),353)
 def test_commands(self):
    jobs=r.expand(r.parse('Hili during Voyager 2 August 1989 count=24'),{})
    self.assertEqual(len(set((j['station'],j['frame']) for j in jobs)),24)
    for p in [dict(site='hili',spp=0),dict(site='hili',station=7),dict(site='hili',utc='2001-02-01T04:05Z'),
              dict(site='hili',features=[dict(type='geyser')]),dict(site='hili',camera=dict(fov=12))]:
        with self.assertRaises(ValueError):r.validate(p)
    with self.assertRaises(ValueError):r.parse('Europa and Hili')
    with self.assertRaises(ValueError):r.solution('hili',0,'1971-07-07T04:00Z')
 def test_actual_renderer(self):
    with tempfile.TemporaryDirectory() as d,contextlib.redirect_stdout(io.StringIO()):
        p=dict(site='hili',width=256,height=208,spp=1)
        paths=r.run(p,d)
        im=np.asarray(Image.open(paths[0]))
        self.assertGreater(im[163:].mean(),im[:80].mean()+70)
        self.assertGreater(im[10:55,105:155].max(),60)
        recorded=r.json.loads(paths[0].with_suffix('.json').read_text())
        self.assertFalse(recorded['measured_dem'])
        r.run(p,d)
        self.assertIn('cached',(Path(d)/'batch.json').read_text())
        paths[0].write_bytes(b'broken')
        r.run(p,d)
        self.assertEqual(recorded['png_sha256'],r.digest(paths[0]))
        with self.assertRaises(RuntimeError):r.run(p,d,strict=True)
        self.assertIn('DEM required',(Path(d)/'batch.json').read_text())
if __name__=='__main__':unittest.main()
