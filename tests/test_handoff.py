"""Offline cross-engine and scientific guardrails."""
import contextlib
from datetime import datetime
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from PIL import Image

from engine import bundle
from engine import flyby
from engine import imaging
from observations import maps
from engine import run
import solar
from engine import studies

ROOT = bundle.ROOT


class Geometry(unittest.TestCase):
    def test_real_spacecraft(self):
        for name, observer, distance in [('artemis','Artemis 1',94398.887),('voyager','Voyager 2',39734.7)]:
            p = solar.read(ROOT/solar.FLYBYS[name])
            p.pop('map',None)
            p['color']=[.3]*3
            model=flyby.resolve(p)
            self.assertIn(observer,model['observer'])
            self.assertAlmostEqual(model['distance_km'],distance,delta=.1)
            self.assertLess(model['phase_error_deg'],.001)
            self.assertLess(model['diameter_error_deg'],.00001)
            self.assertTrue(model['disk_fits'])

    def test_table_guard(self):
        p=solar.read(ROOT/solar.FLYBYS['flyby'])
        m=flyby.resolve(p)
        self.assertAlmostEqual(m['observer_east_lat'][0],242.965307,6)
        for override in [dict(center=501),dict(utc='1989-08-25T09:11Z'),dict(body=799)]:
            with self.assertRaises(ValueError):
                flyby.resolve(dict(p,**override))
        raw=solar.read(ROOT/'data/horizons'/f"{p['table']}.json")['result']
        for before,after in [('28866.06','1.00000'),('133.5210','115.0000')]:
            self.assertIn(before,raw)
            with self.assertRaises(ValueError):
                flyby.decode(raw.replace(before,after),899,801,datetime(1989,8,25,9,10))

    def test_regional_bounds(self):
        p=solar.read(ROOT/'bodies/moon/scenes/apollo-survey.json')
        p.update(width=640,height=512,spp=1)
        plan=solar.surface_plan(p,False)
        self.assertTrue(plan['dem'])
        self.assertAlmostEqual(plan['rasters']['dem']['nominal_north_spacing_m'],474,delta=1)
        self.assertFalse(plan['framing']['targets'])
        with self.assertRaisesRegex(ValueError,'patch'):
            solar.surface_plan(dict(p,camera=dict(el=-12,hfov=90)),False)
        with self.assertRaisesRegex(ValueError,'DEM required'):
            solar.surface_plan(dict(site='hili',strict=True),False)

    def test_full_frame(self):
        for name, target in [('hili',899),('mahilani',899),('apollo17',399),('enceladus',699),
                             ('europa',599),('io',599),('pluto',901)]:
            p=solar.preset(name)
            p.pop('camera',None)
            for view in ('landscape','detail'):
                p.update(width=1920,height=1080,spp=1,compose=dict(target=target,view=view))
                if name=='pluto':
                    with self.assertRaisesRegex(ValueError,'horizontal'):
                        solar.surface_plan(p,False)
                else:
                    t=solar.surface_plan(p,False)['framing']['targets'][0]
                    self.assertTrue(t['oblate']['full_disk_clear'])
                    if view=='detail':
                        np.testing.assert_allclose(t['center_px'],[960,540])

    def test_blocked(self):
        p=dict(site='hili',width=96,height=96,spp=4,profile='photo',fragment_density=0,
               roughness=0,features=[],compose=dict(target=899,view='detail'))
        ridge=dict(type='hill',east=-60,north=80,height=110,radius=34)
        with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
            paths=run.run([p,dict(p,features=[ridge])],tmp)
            a,b=[solar.read(path.with_suffix('.json'))['audit']['targets'][0] for path in paths]
            self.assertEqual(a['disk_samples'],b['disk_samples'])
            self.assertGreater(a['sunlit_samples'],200)
            self.assertEqual(a['blocked_fraction'],0)
            self.assertEqual(b['blocked_fraction'],1)


class Inputs(unittest.TestCase):
    def test_photometry_and_registration(self):
        with tempfile.TemporaryDirectory() as tmp:
            src=Path(tmp)/'grid.npy'
            np.save(src,np.full((4,8,3),128,np.uint8))
            manifest=dict(file=src.name,body=899,kind='albedo',grid=[-180,90,8/360],
                          url='https://example.org/test',sha256=bundle.digest(src),scale=1/255,
                          encoding='srgb',product='fixture',epoch='test')
            path=src.with_suffix('.json')
            solar.write(path,manifest)
            (Path(tmp)/'data').mkdir()
            with patch.object(maps,'ROOT',Path(tmp)):
                pack=maps.register('user_test',[path])
                with np.load(pack) as data:
                    self.assertAlmostEqual(float(data['albedo'][0,0,0]),.21586,4)
                with self.assertRaises(FileExistsError):
                    maps.register('user_test',[path])
                src.write_bytes(b'changed')
                with self.assertRaisesRegex(ValueError,'checksum'):
                    maps.register('user_bad',[path])

    def test_nodata(self):
        with tempfile.TemporaryDirectory() as tmp:
            src=Path(tmp)/'dem.npy'
            np.save(src,np.array([[0,1],[2,-9999]]))
            record=dict(body=301,kind='dem',grid=[-180,90,1],url='test',sha256=bundle.digest(src),
                        encoding='meters',product='fixture',epoch='test',nodata=-9999)
            with self.assertRaisesRegex(ValueError,'Nodata'):
                maps.convert(record,src)

    def test_seam(self):
        image=np.zeros((2,4,3))
        image[:,0]=1
        v=flyby.sample(image,-180,np.array([-180,180,540]),np.array([90,-90,0]))
        np.testing.assert_allclose(v,.5)

    def test_sensor(self):
        a=np.zeros((8,8,3),dtype='f')
        a[1,0]=[5,2,1]
        b=imaging.develop(a,3)
        self.assertGreater(b[1,1,0],100)
        self.assertLess(b[1,-1,0],5)
        self.assertEqual(a[1,0,0],5)

    def test_portable(self):
        members=set(bundle.inventory())
        for name in studies.NOTES:
            self.assertIn(studies.guide(name),members)
        self.assertIn('gallery/footprint-results.txt',members)
        for rel in members:
            self.assertNotIn(Path(rel).parts[0],['.build','requests','results','proofs'])
            self.assertNotIn(Path(rel).suffix,['.so','.png','.rgb','.raw','.zip','.pyc'])

    def test_cli_and_cache(self):
        with tempfile.TemporaryDirectory() as tmp:
            command=[sys.executable,str(ROOT/'solar.py'),'apollo17','--strict','--target','earth',
                     '--linear','--size','256','160','--out',tmp]
            def invoke():
                return subprocess.run(command,cwd=ROOT,capture_output=True,text=True)
            result=invoke()
            self.assertEqual(result.returncode,0,result.stderr)
            self.assertLess(len(result.stdout),300)
            self.assertIn('cached',invoke().stdout)
            with Image.open(Path(tmp)/'image.png') as im:
                self.assertEqual(im.size,(256,160))
            (Path(tmp)/'image.npy').write_bytes(b'truncated')
            self.assertIn('Checksum mismatch',invoke().stderr)
