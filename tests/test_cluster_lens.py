"""Optional cluster lens tests. Base planetary CI does not require SciPy."""
import importlib.util
import json
from pathlib import Path
import unittest
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
FULL=(ROOT/'galaxies/cluster_lens/field.so').is_file()

@unittest.skipUnless(importlib.util.find_spec('scipy'), 'install optional lens dependencies')
class TestClusterLens(unittest.TestCase):
    def setUp(self):
        from galaxies.cluster_lens.model import population
        self.scene=json.loads((ROOT/'galaxies/cluster_lens/scenes/supercluster.json').read_text())
        self.lens,_=population(self.scene)

    def test_scaling(self):
        l=self.lens
        self.assertEqual(l.scale(.12),0)
        self.assertEqual(l.scale(l.z),0)
        self.assertEqual(l.scale(l.zref),1)
        self.assertTrue(0<l.scale(1)<l.scale(2)<1<l.scale(4))
        self.assertAlmostEqual(l.kpc,5.73747,places=4)

    def test_potential_and_derivative(self):
        l=self.lens
        for t in [[5,-7],[-2,1.8],[10.61,-4.66]]:
            _,J,_=l.terms(t)
            np.testing.assert_allclose(J,J.T,atol=1e-12)
            for i,h in enumerate(1e-5*np.eye(2)):
                a,_,u=l.terms(t-h)
                b,_,v=l.terms(t+h)
                self.assertAlmostEqual((v-u)/2e-5,(a[i]+b[i])/2,places=5)
                np.testing.assert_allclose((b-a)/2e-5,(np.eye(2)-J)[:,i],atol=1e-6)

    def test_circular_mass_limit(self):
        from galaxies.cluster_lens.model import Lens,G,C,AS
        l=Lens(.447,2.805,[[0,0,.1,80,240]],[0,0,0])
        np.testing.assert_array_equal(l.terms([0,0])[0],[0,0])
        r=1e7
        a=l.terms([r,0])[0]
        self.assertAlmostEqual(a[0]*r/(4*G*l.mass[0]/C**2*l.beta_ref*AS/l.kpc),1,places=5)
        self.assertEqual(a[1],0)

    def test_source_brightness(self):
        from galaxies.cluster_lens.light import Plane
        y,x=np.indices((64,64),dtype='f')
        im=np.zeros((64,64,3),'f')
        Plane(im,np.abs(x-31.5),y).galaxy(7,12.,32.,6.,.8,.4,23,[1,1,1],'host')
        self.assertGreater(im.sum(),0)
        np.testing.assert_array_equal(im,im[:,::-1])

    @unittest.skipUnless(FULL,'build field.so first')
    def test_fast_grid(self):
        l=self.lens
        a=l.grid(53,42,.35)
        for i,j in [(0,0),(26,20),(46,31)]:
            v=l.terms([(i-26)*.35,(j-20.5)*.35])[0]
            np.testing.assert_allclose(a[:,j,i],v,atol=1e-10)

    @unittest.skipUnless(FULL,'build field.so first')
    def test_reference(self):
        from galaxies.cluster_lens.check import winding
        l=self.lens
        self.assertAlmostEqual(l.critical(2,n=601,pix=.2)[1],23.10,delta=.1)
        p=self.scene['quasar']
        images=l.solve(p,ds=.16)
        self.assertEqual(len(images),9)
        self.assertEqual(np.sign(images[:,2]).sum(),1)
        self.assertAlmostEqual(images[:,3].max(),7872.6,places=1)
        self.assertEqual(len(winding(l,p,1001,.1)),9)

    def test_optics(self):
        from galaxies.cluster_lens.camera import psf
        p=psf(.025,720)
        self.assertAlmostEqual(float(p.sum()),1,places=5)
        self.assertTrue(np.all(p>=0))
        self.assertEqual(p.max(),p[p.shape[0]//2,p.shape[1]//2])
