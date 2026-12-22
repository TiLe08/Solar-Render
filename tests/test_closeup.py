import os
from pathlib import Path
import tempfile
import unittest
import subprocess
import numpy as np
from PIL import Image
from engine.closeup.film import develop
from engine.closeup.optics import aperture
from engine.closeup.euv import gold

HERE=Path(__file__).resolve().parent/'closeup'

class Checks(unittest.TestCase):
    def test_geometry(self):
        with tempfile.TemporaryDirectory() as td:
            out=Path(td)/'geometry'
            subprocess.run(['g++','-O2','-fopenmp','-std=c++17',str(HERE/'check.cpp'),'-o',out],check=True)
            subprocess.run([out],check=True)
    def test_polar_render(self):
        with tempfile.TemporaryDirectory() as td:
            out=Path(td)/'polar'
            subprocess.run(['g++','-O2','-fopenmp','-std=c++17',str(HERE/'check_polar.cpp'),'-o',out],check=True)
            subprocess.run([out],check=True)
    def test_diffraction_energy(self):
        a=np.zeros((200,320,3),dtype='f')
        a[99,159]=[3100,2250,2130]
        b=aperture(a)
        self.assertTrue(np.all(b>=0))
        np.testing.assert_allclose(a.sum((0,1)),b.sum((0,1),dtype=np.float64),rtol=1.e-6)
    def test_telescope(self):
        a=np.zeros((200,320,3),dtype='f')
        a[:,160:]=0.32
        b=gold(a)
        self.assertTrue(np.isfinite(b).all())
        self.assertGreater(b[100,200,0],b[100,200,2])
    def test_film(self):
        with tempfile.TemporaryDirectory() as td:
            out=Path(td)/'proof.png'
            a=np.zeros((200,320,3),dtype='f')
            a[80:120,160:230]=.9
            a[125,151]=5000
            with np.errstate(invalid='raise'):
                develop(out,a,1.,'Titan')
            with Image.open(out) as im:
                self.assertEqual(im.size,(320,200))
                self.assertTrue('Solar Render' in im.info['Description'])
            a[0,0]=np.nan
            self.assertRaises(ValueError,develop,out,a,1.,'Titan')
