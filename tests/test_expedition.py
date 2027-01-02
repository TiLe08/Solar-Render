"""Numerical checks for the spectral sky, moving precipitation and diffraction."""
import contextlib
import io
import json
import unittest
from unittest.mock import patch

import numpy as np

import solar
from engine import aurora, spectrum, telescope


class Sky(unittest.TestCase):
    def test_sun_and_ozone(self):
        c = spectrum.column(0., 1.)
        np.testing.assert_allclose(c, 1, atol=.012)
        high = np.exp(-c@spectrum.coefficients(.04, 1))
        low = np.exp(-spectrum.column(0., .09)@spectrum.coefficients(.04, 1))
        self.assertTrue((low < high).all())
        self.assertLess(low[0]/low[-1], high[0]/high[-1])
        self.assertTrue((high < np.exp(-c@spectrum.coefficients(.04, 0))).all())
        self.assertTrue((spectrum.column(0., -.1)>1000).all())

    def test_temperature_and_shoulder(self):
        cool, hot = spectrum.stellar_rgb([3200., 14000.])
        self.assertGreater(cool[0], cool[2])
        self.assertLess(hot[0], hot[2])
        pixels = spectrum.display(np.array([[0.,0.,0.],[8.,2.,.5]]))
        self.assertTrue((pixels[0] == 0).all())
        self.assertGreater(pixels[1, 0], pixels[1, 1])

    def test_motion_is_normalized_and_reproducible(self):
        s = dict(x=np.linspace(-10.,10.,60), y=np.zeros(60), hard=np.arange(60.),
                 soft=np.ones(60), w=np.ones(60), width=.9, glow=.2)
        self.assertIs(aurora.expose([s], 0)[0], s)
        a = aurora.expose([s], 6)[0]
        self.assertAlmostEqual(a['w']@a['hard'], s['w']@s['hard'])
        self.assertGreater(a['y'].std(), .25)
        np.testing.assert_equal(a['x'], aurora.expose([s], 6)[0]['x'])
        # Check the combined splat against averaging separate frames.
        combined = aurora.chart([a], 20., 64, 0., 1)
        individual = [aurora.chart(aurora.expose([s], 0., t), 20., 64, 0., 1)
                      for t in (np.arange(12)+.5)*.5-3]
        np.testing.assert_allclose(combined, np.mean(individual, 0), atol=1e-5)
        with self.assertRaises(ValueError):
            aurora.expose([s], 121)

    def test_earth_shutter(self):
        a = solar.parser().parse_args(['earth', '--shutter','12'])
        with patch('engine.landscape.plan', side_effect=lambda p, online: p):
            p = solar.landscape_plan(a, {'aurora':'curtains'})
            self.assertEqual(p['aurora_seconds'], 12)
            with self.assertRaises(ValueError):
                solar.landscape_plan(a, {})


class Optics(unittest.TestCase):
    def test_flux_and_sampling(self):
        for name in telescope.BANDS:
            psf = telescope.kernels(name, .04)
            self.assertTrue(np.all(psf >= 0))
            np.testing.assert_allclose(psf.sum((0,1)), 1, atol=1e-10)
            r = len(psf)//2
            self.assertGreater(psf[r, r, 2], psf[r, r, 0])
            self.assertGreater(telescope.kernels(name, 100.)[2,2,1], .999)
            frame = np.zeros_like(psf)
            frame[r, r] = [1., 2., 4.]
            np.testing.assert_allclose(telescope.observe(frame, name, .04).sum((0,1)), [1,2,4], atol=1e-9)

    def test_presets(self):
        for command in ('zeel braid','zeel vent','zeel veil --shutter 10','zeel rush',
                        'zeel ice','zeel moor','nursery --telescope hst'):
            with contextlib.redirect_stdout(io.StringIO()) as out:
                solar.main(command.split()+['--plan','--final','--json'])
            note = json.loads(out.getvalue())['expedition']
            self.assertTrue(note['fictional'])
            self.assertEqual(note['size'], [1920,1080])

class Shadow(unittest.TestCase):
    def test_kerr_boundary(self):
        """Bardeen (1973) critical curve vs numerical escape mask, in GM/c²."""
        from black_holes.portrait import portrait
        solar.ROOT.joinpath('.build').mkdir(exist_ok=True)
        pitch = .125
        for a, angle in [(.42, 33.), (.94, 78.)]:
            hole = dict(kind='bare', spin=a, distance=1.e5, tilt=angle)
            mask = portrait.trace(hole, (128, 96), pitch/hole['distance'], 1, 1)[2]
            # Constants of motion of unstable spherical photon orbits.
            r = np.linspace(1+np.sqrt(1-a*a), 4, 60000)
            l = (r*r*(r-3)+a*a*(r+1))/(a*(1-r))
            q = r**3*(4*a*a-r*(r-3)**2)/(a*(r-1))**2
            i = np.radians(angle)
            x = -l/np.sin(i)  # The incoming photon opposes the viewing ray.
            y2 = q+np.cos(i)**2*(a*a-x*x)
            valid = np.flatnonzero(y2>=0)
            mid = valid[np.argmax(y2[valid])]
            for row in (20, 32, 48, 64, 76):
                h2 = ((row-48)*pitch)**2
                limits = []
                for branch in [valid[valid<=mid],valid[valid>=mid][::-1]]:
                    limits.append(np.interp(h2, y2[branch], x[branch]))
                dark = np.flatnonzero(mask[row]<.5)
                measured = (np.array([dark.min()-.5, dark.max()+.5])-64)*pitch
                np.testing.assert_allclose(measured, sorted(limits), atol=pitch)

class Reuse(unittest.TestCase):
    def test_repeat_skips_render_and_corruption_is_detected(self):
        import tempfile
        from pathlib import Path
        from engine import expedition
        from PIL import Image

        def draw(settings, path):
            Image.fromarray(np.arange(64*64, dtype=np.uint8).reshape(64,64)).save(path)
            return dict(settings, contrast_levels=255)

        with tempfile.TemporaryDirectory() as d, patch.object(expedition, 'draw', side_effect=draw) as render:
            folder = Path(d)/'shot'
            cmd = ['zeel-braid','--size','64','64','--out',str(folder)]
            with contextlib.redirect_stdout(io.StringIO()) as log:
                self.assertEqual(solar.main(cmd), 0)
                self.assertEqual(solar.main(cmd), 0)
            self.assertIn('cached', log.getvalue())
            self.assertEqual(render.call_count, 1)
            with self.assertRaisesRegex(ValueError, 'Different scene'):
                solar.main(cmd+['--stops','-1'])
            (folder/'image.png').write_bytes(b'damaged')
            with self.assertRaisesRegex(ValueError, 'Checksum mismatch'):
                solar.main(cmd)
            self.assertEqual(render.call_count, 1)

    def test_review_only_when_needed(self):
        p = dict(expedition=dict(size=[640,360]))
        stats = {'image.png':dict(dark=.1, saturated=0., width=640, height=360)}
        self.assertFalse(solar.review(p, stats, dict(contrast_levels=160)))
        self.assertTrue(solar.review(p, stats, dict(contrast_levels=2)))

    def test_terrain_occlusion_before_tracing(self):
        from engine import zeel
        z = np.zeros((129,129),'f')
        cover = np.full(z.shape,30,'u1')
        cover[95:105,:] = zeel.earth.WATER
        level = dict(step=2, z=z, cover=cover)
        cam = dict(az=0, el=0, hfov=76)
        self.assertTrue(zeel.river_in_view(level, cam, 2., 16/9))
        self.assertFalse(zeel.river_in_view(level, {**cam,'az':180}, 2., 16/9))
        self.assertFalse(zeel.river_in_view(level, {**cam,'el':45}, 2., 16/9))
        z[79:82,:] = 4.
        self.assertFalse(zeel.river_in_view(level, cam, 2., 16/9))

    def test_reduced_zeel_grids(self):
        from engine import zeel
        with patch.object(zeel.earth,'SIZE',129):
            levels = zeel.grids(13)
        self.assertEqual([lv['step'] for lv in levels], list(zeel.earth.STEPS))
        for lv in levels:
            self.assertTrue(np.all(np.isfinite(lv['z'])))
            self.assertTrue(np.all(lv['z'][lv['cover']==zeel.earth.WATER]==0))
        near = levels[0]
        self.assertTrue(near['z'][64,64]>0)
        self.assertGreater(near['rgb'][64,64,0], 3*near['rgb'][64,64,1])
        self.assertTrue(np.any(levels[1]['cover']==zeel.earth.WATER))

    def test_braid_visibility(self):
        p = dict(expedition=dict(command='zeel braid', size=[640,360]))
        stats = {'image.png':dict(dark=.1, saturated=0., width=640, height=360)}
        audit = dict(water_fraction=.08,leaf_fraction=.06)
        meta = dict(contrast_levels=160, audit=audit)
        self.assertFalse(solar.review(p, stats, meta))
        audit.update(water_fraction=.00013)
        self.assertIn('river', solar.review(p, stats, meta)[0])
        audit.update(water_fraction=.08,leaf_fraction=0.)
        self.assertIn('vegetation', solar.review(p, stats, meta)[0])


class Volume(unittest.TestCase):
    def test_scattering(self):
        from engine import dust
        from engine.astro.kernels import adding_doubling_slab, henyey_greenstein_phase
        mu, weights = np.polynomial.legendre.leggauss(48)
        self.assertAlmostEqual(float(2*np.pi*(weights@henyey_greenstein_phase(mu,.47))), 1, places=5)
        slab = adding_doubling_slab(.75, 0)
        self.assertAlmostEqual(slab['T'], np.exp(-.75), places=6)
        self.assertEqual(slab['R'], 0)
        tau = np.full((16,16,16), .75/16)
        direct, single = dust.transport(tau, 1)
        self.assertFalse(single.any())
        _, higher = dust.transport(tau, 4)
        self.assertTrue((higher > 0).all())
        self.assertTrue((direct+ higher < 2.2).all())
        # Uniform source at the center: analytic half-slab attenuation on each axis.
        t=np.full((17,17,17), np.exp(-.75/17))
        center=dust.incident(np.ones_like(t),t)[8,8,8]
        self.assertAlmostEqual(center, 1-np.sqrt(slab['T']), places=6)

    def test_volume_projection(self):
        from engine import dust
        state = dust.solve('shell', 20, 3)
        self.assertLess(state[-1]['max_discrete_divergence'], 1.e-4)
        a = dust.render(state, 'shell', 128, 72, 0)
        b = dust.render(state, 'shell', 128, 72, 22)
        self.assertTrue(np.all(np.isfinite(a)) and np.all(a>=0))
        self.assertGreater(float(abs(a-b).mean()), .01)

    def test_video_transfer(self):
        from engine.astro.kernels import pq_decode,pq_encode
        levels = np.array([0., .001, 50., 203., 1000., 10000.])
        np.testing.assert_allclose(pq_decode(pq_encode(levels)),levels,rtol=1.e-5)
