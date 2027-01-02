"""Ideal Fraunhofer imaging. Angular sampling is in arcseconds per pixel."""
from functools import lru_cache

import numpy as np

# Diameter (m), nominal wavelengths in RGB display order (nm). The infrared
# bands are a representative false-color composite, not actual filter curves.
BANDS = {'jwst': (6.5, (2100, 1500, 950)), 'hst': (2.4, (660, 545, 435)),
         'roman': (2.4, (1840, 1290, 870))}


def pupil(name, n=256):
    y, x = (np.indices((n, n))-(n-1)/2)/n
    r = np.hypot(x, y)
    if name == 'jwst':
        mask = np.zeros_like(x, bool)
        for i in range(-2, 3):
            for j in range(-2, 3):
                if 0 < max(abs(i), abs(j), abs(i+j)) <= 2:
                    u, v = abs(x-.193*(i+.5*j)), abs(y-.193*.8660254*j)
                    mask |= np.maximum(u, .5*u+.8660254*v) < .095
        angles = (90, 225, 315)
    else:
        mask = (r < .5) & (r > (.165 if name == 'hst' else .155))
        angles = np.arange(0, 360, 90 if name == 'hst' else 60)+45
    for a in np.radians(angles):
        mask &= (abs(x*np.sin(a)-y*np.cos(a)) > .004) | (x*np.cos(a)+y*np.sin(a) < 0)
    return mask


@lru_cache(6)
def kernels(name, scale):
    """Integrate the diffraction pattern over the detector. Normalize finite support."""
    from scipy.sparse import csr_matrix
    if not np.isfinite(scale) or scale < .001:
        raise ValueError('Telescope sampling must be at least .001 arcsec/pixel')
    diameter, bands = BANDS[name]
    n, size = 256, 1536
    power = np.abs(np.fft.fftshift(np.fft.fft2(pupil(name, n), s=(size, size))))**2
    radius = min(320, max(2, int(np.ceil(68*206265e-9*max(bands)/diameter/scale))))
    side = radius*2+1
    result = []
    for nm in bands:
        # Uniform illustrative bandpass, 26 percent wide. Project the FFT
        # sample cells by exact interval overlap, avoiding gaps at fine scales.
        grid = np.zeros((side, side))
        for wave in np.linspace(.87*nm, 1.13*nm, 17):
            step = 206265e-9*wave/diameter*n/size/scale
            centers = (np.arange(size)-size//2)*step
            dist = abs(np.arange(-radius, radius+1)[:, None]-centers)
            overlap = np.clip(.5*(1+step)-dist, 0, min(1., step))
            S = csr_matrix(overlap/step)
            grid += S @ (S @ power).T
        result.append(grid/grid.sum())
    return np.stack(result, -1)


def observe(light, name, scale):
    from scipy.signal import fftconvolve
    k = kernels(name, scale)
    return np.maximum(0, np.stack([fftconvolve(light[..., i], k[..., i], 'same')
                                    for i in range(3)], -1))


def note(name, scale):
    d, bands = BANDS[name]
    return dict(pupil=name, diameter_m=d, arcsec_per_pixel=scale, rgb_centers_nm=bands,
                model='Ideal pupil and three broad-band PSFs (17 samples across each 26% band) on linear channels. Finite support. Flux outside frame lost. No aberrations or instrument calibration. IR colors illustrative.')
