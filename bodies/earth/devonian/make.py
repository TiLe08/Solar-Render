"""Reproducible Bellvale renderer. Write linear RGB, a display PNG, and geometry."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np
from PIL import Image, PngImagePlugin

from epoch import scenario

ROOT = Path(__file__).resolve().parent


def optics(a, width, psf_scale=1.):
    """Approximate finite sensor resolution and mild off-axis falloff."""
    h, w, _ = a.shape
    y, x = np.ogrid[-h/2:h/2, -w/2:w/2]
    r2 = ((x*x + y*y) / (w*w/4)).astype("f")
    a *= (1 - 0.097*r2)[..., None]
    # Separable Gaussian point spread, sigma 0.72 pixels at 4200 wide.
    sigma = max(.26, .72 * psf_scale * width / 4200)
    k = np.arange(-3, 4)
    weights = np.exp(-.5 * (k/sigma)**2)
    weights /= weights.sum()
    for axis in (0, 1):
        p = [(0, 0)] * 3
        p[axis] = (3, 3)
        padded = np.pad(a, p, mode='edge')
        a.fill(0)
        for i, weight in enumerate(weights):
            sl = [slice(None)] * 3
            sl[axis] = slice(i, i + a.shape[axis])
            a += np.float32(weight) * padded[tuple(sl)]


def develop(name, w, h, output=None):
    a = np.fromfile(name + '.rgb', dtype='f').reshape(h, w, 3)
    if not np.isfinite(a).all():
        raise ValueError("Non-finite radiance")
    np.maximum(a, 0, out=a)
    optics(a, w)
    a *= 1.57
    # Channel shoulder followed by the sRGB transfer function.
    a = a * (1.77*a + .074) / (a * (1.75*a + .75) + .18)
    a = np.where(a <= .0031308, 12.92*a, 1.055*np.power(a, 1/2.4) - .055)
    a += np.random.default_rng(42).normal(0, .0037, (h, w, 1)).astype('f')
    im = Image.fromarray(np.uint8(np.clip(a*255 + .5, 0, 255)))
    meta = PngImagePlugin.PngInfo()
    meta.add(b'sRGB', b'\x00')
    meta.add_text('Description', 'Solar Render | Bellvale analogue, 386 Ma | hypothetical sky and landscape')
    im.save(output or name + '.png', pnginfo=meta)


def render(name, w, spp):
    if not (64 <= w <= 8192 and 1 <= spp <= 256):
        raise ValueError('Width must be 64–8192 and samples per pixel 1–256')
    h = round(w * 2/3)
    e = scenario(w, h)
    args = [w, h, spp, e['camera']['el'], e['camera']['hfov']]
    for key in ['sun', 'moon', 'apparent', 'light', 'pole', 'subearth']:
        args.extend(e[key])
    args.extend([e['diameter'], e['vertical_diameter']/e['diameter']])
    probe = subprocess.run([str(ROOT/'valley'), name + '.rgb'],
                           input=' '.join(map(str, args)), text=True,
                           check=True, stdout=subprocess.PIPE)
    gap = float(probe.stdout.strip())
    develop(name, w, h)
    png = Path(name + '.png')
    result = dict(**e, spp=spp, clearance_deg=gap if gap < 99 else None,
                  clearance_method="129 lower limb bearings, +0.12 to -1 degree vertical search, step 0.002 degree",
                  terrain="synthetic, no recovered local DEM", eye_height_m=1.6,
                  sha256=hashlib.sha256(png.read_bytes()).hexdigest())
    Path(name + '.json').write_text(json.dumps(result, indent=2) + '\n')
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('name', help='Output path without extension')
    parser.add_argument('width', type=int)
    parser.add_argument('samples', type=int)
    cfg = parser.parse_args()
    render(cfg.name, cfg.width, cfg.samples)
