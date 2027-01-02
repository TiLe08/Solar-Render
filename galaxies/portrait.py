"""Picture of a whole galaxy from any side.

    python solar.py galaxy m51 --tilt 60 --turn 30

tilt: 0 looks straight down on the disk, 90 at its edge, 180 from below. turn: goes around the galaxy.
Without both, the galaxy looks as it does from Earth.
"""
import json
from pathlib import Path
import time

import numpy as np
from PIL import Image

from engine.bundle import ROOT
from observations import galaxy


def camera(g, tilt=None, turn=None, zoom=1., fov=30., shift=(0., 0.)):
    """Eye in kiloparsecs, viewing direction, right and up."""
    axes, radius = g['axes'], g['radius']
    if tilt is None and turn is None and np.linalg.norm(g['at']) > radius:
        v = axes@(-g['at']/np.linalg.norm(g['at']))
        tilt, turn = np.degrees(np.arccos(v[2])), np.degrees(np.arctan2(v[1], v[0]))
    tilt, turn = 60. if tilt is None else float(tilt), 0. if turn is None else float(turn)
    i, t = np.radians([tilt, turn])
    out = np.array([np.sin(i)*np.cos(t), np.sin(i)*np.sin(t), np.cos(i)])
    # Up on the picture is where the tilt grows smaller, so that nothing flips at the pole.
    up = np.array([-np.cos(i)*np.cos(t), -np.cos(i)*np.sin(t), np.sin(i)])
    out, up = out@axes, up@axes
    distance = .98*radius/np.tan(np.radians(fov/2))
    right = np.cross(-out, up)
    half = np.tan(np.radians(fov/2))/zoom
    at = g['at']+(right*shift[0]+up*shift[1])*radius
    return dict(eye=at+out*distance, look=-out, right=right, up=up, half=half, distance_kpc=distance,
                tilt_deg=round(tilt, 2), turn_deg=round(turn % 360, 2))


def develop(light, stops=0., seed=1):
    """Long exposure through a good telescope: glare around bright places, a soft shoulder that keeps color, fine grain."""
    a = np.maximum(0, light).astype('f4')
    h, w = a.shape[:2]
    halo = 0
    for part, share in ((.004, .05), (.02, .025)):
        k = max(1, int(part*w/2))
        small = Image.fromarray
        s = np.stack([np.asarray(small(a[..., c]).resize((max(1, w//k), max(1, h//k)), Image.BOX)) for c in range(3)], -1)
        x = np.arange(-8, 9)
        kernel = (1+(x/2)**2)**-1.5
        kernel /= kernel.sum()
        for axis in (0, 1):
            s = np.apply_along_axis(np.convolve, axis, s, kernel, 'same') if min(s.shape[:2]) > 17 else s
        halo = halo+share*np.stack([np.asarray(small(s[..., c].astype('f4')).resize((w, h), Image.BICUBIC)) for c in range(3)], -1)
    a = .925*a+np.maximum(0, halo)
    level = a.max(-1)
    lit = level[level > 1e-4*level.max()]
    a = a/np.percentile(lit, 99.3)*2.**stops
    peak = a.max(-1, keepdims=True)
    a = a*(np.arcsinh(12*peak)/np.arcsinh(12.))/np.maximum(peak, 1e-9)
    # Beyond white, color fades toward white instead of clipping one channel after the other.
    over = np.clip(a.max(-1, keepdims=True)-.85, 0, None)
    a = a+(a.max(-1, keepdims=True)-a)*(1-np.exp(-1.2*over))
    a = np.where(a < .8, a, .8+.2*(1-np.exp(-(np.maximum(a, .8)-.8)/.2)))
    a = np.where(a < .0031308, 12.92*a, 1.055*np.maximum(a, .0031308)**(1/2.4)-.055)
    grain = np.random.default_rng(seed).normal(0, .0035, a.shape[:2])[..., None]
    return np.uint8(np.clip(255*(a+grain)+.5, 0, 255))


def render(name, tilt=None, turn=None, size=(1200, 900), zoom=1., stops=0., samples=4, out=None, shift=(0., 0.), linear=False, telescope=None):
    everything = galaxy.galaxies()
    if name not in everything:
        raise ValueError(f'No galaxy {name}. There are: '+' '.join(everything))
    g = everything[name]
    began = time.time()
    c = camera(g, tilt, turn, zoom, shift=shift)
    w, h = size
    # fov spans the shorter side.
    half = c['half']*w/min(w, h)
    light = galaxy.diffuse(c['eye'], w, with_nebulas=False, axis=c['look'], only=[name],
                           camera=dict(height=h, lens=half, spp=samples, right=c['right'], up=c['up']))
    if telescope:
        from engine import telescope as optics
        scale = np.degrees(2*half/w)*3600
        light = optics.observe(light, telescope, scale)
    side = ''.join(f'-{k}{c[k+"_deg"]:.0f}' for k in ('tilt', 'turn'))
    if telescope:
        side += '-'+telescope
    out = Path(out or ROOT/f'results/galaxies/{name}{side}.png')
    if out.suffix != '.png':
        out = out/f'{name}{side}.png'
    out.parent.mkdir(parents=True, exist_ok=True)
    Image.fromarray(develop(light, stops)).save(out)
    if linear:
        np.save(out.with_suffix('.npy'), light)
    pixel = 2*half*c['distance_kpc']/w
    note = dict(galaxy=name, title=g['title'], tilt_deg=c['tilt_deg'], turn_deg=c['turn_deg'], zoom=zoom,
                camera_distance_kpc=round(c['distance_kpc'], 1), parsecs_per_pixel=round(pixel*1000, 1), size=list(size),
                measured='maps' in g, brightness_unit='tenth-magnitude stars per square degree',
                brightest=float(light[..., 1].max()), seconds=round(time.time()-began, 1),
                source=g.get('source'), credit=g.get('credit'), assumptions=g.get('assumptions', []))
    if telescope:
        note['telescope'] = optics.note(telescope, scale)
    out.with_suffix('.json').write_text(json.dumps(note, indent=1)+'\n', encoding='utf-8')
    return out, note
