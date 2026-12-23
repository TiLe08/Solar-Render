"""Picture of a rotating black hole: its shadow, the gas around it and the bent sky behind.

    python solar.py blackhole m87
    python solar.py blackhole amber-giant --tilt 80 --turn 30 --zoom 2

tilt: 0 looks down on the axis of rotation, 90 at the edge of the disk. Holes are JSON files in library/black-holes.
Lengths are in gravitational radii, G M / c^2: 1.48 km for each solar mass.
"""
import json
import os
from pathlib import Path
import subprocess
import tempfile
import time

import numpy as np
from PIL import Image

from engine.bundle import ROOT

FOLDER = ROOT/'library/black-holes'
KINDS = {'bare': 0, 'disk': 1, 'radio gas': 2}
G, C, SUN_KG, SIGMA = 6.6743e-11, 299792458., 1.98841e30, 5.670374e-8
PARSEC = 3.0856776e16
KEYS = {'title', 'words', 'kind', 'mass_suns', 'distance_pc', 'galactic', 'spin', 'tilt', 'axis_on_sky', 'far', 'width',
        'distance', 'behind', 'stops', 'gas', 'disk', 'jet', 'source', 'assumptions'}
PARTS = dict(disk=dict(share_of_limit=(1e-6, 1), hottest_kelvin=(1000, 1e9), outer=(8, 400), thickness=(.005, .2), depth=(.05, 100), rough=(0, 2)),
             gas=dict(outer=(8, 400), thickness=(.1, 1), rough=(0, 2), slope=(0, 5)))
JET = dict(width=(.5, 30), flare=(.3, 1), length=(10, 3000), brightness=(1e-4, 100), slope=(0, 4), speed=(0, .999), edge=(.05, 1), spiral=(-12, 12))


def holes():
    return {p.stem: json.loads(p.read_text(encoding='utf-8')) for p in sorted(FOLDER.glob('*.json'))}


def check(h):
    def number(v, lo, hi, k):
        if type(v) not in (int, float) or not lo <= v <= hi:
            raise ValueError(f'{k} is a number from {lo:g} to {hi:g}')
    if set(h)-KEYS:
        raise ValueError('unknown settings: '+', '.join(sorted(set(h)-KEYS)))
    if h.get('kind') not in KINDS:
        raise ValueError('kind is '+' or '.join(KINDS))
    number(h.get('mass_suns'), 1, 1e12, 'mass_suns')
    number(h.get('spin'), 0, .998, 'spin')
    number(h.get('tilt', 80), 0, 180, 'tilt')
    number(h.get('width', 60), 5, 2000, 'width')
    number(h.get('stops', 0), -8, 8, 'stops')
    number(h.get('distance', 60), 6, 1e5, 'distance')
    part = {'disk': 'disk', 'radio gas': 'gas'}.get(h['kind'])
    for k in PARTS:
        if (k in h) != (k == part):
            raise ValueError(f'a {h["kind"]} hole '+(f'needs {part}' if part else 'has no disk or gas'))
    if part:
        for k, v in h[part].items():
            if k not in PARTS[part]:
                raise ValueError(f'{part} has '+', '.join(PARTS[part]))
            number(v, *PARTS[part][k], k)
    if 'jet' in h:
        if not part:
            raise ValueError('a bare hole has no gas to feed a jet')
        for k, v in h['jet'].items():
            if k == 'color' and isinstance(v, list) and len(v) == 3:
                continue
            if k not in JET:
                raise ValueError('jet has color, '+', '.join(JET))
            number(v, *JET[k], k)
    if part == 'disk' and ('share_of_limit' in h['disk']) == ('hottest_kelvin' in h['disk']):
        raise ValueError('a disk has either share_of_limit or hottest_kelvin')
    if h['kind'] == 'bare' and not ('galactic' in h and 'distance_pc' in h):
        raise ValueError('a bare hole needs its place, galactic and distance_pc, for the stars behind it')
    if not h.get('source') or not h.get('assumptions'):
        raise ValueError('say in source and assumptions what is measured and what is chosen')
    return h


def innermost(a):
    """Radius of the last stable orbit in the direction of the spin, and the energy left there."""
    z1 = 1+(1-a*a)**(1/3)*((1+a)**(1/3)+(1-a)**(1/3))
    z2 = (3*a*a+z1*z1)**.5
    r = 3+z2-((3-z1)*(3+z1+2*z2))**.5
    return r, (1-2/(3*r))**.5


def flux(r, a):
    """Heat from a square meter of the disk, Page and Thorne 1974, in units of Mdot c^6 / (G M)^2."""
    a = max(a, 1e-3)
    x, x0 = np.sqrt(r), innermost(a)[0]**.5
    x1, x2, x3 = 2*np.cos((np.arccos(a)-np.pi)/3), 2*np.cos((np.arccos(a)+np.pi)/3), -2*np.cos(np.arccos(a)/3)
    def part(p, q, s):
        return 3*(p-a)**2/(p*(p-q)*(p-s))*np.log((x-p)/(x0-p))
    f = x-x0-1.5*a*np.log(x/x0)-part(x1, x2, x3)-part(x2, x1, x3)-part(x3, x1, x2)
    return np.maximum(0, 3/(8*np.pi)*f/(x**4*(x**3-3*x+2*a)))


def temperature(h, outer, n=512):
    a, d = h['spin'], h['disk']
    r0, energy = innermost(a)
    r = r0*(outer/r0)**np.linspace(0, 1, n)
    f = flux(r, a)
    if 'hottest_kelvin' in d:
        return r0, d['hottest_kelvin']*(f/f.max())**.25
    m = G*h['mass_suns']*SUN_KG
    limit = 1.26e31*h['mass_suns']  # Eddington luminosity in watts.
    fall = d['share_of_limit']*limit/((1-energy)*C**2)
    return r0, (f*fall*C**6/m**2/SIGMA)**.25


def program():
    from engine import aurora
    return aurora.program('kerr', ROOT/'black_holes/portrait/kerr.cpp')


def sky(h, turn):
    """Stars and glow around the hole. Axes of the hole in galactic directions, camera on the side of the Sun unless the hole says what lies behind it."""
    from observations import stars
    l, b = np.radians(h['galactic'])
    there = np.array([np.cos(b)*np.cos(l), np.cos(b)*np.sin(l), np.sin(b)])
    q = np.radians(turn)
    out = -there
    if 'behind' in h:
        l, b = np.radians(h['behind'])
        out = -np.array([np.cos(b)*np.cos(l), np.cos(b)*np.sin(l), np.sin(b)])
    out = np.array([out[0]*np.cos(q)-out[1]*np.sin(q), out[0]*np.sin(q)+out[1]*np.cos(q), out[2]])
    north = np.array([0, 0, 1])-out*out[2]
    north /= np.linalg.norm(north)
    t = np.radians(h['tilt'])
    z = np.cos(t)*out+np.sin(t)*north
    x = np.sin(t)*out-np.cos(t)*north
    axes = np.array([x, np.cross(z, x), z])
    u, light, color, glow, _, note = stars.elsewhere(there*h['distance_pc']/1000, dict(to_galactic=np.eye(3).tolist()), None, 1000)
    n = 1024
    b, l = (np.arange(n)+.5)/n*np.pi-np.pi/2, (np.arange(2*n)+.5)/n*np.pi
    d = np.stack([np.cos(b)[:, None]*np.cos(l), np.cos(b)[:, None]*np.sin(l), np.repeat(np.sin(b)[:, None], 2*n, 1)], -1)@axes
    rows, cols = glow.shape[:2]
    y = np.clip((np.arcsin(np.clip(d[..., 2], -1, 1))/np.pi+.5)*rows-.5, 0, rows-1.001)
    x = np.arctan2(d[..., 1], d[..., 0])/(2*np.pi) % 1*cols-.5
    j, i = np.floor(y).astype(int), np.floor(x).astype(int)
    y, x = (y-j)[..., None], (x-i)[..., None]
    glow = sum(glow[j+q, (i+p) % cols]*(y if q else 1-y)*(x if p else 1-x) for q in (0, 1) for p in (0, 1))
    unit = 10**(-.4*(10-stars.SUN))/np.radians(1)**2
    return np.hstack([u@axes.T, color*light[:, None]]), glow*unit, note


def trace(h, size, px, samples, seed, stars=None, glow=None, roll=0., shift=(0., 0.)):
    """Light of the gas, light of the sky and how much of the sky each pixel lets through."""
    from observations.stars import black_body
    w, ht = size
    kind = KINDS[h['kind']]
    part = h.get('disk') or h.get('gas') or {}
    outer = float(part.get('outer', 40 if kind else 0))
    inner, heat = temperature(h, outer) if kind == 1 else (2., np.ones(4))
    cold, hot = 300., 3*float(heat.max())+3000
    color = black_body(cold*(hot/cold)**np.linspace(0, 1, 2048))
    rows = np.zeros((0, 6)) if stars is None else stars
    glow = np.zeros((0, 0, 3)) if glow is None else glow
    values = [w, ht, samples, kind, h['spin'], h['distance'], np.cos(np.radians(h['tilt'])), px, roll, *shift, inner, outer,
              part.get('thickness', .02), part.get('depth', 1), part.get('rough', 0), 60., part.get('slope', 0), seed,
              len(heat), len(color), cold, hot, len(rows), glow.shape[1], glow.shape[0]]
    j = h.get('jet')
    # Brightness counts against the hottest ring of the disk, or against the gas around the hole.
    power = j['brightness']*(float(black_body(np.array([heat.max()])).max())*.02 if kind == 1 else .01) if j else 0
    values += [j.get('width', 6.), j.get('flare', .58), j.get('length', 300.), power, j.get('slope', 1.2), j.get('speed', .9), j.get('edge', .22), j.get('spiral', 3.), *j.get('color', [.62, .78, 1.])] if j else [0]*11
    with tempfile.TemporaryDirectory(dir=ROOT/'.build') as d:
        with open(d+'/in', 'wb') as f:
            for a in (heat, color, rows, glow):
                np.asarray(a, 'f4').tofile(f)
        subprocess.run([str(program()), d+'/in', d+'/light', d+'/open'], input=' '.join(repr(float(v)) if isinstance(v, (float, np.floating)) else str(v) for v in values),
                       text=True, check=True)
        light = np.fromfile(d+'/light', 'f4').reshape(2, ht, w, 3)
        return light[0], light[1], np.fromfile(d+'/open', 'f4').reshape(ht, w), heat


def halo(a, parts):
    """Glare of a lens around bright places: a narrow core with wide wings."""
    h, w = a.shape[:2]
    out = np.zeros_like(a)
    for size, share in parts:
        k = max(1, int(size*w/2))
        s = np.stack([np.asarray(Image.fromarray(a[..., c]).resize((max(1, w//k), max(1, h//k)), Image.BOX)) for c in range(3)], -1)
        x = np.arange(-24, 25)
        kernel = (1+(x/2)**2)**-1.5
        kernel /= kernel.sum()
        s = np.pad(s, ((24, 24), (24, 24), (0, 0)))
        s = np.apply_along_axis(np.convolve, 0, s, kernel, 'valid')
        s = np.apply_along_axis(np.convolve, 1, s, kernel, 'valid')
        out += share*np.stack([np.asarray(Image.fromarray(s[..., c].astype('f4')).resize((w, h), Image.BICUBIC)) for c in range(3)], -1)
    return np.maximum(0, out)


def encode(a, seed=1, grain=.004):
    a = np.where(a < .0031308, 12.92*a, 1.055*np.maximum(a, .0031308)**(1/2.4)-.055)
    a = a+np.random.default_rng(seed).normal(0, grain, a.shape[:2])[..., None]
    return np.uint8(np.clip(255*a+.5, 0, 255))


def film(a, contrast=1.):
    """Shoulder of a camera. Beyond white, colors fade instead of clipping one after the other."""
    peak = a.max(-1, keepdims=True)
    mapped = 1-np.exp(-1.1*peak**contrast)
    a = a/np.maximum(peak, 1e-12)*mapped
    return a+(mapped-a)*(1-np.exp(-.28*np.maximum(0, peak-.6)))


def develop(kind, gas, heaven, stops=0., faint=1.):
    if kind == 'radio gas':
        # The palette of the published pictures: brightness alone, from black over orange to white.
        v = gas[..., 0]
        v = np.clip(v/np.percentile(v, 99.7)*2.**stops, 0, 1.3)**faint
        v = np.where(v > .8, .8+.2*(1-np.exp(-(v-.8)/.2)), v)
        return encode(np.stack([np.clip(v*2, 0, 1)**1.5, np.clip(v*1.45-.12, 0, 1)**1.7, np.clip(v*2-1.1, 0, 1)**1.8], -1)*.97)
    if kind == 'disk':
        lum = gas.max(-1)
        a = gas/np.percentile(lum[lum > lum.max()*1e-3], 88)*.8*2.**stops
        return encode(film(.9*a+halo(a, ((.004, .05), (.03, .035))), 1.35))
    lum = heaven.max(-1)
    a = heaven/np.percentile(lum[lum > 0], 60)*.13*2.**stops
    return encode(film(.94*a+halo(np.minimum(a, 400), ((.003, .05),)), 1.25))


def render(name, tilt=None, turn=None, size=(1200, 900), zoom=1., stops=0., samples=3, out=None, seed=1):
    everything = holes()
    if name not in everything:
        raise ValueError(f'No black hole {name}. There are: '+' '.join(everything))
    h = check(everything[name])
    began = time.time()
    if tilt is not None:
        h['tilt'] = float(tilt)
    h['tilt'] = float(np.clip(h['tilt'], .05, 179.95))
    h['distance'] = 5000. if h.get('far') else float(h.get('distance', 60))
    w, ht = size
    px = h['width']/h['distance']/zoom/w*max(1, w/ht/1.6)
    rows = glow = note = None
    if h['kind'] == 'bare':
        rows, glow, note = sky(h, turn or 0.)
    # The axis on the sky counts from north over east, which is to the left.
    roll = -np.radians(h['axis_on_sky']+(180 if h['tilt'] > 90 else 0)) if 'axis_on_sky' in h and tilt is None else 0.
    gas, heaven, opening, heat = trace(h, size, px, samples, seed+int(turn or 0), rows, glow, roll)
    side = '' if tilt is None and turn is None else f'-tilt{h["tilt"]:.0f}-turn{turn or 0:.0f}'
    out = Path(out or ROOT/f'results/black-holes/{name}{side}.png')
    if out.suffix != '.png':
        out = out/f'{name}{side}.png'
    out.parent.mkdir(parents=True, exist_ok=True)
    Image.fromarray(develop(h['kind'], gas, heaven, stops+h.get('stops', 0), .5 if 'jet' in h else 1.)).save(out)
    radius = G*h['mass_suns']*SUN_KG/C**2/1000
    info = dict(black_hole=name, title=h['title'], kind=h['kind'], mass_suns=h['mass_suns'], spin=h['spin'], tilt_deg=round(h['tilt'], 2), turn_deg=turn or 0,
                gravitational_radius_km=round(radius, 2), camera_distance_km=None if h.get('far') else round(radius*h['distance'], 1),
                width_km=round(h['width']/zoom*radius, 1), size=list(size), stops=stops,
                hottest_disk_kelvin=round(float(heat.max())) if h['kind'] == 'disk' else None, sky=note,
                seconds=round(time.time()-began, 1), source=h['source'], assumptions=h['assumptions'])
    info = {k: v for k, v in info.items() if v is not None}
    out.with_suffix('.json').write_text(json.dumps(info, indent=1)+'\n', encoding='utf-8')
    return out, info
