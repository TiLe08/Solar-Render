"""Aurora over any place on Earth: where the oval stands, how electrons light up the air, what a camera sees.

A preset from library/auroras lists sheets of electrons by magnetic latitude. Their curtains follow
the field lines. Heights and colors come from the known behavior of oxygen and nitrogen lines.
How the magnetosphere behaves at one minute is chosen, never recorded.
"""
from functools import lru_cache
import hashlib
import json
import os
import subprocess
import tempfile
from math import atan2, cos, degrees, pi, radians, sin, tan
from pathlib import Path

import numpy as np
from PIL import Image

from engine.bundle import ROOT

FOLDER = ROOT/'library/auroras'
POLE = (80.8, -72.8)  # Geomagnetic north pole of the dipole field, IGRF-14 for 2025.
SHEET = dict(mlat=(-15, 25), flux=(0, 200), energy_kev=(.1, 30), width_km=(.1, 80), folds=(0, 3), rays=(0, 1), soft=(0, 3), length_km=(20, 6000), at_km=(-3000, 3000), glow=(0, 1))
FULL_SUN = 133000/pi  # cd/m2 of a white card in sunlight, the unit of the renderers.
LOW, STEP, HEIGHTS = 84., 2., 220
FOOT = 110.


def names():
    return sorted(p.stem for p in FOLDER.glob('*.json'))


def preset(text):
    """A preset, with another Kp after a comma if wanted, as in substorm,7."""
    name, *kp = text.split(',')
    if name not in names():
        raise ValueError(f"Unknown aurora {name}. Choose from {', '.join(names())}")
    p = json.loads((FOLDER/(name+'.json')).read_text(encoding='utf-8'))
    if kp:
        try:
            p['kp'] = float(kp[0])
        except ValueError:
            raise ValueError('Use --aurora NAME or --aurora NAME,KP with Kp from 0 to 9') from None
    return p


def check(p):
    if isinstance(p, str):
        p = preset(p)
    if not isinstance(p, dict) or set(p)-{'title', 'words', 'source', 'assumptions', 'kp', 'sheets', 'veil'}:
        raise ValueError('an aurora has kp, sheets and veil')
    def number(v, lo, hi, k):
        if type(v) not in (int, float) or not lo <= v <= hi:
            raise ValueError(f'{k} is a number from {lo:g} to {hi:g}')
    number(p.get('kp'), 0, 9, 'kp')
    number(p.get('veil', 0), 0, 50, 'veil')
    if not isinstance(p.get('sheets'), list) or not 0 < len(p['sheets']) <= 24:
        raise ValueError('sheets lists 1 to 24 curtains')
    for s in p['sheets']:
        if set(s)-set(SHEET) or not {'mlat', 'flux', 'energy_kev'} <= set(s):
            raise ValueError(f"a sheet needs mlat, flux and energy_kev, and may set {', '.join(SHEET)}")
        for k, v in s.items():
            number(v, *SHEET[k], k)
    return p


def edge(kp):
    """Magnetic latitude of the equator side of the oval around midnight, NOAA Space Weather Prediction Center."""
    return 66.5-2.05*kp


def field(lat, east):
    """Magnetic latitude, azimuth of magnetic north and dip angle of the dipole field, degrees."""
    a, b, l = radians(lat), radians(POLE[0]), radians(POLE[1]-east)
    m = np.arcsin(sin(a)*sin(b)+cos(a)*cos(b)*cos(l))
    az = atan2(sin(l)*cos(b), cos(a)*sin(b)-sin(a)*cos(b)*cos(l))
    return degrees(m), degrees(az) % 360, degrees(atan2(2*tan(m), 1))


# What a camera balanced for daylight makes of one photon of each line, green of 557.7 nm = 1. Sensors see deep red
# and violet far better than the eye does. Rounded from published sensitivity curves of digital cameras.
CAMERA = {557.7: (.06, 1., .13), 630.: (.85, .03, .04), 427.8: (.16, .05, .80), 470.9: (.02, .32, .85), 670.: (.55, .03, .08)}


def line(nm):
    """What one kilorayleigh of a line gives in the unit of the renderers, linear RGB."""
    # 557.7 nm at its true brightness, 680 lm/W, sets the scale.
    radiance = 1e13/(4*pi)*6.62607e-34*2.99792e8/557.7e-9
    return np.array(CAMERA[nm])*680*radiance/FULL_SUN


def deposit(h, energy):
    """Energy left per km of height by electrons of a mean energy, integral 1. Fit to Rees 1963, doi 10.1016/0032-0633(63)90252-6."""
    peak = 97+30*energy**-.62
    below, above = 3.0+.055*(peak-95), 9+.34*(peak-95)
    y = np.where(h < peak, (h-peak)/below, (h-peak)/above)
    d = np.where(h < peak, np.exp(-.5*y*y), (1+y)*np.exp(-y))
    return d/d.sum()/STEP


def emission(energy):
    """Light per km of height for one mW/m2 of electrons, by height, linear RGB."""
    h = LOW+STEP*np.arange(HEIGHTS)
    d = deposit(h, energy)
    # Oxygen glows green after 0.7 s and red after 110 s. Collisions with air stop it before that where air is dense.
    green = d*1.6/(1+np.exp(-(h-94)/2.2))/(1+np.exp((h-185)/22))
    red = d*9.0/(1+np.exp(-(h-215)/16))+d*.05
    # Nitrogen answers at once: violet and blue from ions, crimson from molecules at the lower edge.
    blue = d*.30
    crimson = d*3.2/(1+np.exp((h-101)/2.8))
    out = green[:, None]*line(557.7)+red[:, None]*line(630.)+blue[:, None]*(line(427.8)*.75+line(470.9)*.25)+crimson[:, None]*line(670.)
    return out


def noise(x, y, rng, scale):
    """Smooth periodic noise and its slope, for swirls in the sheets."""
    n = 64
    a = rng.normal(size=(n, n))
    k = np.fft.fftfreq(n)
    g = np.exp(-((k[:, None]**2+k[None]**2)*(2.2*pi)**2))
    a = np.fft.ifft2(np.fft.fft2(a)*g).real
    a /= a.std()
    def at(b):
        u, v = (x/scale) % n, (y/scale) % n
        i, j = u.astype(int) % n, v.astype(int) % n
        f, g = u-np.floor(u), v-np.floor(v)
        f, g = f*f*(3-2*f), g*g*(3-2*g)
        return (b[i, j]*(1-f)+b[(i+1) % n, j]*f)*(1-g)+(b[i, (j+1) % n]*(1-f)+b[(i+1) % n, (j+1) % n]*f)*g
    return at((np.roll(a, -1, 1)-np.roll(a, 1, 1))/2), -at((np.roll(a, -1, 0)-np.roll(a, 1, 0))/2)


def curve(n, rng, knot):
    """Random curve of n points that changes over knot points, spread 1."""
    m = max(4, int(n/knot)+4)
    a = rng.normal(size=m)
    x = np.arange(n)/knot+1
    i = np.minimum(x.astype(int), m-3)
    f = x-i
    p = a[i-1], a[i], a[i+1], a[np.minimum(i+2, m-1)]
    return p[1]+.5*f*(p[2]-p[0]+f*(2*p[0]-5*p[1]+4*p[2]-p[3]+f*(3*(p[1]-p[2])+p[3]-p[0])))


def sheets(p, mlat, seed):
    """Every curtain as points over the ground: magnetic east and north of the camera in km, flux hard and soft, width, glow."""
    out = []
    side = 1 if mlat > 0 else -1
    for k, s in enumerate(p['sheets']):
        rng = np.random.default_rng([seed, k])
        off = (edge(p['kp'])+s['mlat']-abs(mlat))*111.2
        length = s.get('length_km', 5000.)
        gap = .08
        n = int(length/gap)
        e = np.linspace(-.5, .5, n)*length+s.get('at_km', 0.)
        # The oval is a circle around the magnetic pole, so far ends bend toward it.
        co = max(300., (90-abs(mlat))*111.2-off)
        north = off-e**2/(2*co)
        folds = s.get('folds', 1.)
        x, y = e.copy(), north.copy()
        # Shear in the plasma winds the sheets up: carry the points along swirls of four sizes.
        for scale, push in ((230., 45.), (62., 17.), (17., 4.4), (5.2, .8)):
            swirl = np.random.default_rng([seed, k//2, int(scale)])
            state = swirl.bit_generator.state
            for _ in range(5):
                swirl.bit_generator.state = state
                a, b = noise(x+9000, y+9000, swirl, scale)
                x, y = x+folds*push*a*.55, y+folds*push*b*.55
        # Stretched parts of a sheet carry the same current over more length.
        step = np.hypot(np.gradient(x), np.gradient(y))/gap
        rays = s.get('rays', .5)
        slow = np.exp(.55*curve(n, rng, 170/gap)+.35*curve(n, rng, 38/gap))
        fine = np.exp(rays*(.45*curve(n, rng, 7/gap)+.55*curve(n, rng, 1.9/gap)+.38*curve(n, rng, .55/gap)))
        tall = np.exp(rays*(.5*curve(n, rng, 11/gap)+.8*curve(n, rng, 2.6/gap)+.4*curve(n, rng, .8/gap)))
        ends = np.clip((.5-abs(np.linspace(-.5, .5, n)))*length/min(120, length*.3), 0, 1)
        ends = ends*ends*(3-2*ends)
        hard = s['flux']*slow*fine*ends*np.clip(step, .3, 1.5)**.3
        soft = s['flux']*s.get('soft', .35)*slow*tall*fine**.5*ends
        out.append(dict(x=x, y=y*side, w=step*gap, hard=hard, soft=soft, width=s.get('width_km', .8), glow=s.get('glow', .3), energy=s['energy_kev']))
    return out


def chart(curves, half, n, veil, seed):
    """Flux over the ground in mW/m2 around the camera, hard and soft electrons."""
    cell = 2*half/n
    k2 = np.fft.fftfreq(n)[:, None]**2+np.fft.rfftfreq(n)[None]**2
    total = [0, 0]
    for s in curves:
        i, j = (s['x']/half+1)*.5*n-.5, (s['y']/half+1)*.5*n-.5
        on = (i > 0) & (j > 0) & (i < n-1.01) & (j < n-1.01)
        if not on.any():
            continue
        I, J = i[on].astype(int), j[on].astype(int)
        f, g = i[on]-I, j[on]-J
        # A sharp sheet and a wide glow around it, as a filter on the Fourier transform.
        w = s['width']/cell
        spread = (1-s['glow'])*np.exp(-2*(pi*w)**2*k2)+s['glow']*np.exp(-2*(pi*(7*w+4/cell))**2*k2)
        for k, name in enumerate(('hard', 'soft')):
            a = np.zeros(n*n)
            v = s[name][on]*s['w'][on]*s['width']*2.5/cell**2  # A sheet of this width with this flux in its middle.
            for di, dj, q in ((0, 0, (1-f)*(1-g)), (1, 0, f*(1-g)), (0, 1, (1-f)*g), (1, 1, f*g)):
                a += np.bincount((J+dj)*n+I+di, v*q, n*n)
            total[k] = total[k]+np.fft.rfft2(a.reshape(n, n))*spread
    out = np.stack([np.fft.irfft2(t, s=(n, n)) if np.ndim(t) else np.zeros((n, n)) for t in total], -1).astype('f4')
    if veil:
        x = (np.arange(n)+.5)*cell-half
        rng = np.random.default_rng([seed, 99])
        c = x[::16]
        a, _ = noise(np.tile(c, len(c))+9000, np.repeat(c, len(c))+9000, rng, 90.)
        a = np.asarray(Image.fromarray(a.reshape(len(c), -1).astype('f4')).resize((n, n), Image.BICUBIC))
        Y = x[:, None]
        north = np.mean([np.average(s['y'], weights=s['hard']+1e-9) for s in curves])
        haze = veil*np.exp(.5*a)*np.exp(-.5*((Y-north)/170)**2)
        out[..., 0] += (haze*.9).astype('f4')
        out[..., 1] += (haze*.08).astype('f4')
    return np.maximum(out, 0)


def program(name='aurora', src=None):
    src = src or ROOT/f'engine/{name}.cpp'
    exe = ROOT/'.build'/(name+'-'+hashlib.sha256(src.read_bytes()).hexdigest()[:16])
    if not exe.exists():
        exe.parent.mkdir(exist_ok=True)
        with tempfile.TemporaryDirectory(dir=exe.parent) as d:
            subprocess.run(['g++', '-std=c++17', '-O3', '-march=native', '-fopenmp', str(src), '-o', d+'/program'], check=True)
            os.replace(d+'/program', exe)
    return exe


DOME = (128, 64)


def place(p, lat, east):
    """Where the curtains stand for a camera: magnetic position, and how high the nearest ones reach in the sky."""
    mlat, az, dip = field(lat, east)
    rows = []
    for s in p['sheets']:
        away = (edge(p['kp'])+s['mlat']-abs(mlat))*111.2
        a = abs(away)/6371
        rows.append(degrees(atan2(cos(a)-6371/(6371+140), sin(a)))*1.)
    return dict(magnetic_latitude=round(mlat, 2), magnetic_north_deg=round(az, 1), dip_deg=round(dip, 1), highest_deg=round(max(rows), 1),
                toward='north' if np.mean([edge(p['kp'])+s['mlat']-abs(mlat) for s in p['sheets']])*np.sign(mlat) > 0 else 'south')


def aim(p, lat, east, seed=1):
    """Direction that shows the most aurora over the horizon, for a picture without a chosen camera."""
    _, dome = paint(p, lat, east, dict(az=0., el=20., hfov=90.), 16, 12, seed=seed, spp=1)
    light = np.sqrt(dome@[.3, .5, .2])[DOME[1]//2+3:DOME[1]//2+20].sum(0)  # From 8 to 55 degrees high.
    n = DOME[0]//4
    seen = np.convolve(np.r_[light[-n:], light, light[:n]], np.hanning(n), 'same')[n:-n]
    return dict(az=round(float((np.argmax(seen)+.5)*360/DOME[0]), 1), el=24., hfov=88.)


def expose(curves, seconds, time=0.):
    """Integrate a traveling fold and eastward convection in magnetic km.

    Emission and projection are linear in precipitation. Deposit the samples
    together so there is still just one FFT blur per sheet and one ray pass.
    Typical speeds are invented, independent of the chosen Kp.
    """
    if not (0 <= seconds <= 120 and np.isfinite(time)):
        raise ValueError('Use 0 to 120 seconds and a finite time')
    if not seconds and not time:
        return curves
    n = min(64, max(1, int(np.ceil(seconds*2))))
    t = time+seconds*((np.arange(n)+.5)/n-.5)
    moving = []
    for k, s in enumerate(curves):
        x, y = s['x'], s['y']
        phase = .07*x+1.6*k
        def drift(dt):
            return 3*np.sin(phase+.24*dt)+.6*np.sin(4*phase-.65*dt)
        moving.append(dict(s, x=np.concatenate([x+(.52+.06*k)*dt for dt in t]),
                           y=np.concatenate([y+drift(dt)-drift(0) for dt in t]),
                           hard=np.tile(s['hard'], n), soft=np.tile(s['soft'], n),
                           w=np.tile(s['w']/n, n)))
    return moving


@lru_cache(4)
def charts(text, lat, east, seed, n, seconds=0., time=0.):
    """Maps of the precipitation, fine near the camera and coarse far away."""
    p = json.loads(text)
    curves = expose(sheets(p, field(lat, east)[0], seed), seconds, time)
    return [(n, half, chart(curves, half, n, p.get('veil', 0), seed)) for half in (210., 1500.)]


def paint(p, lat, east, cam, w, h, eye_km=0., seed=1, spp=2, seconds=0., time=0., grid=None):
    """Light per pixel (h, w, 3), and a coarse map of the whole sky (64, 128, 3)."""
    p = check(p)
    mlat, az, dip = field(lat, east)
    grids = charts(json.dumps(p, sort_keys=True), lat, east, seed, grid or (4096 if w >= 1000 else 2048), seconds, time)
    energy = float(np.average([s['energy_kev'] for s in p['sheets']], weights=[s['flux']+1e-9 for s in p['sheets']]))
    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        np.concatenate([emission(energy), emission(.45)], 1).astype('f').tofile(d/'table')
        lines = []
        for k, (n, half, a) in enumerate(grids):
            a.tofile(d/f'map{k}')
            lines += [n, half]
        # Going up a field line leads away from the pole of this hemisphere.
        lean = 1/tan(radians(abs(dip)))*np.sign(mlat)
        a = radians(az)
        values = [w, h, spp, *DOME, cam['az'], cam['el'], cam['hfov'], eye_km, 6371., FOOT, lean, sin(a), cos(a), LOW, STEP, HEIGHTS, len(grids), *lines]
        subprocess.run([str(program()), str(d), str(d/'out')], input=' '.join(map(str, values)), text=True, check=True)
        out = np.fromfile(d/'out', 'f')
    return out[:w*h*3].reshape(h, w, 3), out[w*h*3:].reshape(DOME[1], DOME[0], 3)
