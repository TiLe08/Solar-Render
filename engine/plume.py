"""Volcanic plumes and ice jets of moons without air, seen from the ground of the same moon.

Grains fly on ballistic paths under the gravity of the moon, so a plume spreads into an umbrella whose
height follows from the speed at the vent. Its brightness is single scattering of sunlight. The top
of a plume can stand in sunlight above a dark horizon.
"""
from functools import lru_cache
import json
import subprocess
import tempfile
from math import cos, degrees, pi, radians, sin, tan

import numpy as np
from PIL import Image

from engine.aurora import program
from engine.bundle import ROOT

FOLDER = ROOT/'library/plumes'
NEEDED = dict(speed_km_s=(.01, 3), spread=(0, .9), angle_deg=(0, 89), optical_depth=(1e-5, 3), forward=(-.9, .95))


@lru_cache(1)
def plumes():
    return {p.stem: json.loads(p.read_text(encoding='utf-8')) for p in sorted(FOLDER.glob('*.json'))}


def check(name, body=None):
    q = plumes().get(name)
    if not q:
        raise ValueError(f"Unknown plume {name}. Choose from {', '.join(plumes())}")
    if body is not None and q['body'] != body:
        raise ValueError(f"{q['title']} is not on this body")
    for k, (lo, hi) in NEEDED.items():
        if type(q.get(k)) not in (int, float) or not lo <= q[k] <= hi:
            raise ValueError(f'{k} is a number from {lo:g} to {hi:g}')
    if not q.get('vents') or any(len(v) not in (2, 3) for v in q['vents']):
        raise ValueError('vents lists [latitude, east longitude] or [latitude, east longitude, strength]')
    return q


@lru_cache(8)
def table(speed, spread, angle, gm, radius, slow=2.):
    """Density of grains around a vent by arc from the vent and height, km, per grain launched each second.

    slow: 2 for a plume whose grains share one speed and make a clear umbrella, below 1 when most are slow and only few reach the top.
    """
    rng = np.random.default_rng(4)
    n = 12000
    v = speed*(1-spread*rng.random(n)**slow)
    # Most of the flow leaves near the edge of the cone, which gives a bright rim.
    a = np.radians(angle)*rng.random(n)**.5
    r, th = np.full(n, float(radius)), np.zeros(n)
    vr, spin = v*np.cos(a), radius*v*np.sin(a)
    escape = 2*gm/radius
    top = np.where(v*v < .92*escape, 1/np.maximum(1/radius-v*v/(2*gm), 1e-9)-radius, 6*radius)
    high = float(np.percentile(top, 99.5))*1.05
    g = gm/radius**2
    dt = 2*speed/g/500
    wide = min(pi, 4*high/radius+.02)
    nz, nt = 240, 300
    grid = np.zeros(nz*nt)
    for _ in range(1600):
        acc = spin**2/r**3-gm/r**2
        vr = vr+acc*dt
        r = r+vr*dt
        th = th+spin/r**2*dt
        alive = (r > radius) & (r < radius+high)
        r, th, vr, spin = r[alive], th[alive], vr[alive], spin[alive]
        if len(r) < 20:
            break
        z, t = (r-radius)/high*nz, th/wide*nt
        ok = t < nt-1
        z, t = np.minimum(z[ok].astype(int), nz-1), t[ok].astype(int)
        grid += np.bincount(z*nt+t, minlength=nz*nt)*dt
    grid = grid.reshape(nz, nt)
    h = (np.arange(nz)+.5)/nz*high+radius
    arc = np.arange(nt+1)/nt*wide
    volume = 2*pi*h[:, None]**2*high/nz*-np.diff(np.cos(arc))[None]
    grid /= volume
    for axis in (0, 1, 0, 1):
        padded = np.pad(grid, 1, 'edge')
        grid = (padded[:-2, 1:-1]+2*padded[1:-1, 1:-1]+padded[2:, 1:-1])/4 if axis == 0 else (padded[1:-1, :-2]+2*padded[1:-1, 1:-1]+padded[1:-1, 2:])/4
    # Leave out the empty rest of the table.
    keep = max(8, int(np.nonzero(grid.sum(0) > 2e-4*grid.sum(0)[1:].max())[0].max())+2)
    grid, wide, nt = grid[:, :keep], wide*min(keep, nt)/nt, min(keep, nt)
    # Column through the plume at a fifth of its height, seen from the side, sets the scale of the optical depth.
    s = np.linspace(-3*high, 3*high, 400)
    q = np.hypot(s, 0)/radius/wide*nt
    row = np.interp(q, np.arange(nt), grid[nz//5], right=0)
    return grid/(row.sum()*(s[1]-s[0])), high, wide


def local(lat, east, at):
    """Unit vector of a point in the axes east, north, up of a site."""
    a, b, l = radians(lat), radians(at[0]), radians(at[1]-east)
    return np.array([cos(b)*sin(l), sin(b)*cos(a)-cos(b)*sin(a)*cos(l), sin(b)*sin(a)+cos(b)*cos(a)*cos(l)])


def constants(body):
    """Gravity parameter km3/s2 and mean radius in km."""
    gm = {501: 5959.91, 602: 7.2104, 801: 1428.5}  # JPL satellite ephemerides.
    radius = {501: 1821.6, 602: 252.1, 801: 1352.6}
    if body not in gm:
        raise ValueError('Plumes are set up for Io, Enceladus and Triton')
    return gm[body], radius[body]


def view(name, at):
    """Camera toward a plume from a site, km to the nearest vent, and how high it stands over the horizon."""
    q = check(name)
    gm, R = constants(q['body'])
    _, high, _ = table(q['speed_km_s'], q['spread'], q['angle_deg'], gm, R, q.get('slow', 2.))
    best = max(q['vents'], key=lambda v: local(*at, v)[2])
    p = local(*at, best)
    away = np.arccos(np.clip(p[2], -1, 1))
    el = degrees(np.arctan2((R+high*.95)*np.cos(away)-R, (R+high*.95)*np.sin(away)))
    return dict(az=round(degrees(np.arctan2(p[0], p[1])) % 360, 2), el=round(float(np.clip(el*.45, 3, 50)), 2), hfov=round(float(np.clip(4*el, 45, 85)), 1)), float(away*R), float(el)


def spot(name):
    """A site from which the plume stands well over the horizon."""
    q = check(name)
    gm, R = constants(q['body'])
    _, high, wide = table(q['speed_km_s'], q['spread'], q['angle_deg'], gm, R, q.get('slow', 2.))
    lat, east = q['vents'][0][:2]
    # Outside of the umbrella, but close enough that the horizon hides only its foot.
    d = min(degrees(1.7*wide), degrees(np.arccos(R/(R+.6*high))))
    if abs(lat) > 50:
        return [round(lat+(d if lat < 0 else -d), 3), round(east % 360, 3)]
    # East of the plume, where the Sun sets behind it and makes it glow.
    return [round(lat, 3), round((east+d/cos(radians(lat))) % 360, 3)]


def paint(names, g, cam, w, h, seed=1, spp=2):
    """Added light (h, w, 3) and the share that passes (h, w), for a camera on the ground of the same body."""
    from observations.sky import direction
    sun = direction(g['sun']['az'], g['sun']['el'])
    axes = direction(cam['az'], cam['el']), direction(cam['az']+90, 0), direction(cam['az'], cam['el']+90)
    _, R = constants(g['body'])
    return march(names, g['body'], lambda v: local(g['lat'], g['east'], v), [0, 0, R], axes, sun, 2*tan(radians(cam['hfov']/2)), w, h, seed, spp)


def march(names, body, where, eye, axes, sun, width, w, h, seed=1, spp=2):
    """The same for any camera. where turns [latitude, east] into a unit vector in the axes of eye, axes and sun.

    axes: forward, right, up. width: of the picture at distance 1.
    """
    if w > 1100:
        # Plumes are soft. A finer grid would only cost time.
        light, through = march(names, body, where, eye, axes, sun, width, 1100, round(1100*h/w), seed, spp)
        def grow(a):
            return np.asarray(Image.fromarray(a).resize((w, h), Image.BICUBIC))
        return np.maximum(0, np.stack([grow(light[..., k]) for k in range(3)], -1)), np.clip(grow(through), 0, 1)
    kinds, rows = [], []
    for name in names:
        q = check(name, body)
        gm, R = constants(body)
        grid, high, wide = table(q['speed_km_s'], q['spread'], q['angle_deg'], gm, R, q.get('slow', 2.))
        for vent in q['vents']:
            rows.append([*where(vent[:2]), vent[2] if len(vent) > 2 else 1., high, wide, q['optical_depth'], q['forward'],
                         q.get('fine', 0), q.get('albedo', .95), q.get('streams', .6), *q.get('color', [1., 1., 1.]), *grid.shape, len(kinds)])
        kinds.append(grid)
    with tempfile.TemporaryDirectory() as d:
        for k, grid in enumerate(kinds):
            grid.astype('f').tofile(f'{d}/table{k}')
        values = [w, h, spp, seed, width/w, R, *eye, *np.ravel(axes), *sun, len(kinds), len(rows), *(grid.size for grid in kinds), *(x for r in rows for x in r)]
        subprocess.run([str(program('plume')), d, d+'/out'], input=' '.join(map(str, values)), text=True, check=True)
        out = np.fromfile(d+'/out', 'f').reshape(h, w, 4)
    return out[..., :3], out[..., 3]
