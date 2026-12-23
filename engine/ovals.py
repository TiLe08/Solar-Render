"""Aurora of Jupiter and Saturn, seen from a spacecraft.

Jupiter: field lines of the measured magnetic field lead from the ring of plasma around the planet down to
the clouds, and from the moons Io, Europa and Ganymede to their footprints. Saturn: rings around its pole,
which lies within a hundredth of a degree of the magnetic pole. The light itself stands in the high air as curtains.
"""
from functools import lru_cache
import json
import subprocess
import tempfile
from math import cos, pi, radians, sin

import numpy as np

from engine import aurora
from engine.bundle import ROOT

FOLDER = ROOT/'library/giant-auroras'
REACH = 48.  # The maps end this many degrees from the pole.
KINDS = ('visible', 'ultraviolet')
NEEDED = dict(bottom_km=(0, 3000), scale_km=(10, 3000), haze_scale_km=(10, 5000), brightness_kr=(.1, 1e5), width_km=(20, 5000))


def names():
    return sorted(p.stem for p in FOLDER.glob('*.json'))


@lru_cache(8)
def preset(name):
    if name not in names():
        raise ValueError(f"Unknown aurora {name}. Choose from {', '.join(names())}")
    p = json.loads((FOLDER/(name+'.json')).read_text(encoding='utf-8'))
    for k, (lo, hi) in NEEDED.items():
        if type(p.get(k)) not in (int, float) or not lo <= p[k] <= hi:
            raise ValueError(f'{k} is a number from {lo:g} to {hi:g}')
    if ('field' in p) == ('oval' in p):
        raise ValueError('An aurora has a field file or an oval')
    return p


def check(q, body):
    """Settings of a scene: a name, or a name with the kind of light."""
    q = dict(name=q) if isinstance(q, str) else q
    if not isinstance(q, dict) or set(q)-{'name', 'light', 'seed', 'gain'} or 'name' not in q:
        raise ValueError('aurora has name, light, gain and seed')
    if q.get('light', 'visible') not in KINDS:
        raise ValueError(f"light is {' or '.join(KINDS)}")
    if type(q.get('gain', 1)) not in (int, float) or not .01 <= q.get('gain', 1) <= 1e6:
        raise ValueError('gain is a number from 0.01 to 1000000')
    if preset(q['name'])['body'] != body:
        raise ValueError(f"{preset(q['name'])['title']} does not belong to this planet")
    return dict(dict(light='visible', seed=84, gain=1), **q)


@lru_cache(2)
def coefficients(path):
    f = json.loads((ROOT/path).read_text(encoding='utf-8'))
    return np.array(f['g'])*1., np.array(f['h'])*1., f['radius_km']


def field(p, path):
    """Magnetic field in nT at points (n, 3) in planet radii, fixed axes, from Schmidt coefficients."""
    g, h, _ = coefficients(path)
    top = int(round((2*len(g)+2.25)**.5-1.5))
    r = np.linalg.norm(p, axis=1)
    ct = np.clip(p[:, 2]/r, -1, 1)
    st = np.maximum(np.sqrt(1-ct*ct), 1e-9)
    lon = np.arctan2(p[:, 1], p[:, 0])
    P = {(0, 0): np.ones_like(r)}
    D = {(0, 0): np.zeros_like(r)}
    br, bt, bp = np.zeros((3, len(p)))
    at = 0
    for n in range(1, top+1):
        for m in range(n+1):
            if m == n:
                k = 1. if n == 1 else (1-1/(2*n))**.5
                P[n, m], D[n, m] = k*st*P[n-1, n-1], k*(st*D[n-1, n-1]+ct*P[n-1, n-1])
            else:
                a, b = (2*n-1)/(n*n-m*m)**.5, (((n-1)**2-m*m)/(n*n-m*m))**.5
                before = P.get((n-2, m), 0.), D.get((n-2, m), 0.)
                P[n, m], D[n, m] = a*ct*P[n-1, m]-b*before[0], a*(ct*D[n-1, m]-st*P[n-1, m])-b*before[1]
            c, s = np.cos(m*lon), np.sin(m*lon)
            q = r**-(n+2.)
            br += (n+1)*q*(g[at]*c+h[at]*s)*P[n, m]
            bt -= q*(g[at]*c+h[at]*s)*D[n, m]
            bp += q*m*(g[at]*s-h[at]*c)*P[n, m]/st
            at += 1
    x, y = np.cos(lon), np.sin(lon)
    return np.stack([br*st*x+bt*ct*x-bp*y, br*st*y+bt*ct*y+bp*x, br*ct-bt*st], 1)


def trace(start, path, north, flat):
    """Follow field lines from points in space down to the clouds. Returns unit vectors, NaN where a line leaves."""
    p = np.array(start, float)
    out = np.full_like(p, np.nan)
    on = np.arange(len(p))
    # On Jupiter the field points away from the north pole.
    way = -1. if north else 1.
    def step(v):
        b = field(v, path)
        return way*b/np.linalg.norm(b, axis=1, keepdims=True)
    for _ in range(4000):
        q = p[on]
        s = (.018*np.linalg.norm(q, axis=1))[:, None]
        k1 = step(q)
        k2 = step(q+.5*s*k1)
        k3 = step(q+.5*s*k2)
        k4 = step(q+s*k3)
        new = q+s*(k1+2*k2+2*k3+k4)/6
        high = lambda v: np.sqrt(v[:, 0]**2+v[:, 1]**2+(v[:, 2]/(1-flat))**2)-1
        a, b = high(q), high(new)
        down = b <= 0
        if down.any():
            f = (a/(a-b))[down, None]
            v = q[down]*(1-f)+new[down]*f
            out[on[down]] = v/np.linalg.norm(v, axis=1, keepdims=True)
        p[on] = new
        on = on[~down & (b < 80)]
        if not len(on):
            break
    return out


def equator(path, radii, n=360):
    """Points on the magnetic equator, where the field runs straight up or down along the dipole."""
    g, h, _ = coefficients(path)
    axis = np.array([g[1], h[1], g[0]])
    axis /= np.linalg.norm(axis)
    a = np.cross(axis, [0, 1., 0])
    a /= np.linalg.norm(a)
    b = np.cross(axis, a)
    t = np.arange(n)/n*2*pi
    return radii*(np.cos(t)[:, None]*a+np.sin(t)[:, None]*b)


def flatten(v, side):
    """Unit vectors as degrees from the pole along two axes."""
    r = np.degrees(np.arctan2(np.hypot(v[..., 0], v[..., 1]), v[..., 2]*side))
    a = np.arctan2(v[..., 1], v[..., 0])
    return r*np.cos(a), r*np.sin(a)


@lru_cache(8)
def mapped(path, radii, north, flat):
    return trace(equator(path, radii, 720), path, north, flat)


def contour(p, side, flat):
    """The main oval as 720 points in degrees around the pole."""
    if 'field' in p:
        v = mapped(p['field'], p['maps_to_radii'], side > 0, flat)
        return np.stack(flatten(v[np.isfinite(v[:, 0])], side), 1)
    lat, shift, wave = p['oval']['north' if side > 0 else 'south']
    t = np.arange(720)/720*2*pi
    r = 90-abs(lat)+wave*(np.sin(t+1)+.35*np.sin(2*t+.4)+.18*np.sin(3*t+2))
    return np.stack([r*np.cos(t)+shift, r*np.sin(t)], 1)


def moons(p, utc, online, side, flat):
    """Footprints: rows of x and y in degrees around the pole along each tail, and the share of the brightness."""
    from observations import ephemeris
    if not p.get('moons'):
        return []
    e, et = ephemeris.shared(online), ephemeris.seconds(utc)
    out = []
    for k, (share, tail) in p['moons'].items():
        d = (e.state(int(k), et)[0]-e.state(p['body'], et)[0])@e.frame(p['body'], et).T/coefficients(p['field'])[2]
        n = 160
        # The plasma turns faster than the moon, so the glow it leaves behind lies ahead of it, to the east.
        a = np.linspace(0, 1, n)**1.6*radians(tail)
        c, s = np.cos(a), np.sin(a)
        rows = np.stack([d[0]*c-d[1]*s, d[0]*s+d[1]*c, np.full(n, d[2])], 1)
        v = trace(rows, p['field'], side > 0, flat)
        ok = np.isfinite(v[:, 0])
        x, y = flatten(v[ok], side)
        fade = (np.exp(-a/radians(tail)*3.2)*.45+np.exp(-(a/radians(.9))**2))[ok]
        out.append((int(k), x, y, share*fade))
    return out


def chart(p, side, n, seed, utc, online, flat, local=0.):
    """Brightness by place around one pole, in kilorayleigh seen from straight above: hard and soft electrons.

    local: east longitude of midnight. The evening side is wide, the morning side narrow and sharp.
    """
    km = p['equator_km']*pi/180
    line = contour(p, side, flat)
    gap = np.hypot(*(np.roll(line, -1, 0)-line).T)
    s = np.r_[0, np.cumsum(gap)]
    m = int(s[-1]*km/24)
    at = np.arange(m)/m*s[-1]
    x, y = (np.interp(at, s, np.r_[line[:, k], line[0, k]]) for k in (0, 1))
    mid = np.array([x.mean(), y.mean()])
    out = np.stack([x, y], 1)-mid
    out /= np.linalg.norm(out, axis=1, keepdims=True)
    hour = np.arctan2(y, x)-radians(local)  # 0 at midnight, growing toward morning.
    dusk = .5-.5*np.sin(hour)
    curves = []
    deg = m/s[-1]
    for k, (poleward, share, spread) in enumerate(p['arcs']):
        rng = np.random.default_rng([seed, k, side+2])
        def wander(knot):
            # Around the pole and back to the start: the last stretch blends into what lay before the first.
            more = min(m//4, int(3*knot*deg)+2)
            a = aurora.curve(m+more, rng, knot*deg)
            f = np.arange(more)/more
            a[m:] = a[m:]*(1-f)+a[:more]*f
            return np.r_[a[m:], a[more:m]]
        loose = min(3., abs(poleward)*.5)
        push = -poleward*(1+.35*dusk)+(.30+.45*loose)*wander(9)+(.13+.12*loose)*wander(2.6)+.05*wander(.8)
        slow = np.exp(.55*wander(22)+.45*wander(5))
        if k:  # Side arcs come and go.
            slow = slow*np.clip(.5+1.1*wander(24)+.4*wander(6), 0, 1.4)
        fine = np.exp(.42*wander(1.1)+.38*wander(.33)+.22*wander(.12))
        wide = p['width_km']*spread*1.45/2.5
        power = p['brightness_kr']*share*slow*fine*(.55+.75*dusk if k else 1.15-.35*dusk)
        curves.append(dict(x=(x+out[:, 0]*push)*km, y=(y+out[:, 1]*push)*km, w=np.full(m, 24.), hard=power, soft=power*.30*np.exp(.5*wander(.5)), width=wide, glow=.2 if k < 2 else .3, energy=1))
    for _, a, b, share in moons(p, utc, online, side, flat):
        power = p['brightness_kr']*share
        step = np.hypot(np.gradient(a), np.gradient(b))*km
        q = max(2, int(step.max()/30)+1)
        fine = np.linspace(0, len(a)-1, len(a)*q)
        a, b, power, step = (np.interp(fine, np.arange(len(a)), v) for v in (a, b, power, step))
        curves.append(dict(x=a*km, y=b*km, w=step/q, hard=power, soft=power*.2, width=p['width_km']*.45, glow=.2, energy=1))
    flux = aurora.chart(curves, REACH*km, n, 0, seed)
    # Diffuse light and restless patches inside the oval.
    c = np.linspace(-REACH, REACH, n//8)
    X, Y = np.meshgrid(c, c)
    ang = np.arctan2(Y-mid[1], X-mid[0])
    order = np.argsort(np.arctan2(y-mid[1], x-mid[0]))
    edge = np.interp(ang, np.arctan2(y-mid[1], x-mid[0])[order], np.hypot(x-mid[0], y-mid[1])[order], period=2*pi)
    inside = np.clip((edge-np.hypot(X-mid[0], Y-mid[1]))/3, 0, 1)
    rng = np.random.default_rng([seed, 77, side+2])
    a = sum(k*aurora.noise(X.ravel()+90+60, Y.ravel()+90+60, rng, scale)[0] for scale, k in ((2.6, .8), (1.0, .6), (.42, .4)))
    a = np.exp(1.25*a.reshape(X.shape))*inside*p['brightness_kr']*p.get('patches', .02)
    from PIL import Image
    a = np.asarray(Image.fromarray(a.astype('f4')).resize((n, n), Image.BICUBIC))
    return np.maximum(0, flux+a[..., None]*np.array([1., .45], 'f'))


def paint(q, model, utc, eye, axes, width, w, online=False, spp=2):
    """Added light (w, w, 3) for a square picture. eye in km, axes: forward, right, up, width of the picture at distance 1."""
    p = dict(preset(q['name']), equator_km=model['axes_km'][0])
    a, _, c = model['axes_km']
    flat = 1-c/a
    n = 4096 if w > 900 else 2048
    night = (model['sun_east_lat'][0]+180) % 360
    if q['light'] == 'visible':
        unit = aurora.line(630.).max()*q['gain']  # The red line of hydrogen, 656 nm, reaches the camera much as red oxygen light does.
        low, high = np.array(p['low_rgb'])*unit, np.array(p['high_rgb'])*unit
    else:
        # No eye sees this light. The color is a choice, the usual one of the Hubble pictures.
        low = high = np.array(p['ultraviolet_rgb'])*q['gain']/p['brightness_kr']
    with tempfile.TemporaryDirectory() as d:
        for k, side in enumerate((1, -1)):
            chart(p, side, n, q['seed'], utc, online, flat, night).tofile(f'{d}/map{k}')
        values = [w, w, spp, width/w, a, c, *eye, *np.ravel(axes), n, REACH, p['bottom_km'], p['scale_km'], p['haze_scale_km'], *low, *high]
        subprocess.run([str(aurora.program('ovals')), d, d+'/out'], input=' '.join(f'{float(x):.12g}' for x in values), text=True, check=True)
        light = np.fromfile(d+'/out', 'f').reshape(w, w, 3)
    return light


def places(name, model, utc, online=False):
    """Where the oval and the footprints lie, in latitude (planetocentric) and east longitude."""
    p = preset(name)
    flat = 1-model['axes_km'][2]/model['axes_km'][0]
    out = {}
    for side, word in ((1, 'north'), (-1, 'south')):
        v = contour(p, side, flat)
        lat = side*(90-np.hypot(*v.T))
        out[word] = dict(lowest_lat=round(float(side*min(side*lat)), 1), highest_lat=round(float(side*max(side*lat)), 1),
                         footprints={k: [round(float(side*(90-np.hypot(x[0], y[0]))), 1), round(float(np.degrees(np.arctan2(y[0], x[0])) % 360), 1)] for k, x, y, _ in moons(p, utc, online, side, flat)})
    return out
