"""Stars, the Milky Way and nebulas as seen from any place in or outside our Galaxy.

Positions are heliocentric galactic coordinates in kiloparsecs: x toward the galactic center,
y along the direction of rotation, z toward the galactic north pole. Close to the Sun the
measured sky is used. Farther away it is replaced by the models in galaxies/NAME/galaxy.json,
and stars that no survey from Earth can single out are drawn from measured statistics.
"""
from functools import lru_cache
import hashlib
import json
from math import cos, log, pi, radians, sin
from pathlib import Path
import subprocess
import tempfile

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT/'.build/sky'
CODE = ROOT/'galaxies/sky/galaxy.cpp'
# Rows are galactic axes in ICRF (Hipparcos catalog, vol. 1, eq. 1.5.11).
GALACTIC = np.array([[-.0548755604, -.8734370902, -.4838350155],
                     [.4941094279, -.4448296300, .7469822445],
                     [-.8676661490, -.1980763734, .4559837762]])
MEASURED_KPC = .3  # Up to here the whole-sky maps seen from the Sun still hold.


def position(ra, dec, distance_kpc):
    r, d = radians(ra), radians(dec)
    return GALACTIC@np.array([cos(d)*cos(r), cos(d)*sin(r), sin(d)])*distance_kpc


def place(where):
    """Heliocentric galactic position in kpc from one of the ways a file may state it."""
    if 'distance_pc' in where:
        return position(where['ra'], where['dec'], where['distance_pc']/1000)
    if 'near' in where:
        # On our side of a nebula, so that it shows the face we know.
        at = place(nebulas()[where['near']]['place'])
        return at-at/np.linalg.norm(at)*where['away_pc']/1000
    if 'galactic_kpc' in where:
        return np.array(where['galactic_kpc'], float)
    if 'galaxy' in where:
        # Radius, angle and height in the disk of a galaxy. Angle 0 of the Milky Way points at the Sun.
        g = galaxies()[where['galaxy']]
        a = radians(where['angle_deg'])
        r = where['radius_kpc']
        return g['at']+g['axes'].T@np.array([r*cos(a), r*sin(a), where['height_kpc']])
    raise ValueError('State a place as ra, dec, distance_pc, or near a nebula with away_pc, or galactic_kpc, or galaxy with radius_kpc, angle_deg, height_kpc')


@lru_cache(1)
def galaxies():
    out = {}
    for path in sorted((ROOT/'galaxies').glob('*/galaxy.json')):
        g = json.loads(path.read_text(encoding='utf-8'))
        c = g['center']
        g['at'] = position(c['ra'], c['dec'], c['distance_kpc'])
        if 'tilt' in g:
            # The disk normal from inclination, major axis and the side nearer to us.
            t = g['tilt']
            r, d = radians(c['ra']), radians(c['dec'])
            toward = -np.array([cos(d)*cos(r), cos(d)*sin(r), sin(d)])
            east = np.array([-sin(r), cos(r), 0])
            north = np.array([-sin(d)*cos(r), -sin(d)*sin(r), cos(d)])
            on_sky = lambda a: north*cos(radians(a))+east*sin(radians(a))
            i = radians(t['inclination_deg'])
            z = toward*cos(i)-on_sky(t['near_side_deg'])*sin(i)
            x = on_sky(t['position_angle_deg'])
            g['axes'] = np.array([x, np.cross(z, x), z])@GALACTIC.T
        else:
            g['at'][2] = -.0208  # The Sun lies 20.8 pc above the plane (Bennett and Bovy 2019).
            g['axes'] = np.array([[-1., 0, 0], [0, -1., 0], [0, 0, 1.]])
        g['radius'] = g['maps']['radius_kpc'] if 'maps' in g else 4.5*g['disk']['length_kpc']
        out[path.parent.name] = g
    return out


@lru_cache(1)
def nebulas():
    out = {}
    for path in sorted((ROOT/'library/nebulas').glob('*.json')):
        out[path.stem] = json.loads(path.read_text(encoding='utf-8'))
    return out


def density(p):
    """Smooth star density at positions p, relative to the solar neighborhood: old stars, young stars."""
    old, young = np.zeros(len(p)), np.zeros(len(p))
    for g in galaxies().values():
        q = (p-g['at'])@g['axes'].T
        R, h, d = np.hypot(q[:, 0], q[:, 1]), np.abs(q[:, 2]), g['disk']
        r = np.hypot(R, h)
        disk = np.exp(-R/d['length_kpc'])*(R < 5.6*d['length_kpc'])
        s = (((q[:, 0]*.891-q[:, 1]*.454)/1.58)**2+((q[:, 0]*.454+q[:, 1]*.891)/.62)**2)**2+(q[:, 2]/.43)**4
        old += (d['old_Lsun_pc2']*disk*np.exp(-h/.3)/600+d['thick_Lsun_pc2']*np.exp(-R/(.8*d['length_kpc'])-h/.9)/1800
                + g['bulge_Lsun']/8.6e9*np.exp(-.5*np.sqrt(s))+g['halo_Lsun']*3.3e-11*(1+(r/1.2)**2)**-1.7*(r < 18))
        young += d['young_Lsun_pc2']*disk*np.exp(-h/.085)/170
    return np.stack([old, young], 1)


def dimming(a, b):
    """Smooth extinction in V magnitudes between points."""
    total = np.zeros(len(b))
    for t in (np.arange(6)+.5)/6:
        p = a+(b-a)*t
        for g in galaxies().values():
            q = (p-g['at'])@g['axes'].T
            total += .32*g['dust_mag_kpc']*np.exp(-np.hypot(q[:, 0], q[:, 1])/(1.35*g['disk']['length_kpc'])-np.abs(q[:, 2])/.135)
    return total/6*np.linalg.norm(b-a, axis=1)


FAINTEST = 9.  # Stars down to this magnitude are drawn one by one.


def ball(n, radius, rng):
    v = rng.normal(size=(n, 3))
    return v/np.linalg.norm(v, axis=1)[:, None]*(radius*rng.random(n)**(1/3))[:, None]


@lru_cache(1)
def statistics():
    """How many stars of each brightness and color fill space near the Sun, from the measured catalog."""
    from observations.stars import catalog
    c = catalog()
    d = c['distance_pc']
    M = c['magnitude']-5*np.log10(d/10)
    young = (c['color'] < .3) & (M < 3.5)
    here, rng = np.zeros((1, 3)), np.random.default_rng(3)
    local = density(here)[0]
    bins = []
    for m in np.arange(-8., 12., .5):
        for kind in (0, 1):
            q = (M >= m) & (M < m+.5) & (young == bool(kind))
            if m < 5:
                q &= c['magnitude'] < FAINTEST
                reach = 10**((FAINTEST-m-.25+5)/5)/1000
                p = ball(20000, reach, rng)
                seen = m+.25+5*np.log10(np.linalg.norm(p, axis=1)*100)+dimming(here, p) < FAINTEST
                volume = 4/3*pi*(reach*1000)**3*(density(p)[:, kind]/local[kind]*seen).mean()
            else:
                q &= (d < 50) & (c['magnitude'] < 15)
                volume = 4/3*pi*50**3
            if q.sum() > 2:
                bins.append(dict(M=m, kind=kind, per_pc3=float(q.sum()/volume), stars=np.where(q)[0]))
    light = np.array([b['per_pc3']*10**(-.4*(b['M']+.25)) for b in bins])
    mids = np.array([b['M']+.25 for b in bins])
    mean = float((light*mids).sum()/light.sum())
    return dict(bins=bins, magnitude=M, local=local, faint=(mean, float(np.sqrt((light*(mids-mean)**2).sum()/light.sum()))),
                light_pc3=float(light.sum()*10**(.4*4.83)))


def unseen(eye):
    """Stars bright enough at this place that no catalog made on Earth lists, by measured statistics."""
    from observations.stars import catalog
    s, color = statistics(), catalog()['color']
    rng = np.random.default_rng(int(hashlib.sha256(np.round(eye, 6).tobytes()).hexdigest()[:8], 16))
    where, bright, bv = [], [], []
    for b in s['bins']:
        reach = min(10**((FAINTEST-b['M']+5)/5)/1000, 60.)
        volume = 4/3*pi*(reach*1000)**3
        trial = density(eye+ball(4000, reach, rng))[:, b['kind']]/s['local'][b['kind']]
        top = max(trial.max()*1.3, 1e-9)
        n = b['per_pc3']*volume*top
        if n < 1e-3:
            continue
        n = min(int(rng.poisson(min(n, 1e7))), 3000000)
        p = eye+ball(n, reach, rng)
        p = p[rng.random(n) < density(p)[:, b['kind']]/s['local'][b['kind']]/top]
        i = rng.choice(b['stars'], len(p))
        M = s['magnitude'][i]
        m = M+5*np.log10(np.linalg.norm(p-eye, axis=1)*100+1e-9)+dimming(eye, p)
        known = M+5*np.log10(np.linalg.norm(p, axis=1)*100+1e-9)+dimming(np.zeros(3), p) < FAINTEST
        keep = (m < FAINTEST) & ~known
        where.append(p[keep])
        bright.append(m[keep])
        bv.append(color[i][keep])
    if not where:
        return np.zeros((0, 3)), np.zeros(0), np.zeros(0)
    return np.vstack(where), np.concatenate(bright), np.concatenate(bv)


def landmarks():
    """Things in the sky that a camera can be pointed at, besides planets and moons."""
    return dict(home=np.zeros(3), **{k: g['at'] for k, g in galaxies().items()}, **{k: place(n['place']) for k, n in nebulas().items()})


def toward(name, eye):
    """Direction to a landmark in galactic axes, and its distance in kpc."""
    v = landmarks()[name]-eye
    d = float(np.linalg.norm(v))
    if d < 1e-9:
        raise ValueError(f'The camera is at {name} already')
    return v/d, d


def program():
    work = ROOT/'.build'
    work.mkdir(exist_ok=True)
    exe = work/('galaxy-'+hashlib.sha256(CODE.read_bytes()).hexdigest()[:16])
    if not exe.exists():
        with tempfile.TemporaryDirectory(dir=work) as d:
            subprocess.run(['g++', '-std=c++17', '-O3', '-ffast-math', '-fopenmp', str(CODE), '-o', d+'/galaxy'], check=True)
            Path(d+'/galaxy').replace(exe)
    return exe


@lru_cache(None)
def chart(name):
    """Unpacked light and dust of a galaxy built from telescope images, as a file for the renderer."""
    from PIL import Image
    folder = ROOT/'galaxies'/name
    data = [(folder/k).read_bytes() for k in ('light.jpg', 'dust.jpg')]
    path = CACHE/('chart-'+name+'-'+hashlib.sha256(b''.join(data)).hexdigest()[:16])
    light = Image.open(folder/'light.jpg')
    if not path.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=CACHE) as d:
            np.dstack([np.asarray(light.convert('RGB')), np.asarray(Image.open(folder/'dust.jpg').convert('L'))]).tofile(d+'/chart')
            Path(d+'/chart').replace(path)
    return light.size[0], path


def diffuse(eye, width=2048, far=None, with_nebulas=True, axis=(0., 0., 1.), cone=-2., camera=None, only=None):
    """Model of all light too faint or too far to be drawn as single stars, height x width x RGB."""
    from observations.stars import tint
    # camera: right, up, tangent of the half width, height in pixels and samples per pixel, for a flat picture.
    height = camera['height'] if camera else width//2
    lens = [camera['lens'], camera['spp'], *camera['right'], *camera['up']] if camera else [0, 1, *[0]*6]
    # A galaxy smaller than two pixels of a sky map is left out.
    wide = lambda g: 2*g['radius']/max(1e-9, np.linalg.norm(g['at']-eye)) > (2*lens[0] if lens[0] else 2*np.pi)/width*2
    shown = {k: g for k, g in galaxies().items() if (k in only if only is not None else wide(g))}
    values = [width, height, *eye, *axis, cone, *lens, *(far or statistics()['faint']), len(shown)]
    for name, g in shown.items():
        # Between its own stars, a galaxy needs clouds finer than any map. From outside, the map of the real one is better.
        along = g['axes']@(np.asarray(eye)-g['at'])
        inside = 'arms' in g and np.hypot(*along[:2]) < 1.3*g['radius'] and abs(along[2]) < 1.5
        if 'maps' in g and not inside:
            q = g['maps']
            size, path = chart(name)
            values += [*g['at'], *g['axes'].ravel(), 1, *[0]*9, *[0]*15, size, q['radius_kpc'], q['top_Lsun_pc2'], q['soft_Lsun_pc2'],
                       q['dust_top'], len(q['balls'])]
            for b in q['balls']:
                values += [*b['at_kpc'], b['radius_kpc']]
            values.append(path)
            continue
        d, a, c = g['disk'], g['arms'], g['color_BV']
        values += [*g['at'], *g['axes'].ravel(), d['length_kpc'], d['old_Lsun_pc2'], d['young_Lsun_pc2'], d['thick_Lsun_pc2'],
                   g['bulge_Lsun'], g['halo_Lsun'], g['dust_mag_kpc'], a['ring_kpc'], radians(a['pitch_deg']), radians(a['phase_deg'])]
        for k in ('old', 'young', 'thick', 'bulge', 'halo'):
            values += tint(c[k]).tolist()
        values.append(0)
    clouds = list(nebulas().values()) if with_nebulas else []
    values.append(len(clouds))
    for n in clouds:
        values += [*place(n['place']), n['radius_pc']/1000, n['luminosity_Lsun'], n.get('shell', 0), n.get('filaments', 0),
                   n.get('oxygen', 0), n.get('dust', 0), *n['rgb'], n.get('seed', 1)]
    text = ' '.join(str(v) if isinstance(v, (int, Path)) else repr(float(v)) for v in values)
    key = hashlib.sha256((text+hashlib.sha256(CODE.read_bytes()).hexdigest()).encode()).hexdigest()[:20]
    path = CACHE/(key+'.f32')
    if not path.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=CACHE) as d:
            subprocess.run([str(program()), d+'/map'], input=text, text=True, check=True)
            Path(d+'/map').replace(path)
    return np.fromfile(path, 'f').reshape(height, width, 3)
