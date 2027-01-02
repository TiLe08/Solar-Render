"""Clouds and weather as data, for any renderer and any world with air.

library/clouds holds one file per type of cloud, library/weather ready mixtures of them. layers()
turns a list such as [{"type": "cumulus", "cover": 0.3}] into numbers for engine/weather.
"""
import hashlib
import json
import os
import subprocess
import tempfile
from math import cos, radians, sin
from pathlib import Path

import numpy as np

from engine import aerosol, grown
from engine.bundle import ROOT

CLOUDS, WEATHER = ROOT/'library/clouds', ROOT/'library/weather'
FORMS = ('heaps', 'sheet', 'ice', 'storm', 'lens')
# What a scene may change about a cloud type.
LIMITS = dict(cover=(.01, 1), base_m=(0, 5000000), base_bar=(1e-4, 100), thickness_m=(50, 300000), cell_m=(200, 3000000), optical_depth=(.01, 200), extinction_per_m=(1e-7, .5),
              bumps=(0, 2), halo=(0, 1), rain_mm_h=(0, 200), virga=(0, 1), wisps=(-1, 1), softness=(.2, 4), swirl=(0, 3), shear=(-6, 6), waves_m=(200, 400000), crests=(0, 1.5))
FOG = dict(visibility_m=(10, 20000), depth_m=(5, 3000), patchy=(0, 1))
TITLES = dict(color=list, title=str, source=str, assumptions=list, form=str, height_to_width=list, rains=bool)


def number(v, lo, hi, name):
    if type(v) not in (int, float) or not np.isfinite(v) or not lo <= v <= hi:
        raise ValueError(f'{name} is a number from {lo:g} to {hi:g}')


def names(folder=CLOUDS):
    return sorted(p.stem for p in folder.glob('*.json'))


def kind(name):
    """One cloud type."""
    if name not in names():
        raise ValueError(f"Unknown cloud type {name}. Choose from {', '.join(names())}, or add library/clouds/{name}.json")
    return json.loads((CLOUDS/(name+'.json')).read_text())


def preset(name):
    """One ready mixture of weather."""
    if name not in names(WEATHER):
        raise ValueError(f"Unknown weather {name}. Choose from real, clear, {', '.join(names(WEATHER))}")
    q = json.loads((WEATHER/(name+'.json')).read_text())
    return {k: v for k, v in q.items() if k not in ('title', 'source', 'assumptions')}


def check_color(c):
    if 'color' in c and (not isinstance(c['color'], list) or len(c['color']) != 3 or any(type(x) not in (int, float) or not .3 <= x <= 1 for x in c['color'])):
        raise ValueError('color is the share of red, green and blue light left after one scattering, three numbers from 0.3 to 1. Even .95 is a strong tint')


def check_clouds(clouds):
    if not isinstance(clouds, list) or len(clouds) > 6:
        raise ValueError('clouds is a list of up to six layers')
    for c in clouds:
        if not isinstance(c, dict) or 'type' not in c or set(c)-{'type', 'at', 'shape', 'color', *LIMITS}:
            raise ValueError(f"a cloud layer needs a type and may set at, shape, {', '.join(LIMITS)}")
        kind(c['type'])
        check_color(c)
        for k, v in c.items():
            if k in LIMITS:
                number(v, *LIMITS[k], k)
        if 'shape' in c and (kind(c['type'])['form'] != 'storm' or c['shape'] not in grown.shapes('storm')):
            raise ValueError(f"shape names a grown storm: {', '.join(grown.shapes('storm'))}. Only storm clouds have it")
        if 'at' in c:
            if not isinstance(c['at'], list) or len(c['at']) != 2:
                raise ValueError('at is [azimuth in degrees, distance in km]')
            number(c['at'][0], -360, 360, 'azimuth')
            number(c['at'][1], .5, 3000, 'distance')


def check_fog(fog):
    if not isinstance(fog, dict) or set(fog)-set(FOG) or 'visibility_m' not in fog:
        raise ValueError('fog has visibility_m, depth_m and patchy')
    for k, v in fog.items():
        number(v, *FOG[k], k)


def check_lightning(q):
    if not isinstance(q, dict) or set(q)-{*LIGHTNING, 'at'} or 'flashes' not in q:
        raise ValueError('lightning has flashes, shutter_s, energy_mj, open and at')
    for k in set(q) & set(LIGHTNING):
        number(q[k], *LIGHTNING[k], k)
    if type(q['flashes']) is not int:
        raise ValueError('flashes is a whole number')
    if 'at' in q:
        if not isinstance(q['at'], list) or len(q['at']) != 2:
            raise ValueError('at is [azimuth in degrees, distance in km]')
        number(q['at'][0], -360, 360, 'azimuth')
        number(q['at'][1], .3, 3000, 'distance')


def lightning(q):
    """Flashes for the renderer: number, seconds the shutter is open, where the first one starts, the light of each in J, and the share that leaves the cloud."""
    if not q:
        return []
    a, r = q.get('at', (0, 0))
    return [q['flashes'], q.get('shutter_s', 4.), 1000*r*sin(radians(a)), 1000*r*cos(radians(a)), 1e6*q.get('energy_mj', 4.), q.get('open', 0.)]


def falling(rate, snow):
    """Extinction per m by rain or dry snow at a rate in mm/h. ITU-R P.1814."""
    return (5.42*rate**1.38 if snow else 1.076*rate**.67)/4.343/1000 if rate > 0 else 0.


def layers(clouds, ground_m, celsius=15., rate=0.):
    """Layers for the renderer. base_m counts from the ground, or from sea level as base_asl_m."""
    out = []
    full = [{**{k: v for k, v in kind(c['type']).items() if k not in ('title', 'source', 'assumptions')}, **c} for c in clouds]
    if rate and not any(c.get('rain_mm_h') for c in full):
        wet = [c for c in full if c.get('rains')] or sorted((c for c in full if c['form'] != 'ice'), key=lambda c: c.get('base_asl_m', c['base_m']))[:1]
        for c in wet:
            c['rain_mm_h'] = rate if c['form'] == 'sheet' else min(60., rate/max(.05, c['cover']))
    for c in full:
        thick, snow = c['thickness_m'], celsius < 1
        ext = c['optical_depth']/thick if 'optical_depth' in c else c['extinction_per_m']
        x, y = (1000*c['at'][1]*f(radians(c['at'][0])) for f in (sin, cos)) if 'at' in c else (0., 0.)
        out.append([float(v) for v in (c.get('base_asl_m', ground_m+c['base_m']), thick, c['cover'], ext, c['cell_m'], FORMS.index(c['form']),
                                       *c.get('height_to_width', (.3, .72)), c.get('bumps', 1.), falling(c.get('rain_mm_h', 0.), snow), snow, c.get('virga', 0.), x, y, c.get('halo', 0.), grown.shapes('storm').index(c['shape'])+1 if 'shape' in c else 0, c.get('wisps', 0.), c.get('softness', 1.), *c.get('color', (1, 1, 1)), c.get('swirl', 0.), c.get('shear', 0.), c.get('waves_m', 0.), c.get('crests', .7) if c.get('waves_m') else 0.)])
    order = sorted(range(len(out)), key=lambda i: out[i][0])
    return [out[i] for i in order], [full[i] for i in order]


def fog(q, ground_m):
    """Fog for the renderer: extinction, top above sea level, softness, patchiness. Koschmieder's 3.91."""
    if not q:
        return []
    depth = q.get('depth_m', 100.)
    return [3.91/q['visibility_m'], ground_m+depth, .55*depth, q.get('patchy', .5)]


def check_type(name):
    c = kind(name)
    unknown = set(c)-set(LIMITS)-set(TITLES)
    if unknown:
        raise ValueError(f'unknown cloud settings {sorted(unknown)}')
    if c.get('form') not in FORMS:
        raise ValueError('form is one of '+', '.join(FORMS))
    if ('optical_depth' in c) == ('extinction_per_m' in c):
        raise ValueError('set optical_depth or extinction_per_m, not both')
    for k in ('cover', 'thickness_m', 'cell_m'):
        if k not in c:
            raise ValueError('fill in '+k)
    if ('base_m' in c) == ('base_bar' in c):
        raise ValueError('set base_m, or base_bar inside a giant planet, not both')
    check_color(c)
    for k in set(c) & set(LIMITS):
        number(c[k], *LIMITS[k], k)
    if not all(isinstance(c.get(k), str) and 'TODO' not in c[k] for k in ('title', 'source')) or not c.get('assumptions'):
        raise ValueError('fill in title, source and assumptions')
    tau = c.get('optical_depth') or c['extinction_per_m']*c['thickness_m']
    return f"{c['form']}, base {c['base_m'] if 'base_m' in c else c['base_bar']} {'m' if 'base_m' in c else 'bar'}, {c['thickness_m']} m thick, optical depth about {tau:.3g}"


# The air of a world, as "atmosphere" in its body.json or in a scene.
AIR = dict(gas_optical_depth=(0, 5), gas_height_m=(1000, 1000000), dust_optical_depth=(0, 8), dust_height_m=(100, 2000000), ozone_du=(0, 2000),
           deepest_bar=(.001, 1000), top_m=(20000, 5000000), radius_m=(1e5, 3e8))
WIND = dict(wind_m_s=(0, 3000), wind_from=(-360, 360), temperature_c=(-250, 500), rain_mm_h=(0, 200))
LIGHTNING = dict(flashes=(1, 12), shutter_s=(.01, 120), energy_mj=(.01, 1e8), open=(0, 1))
DUST = dict(radius_um=(.02, 20), variance=(.01, .4), index=(1.01, 3))


def check_air(a):
    if not isinstance(a, dict) or set(a)-{*AIR, 'dust', 'absorber', 'abyss', 'source', 'assumptions'} or 'gas_optical_depth' not in a or 'gas_height_m' not in a:
        raise ValueError(f"atmosphere needs gas_optical_depth and gas_height_m, and may set {', '.join([*AIR, 'dust'])}")
    for k in set(a) & set(AIR):
        number(a[k], *AIR[k], k)
    if a.get('dust_optical_depth') and 'dust' not in a:
        raise ValueError('atmosphere with dust_optical_depth needs dust')
    if 'absorber' in a:
        absorber(a)
    if 'dust' in a:
        d = a['dust']
        if not isinstance(d, dict) or set(d) != {*DUST, 'absorption'}:
            raise ValueError('dust has radius_um, variance, index and absorption')
        for k in DUST:
            number(d[k], *DUST[k], k)
        if not isinstance(d['absorption'], list) or not d['absorption'] or any(not isinstance(p, list) or len(p) != 2 or not 100 < p[0] < 3000 or not 0 <= p[1] < 3 for p in d['absorption']):
            raise ValueError('absorption lists [wavelength in nm, imaginary refractive index]')


def absorber(a):
    """Optical depth of an absorbing gas above the deepest level by wavelength, the height where it freezes out, and the share left above."""
    q = a.get('absorber')
    if not q:
        return [], 1e9, 1.
    f = ROOT/'library/gases'/(q.get('gas', '')+'.json')
    if not f.exists() or set(q)-{'gas', 'km_amagat', 'condenses_bar', 'above'}:
        raise ValueError('absorber has gas (a file in library/gases), km_amagat, condenses_bar and above')
    number(q['km_amagat'], 0, 1e5, 'km_amagat')
    lam, k = np.array(json.loads(f.read_text())['absorption_per_km_amagat']).T
    cold = a['gas_height_m']*np.log(a['deepest_bar']/q['condenses_bar']) if 'condenses_bar' in q else 1e9
    return q['km_amagat']*np.interp(390+30*np.arange(12), lam, k), cold, q.get('above', 1.)


def check_weather(w):
    """Weather of a scene away from Earth: a preset name, clear, or settings."""
    if isinstance(w, str):
        return w == 'clear' or bool(preset(w))
    if not isinstance(w, dict) or set(w)-{'clouds', 'fog', 'lightning', 'dust_optical_depth', *WIND}:
        raise ValueError(f"weather is clear, a preset, or has clouds, fog, lightning, dust_optical_depth, {', '.join(WIND)}")
    check_clouds(w.get('clouds', []))
    if 'fog' in w:
        check_fog(w['fog'])
    if 'lightning' in w:
        check_lightning(w['lightning'])
    for k in set(w) & set(WIND):
        number(w[k], *WIND[k], k)
    if 'dust_optical_depth' in w:
        number(w['dust_optical_depth'], *AIR['dust_optical_depth'], 'dust_optical_depth')


def build():
    folder = ROOT/'engine/weather'
    digest = hashlib.sha256(b''.join(f.read_bytes() for f in sorted(folder.glob('*.[ch]pp')))).hexdigest()[:16]
    exe = ROOT/'.build'/('sky-'+digest)
    if not exe.exists():
        exe.parent.mkdir(exist_ok=True)
        with tempfile.TemporaryDirectory(dir=exe.parent) as d:
            subprocess.run(['g++', '-std=c++20', '-O3', '-march=native', '-fopenmp', str(folder/'sky.cpp'), '-o', d+'/sky'], check=True)
            os.replace(d+'/sky', exe)
    return exe


def compute(folder, air, radius_m, sources, camera, width, height, soil, weather=None, star_k=0, eye=2., spp=4, seed=84, stellar_disk=None, thermal=None, fall=None):
    """Write the sky of a world into folder/air for engine/weather/layer.hpp and return what it holds.

    sources: directions to the star or stars with their power, 1 for a star as bright as white. weather: clouds, fog,
    wind_m_s, wind_from, temperature_c and rain_mm_h as in the scenes of Earth. Heights count from the ground here.
    """
    check_air(air)
    weather = {} if weather in (None, 'clear') else preset(weather) if isinstance(weather, str) else weather
    weather = {k: v for k, v in weather.items() if k in ('clouds', 'fog', 'lightning', 'dust_optical_depth', *WIND)}
    check_weather(weather)
    air = dict(air, dust_optical_depth=weather.get('dust_optical_depth', air.get('dust_optical_depth', 0)))
    layer, full = layers(weather.get('clouds', []), 0., weather.get('temperature_c', 15.), weather.get('rain_mm_h', 0.))
    lines = dict(width=width, height=height, spp=spp, seed=seed, **camera, eye=eye, radius=radius_m, gas=air['gas_optical_depth']/air['gas_height_m'], gas_height=air['gas_height_m'],
                 dust=air.get('dust_optical_depth', 0), dust_height=air.get('dust_height_m', 1500), ozone=air.get('ozone_du', 0), star=star_k, soil=soil,
                 sources=[x for d, p in sources for x in (*d, p)], clouds=[x for c in layer for x in c], fog=fog(weather.get('fog'), 0.), lightning=lightning(weather.get('lightning')),
                 wind=weather.get('wind_m_s', 4.), wind_from=weather.get('wind_from', 270.))
    if stellar_disk is not None:
        lines['star_disk'] = stellar_disk
    if thermal is not None:
        lines['thermal'] = thermal
    if fall is not None:
        lines['fall'] = fall
    if 'absorber' in air:
        lines['absorber'], lines['cold'], lines['above'] = absorber(air)
    lines['top'], lines['abyss'] = air.get('top_m', 100000), 'deepest_bar' in air
    if air.get('dust_optical_depth'):
        d = air['dust']
        ext, albedo, phase = aerosol.table(d['radius_um'], d['variance'], d['index'], tuple(map(tuple, d['absorption'])))
        lines.update(extinction=ext, albedo=albedo, phase=phase, angles=aerosol.ANGLES)
    text = '\n'.join(k+' '+' '.join(f'{float(x):.9g}' for x in np.ravel(v)) for k, v in lines.items())
    grown.write(folder, {c['form'] for c in full})
    said = subprocess.run([str(build()), str(folder)], input=text, text=True, check=True, stdout=subprocess.PIPE).stdout
    stats = {k: v[0] if len(v) == 1 else v for k, *v in ([k, *map(float, v)] for k, *v in map(str.split, said.splitlines()))}
    return dict(air={k: v for k, v in air.items()}, weather=weather, layers=full, star_k=star_k or 5772, **stats)


def picture(folder):
    """The sky of folder/air as an array, height x width x 6: light added, then the share let through."""
    f = Path(folder)/'air'
    w, h = np.fromfile(f, 'i4', 2)
    return np.fromfile(f, 'f', w*h*6, offset=96).reshape(h, w, 6)
