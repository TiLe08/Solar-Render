"""Landscapes of present-day Earth: real terrain, ground color, trees, weather, Sun, Moon and stars.

scene() makes a job from place and time, plan() resolves everything and downloads what is
missing, draw() renders it. The renderer itself is engine/earth/main.cpp.
"""
from datetime import datetime
import hashlib
import json
from math import asin, atan2, cos, degrees, exp, radians, sin, tan
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from PIL import Image, PngImagePlugin

from engine import aurora, exomoon, framing, grown, lighting, lights, models, skies
from observations import atlas, comets, earth, satellite, sky, stars, weather

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT/'engine/earth'
BEND = 1/.87  # Average refraction makes the ground look this much less curved.
EVERGREEN, NEEDLES, DECIDUOUS = {3, 6}, {3: 1., 4: 1., 5: 0., 6: 0., 18: .5, 19: .5}, {4, 5, 18, 19}
SETTINGS = dict(aod=(0, 3), eye=(.05, 500), grass_height=(0, 3), grass=(0, 2), stones=(0, 4), roughness=(0, 3), snowfall=(0, 1), winter=(0, 1), snow_load=(0, 1),
                needle=(0, 1), leafless=(0, 1), tree_height=(2, 80), clearing=(0, 100), stops=(-20, 20), stone_share=(0, .5), rills=(0, 2), crumble=(0, 4), shade=(0, .8), cloud_seed=(0, 2**32-1), massive=(0, 1), scrub=(0, 2))
WEATHER = dict(cloud_low=(0, 1), cloud_mid=(0, 1), cloud_high=(0, 1), cloud_base_m=(50, 12000), wind_m_s=(0, 60), wind_from=(0, 360),
               temperature_c=(-90, 60), humidity=(0, 1), pressure_hpa=(300, 1100), ozone_du=(50, 700), snow_depth_m=(0, 20), rain_mm_h=(0, 200),
               dust_optical_depth=(0, 8))
QUALITY = dict(preview=(640, 4), standard=(1200, 9), final=(1920, 20))


def number(v, lo, hi, name):
    if type(v) not in (int, float) or not np.isfinite(v) or not lo <= v <= hi:
        raise ValueError(f'{name} is a number from {lo:g} to {hi:g}')


def validate(p):
    known = {'name', 'landscape', 'lat', 'east', 'utc', 'camera', 'compose', 'weather', 'color', 'models', 'width', 'height', 'spp', 'seed',
             'notes', 'linear', 'world', 'plants', 'crop', 'exposure', 'surf', 'aurora', 'aurora_seconds', 'comets', *SETTINGS}
    if set(p)-known:
        raise ValueError(f'Unknown Earth settings {sorted(set(p)-known)}')
    if p.get('landscape') != 'earth':
        raise ValueError('An Earth scene needs "landscape": "earth"')
    number(p.get('lat'), -80, 84, 'lat')
    number(p.get('east'), -360, 360, 'east')
    if 'world' in p:
        check_world(p)
    else:
        datetime.strptime(p['utc'], '%Y-%m-%dT%H:%MZ')
    for k, (lo, hi) in SETTINGS.items():
        if k in p:
            number(p[k], lo, hi, k)
    w = p.get('weather', 'real')
    check_weather(w)
    if 'exposure' in p:
        number(p['exposure'], 1e-6, 1e12, 'exposure')
    if 'surf' in p:
        surf(p['surf'])
    if 'crop' in p:
        c = p['crop']
        if not isinstance(c, list) or len(c) != 4 or not (0 <= c[0] < c[2] <= 1 and 0 <= c[1] < c[3] <= 1):
            raise ValueError('crop is left, top, right and bottom as shares of the frame, such as [0.4, 0.5, 0.7, 0.9]')
    if p.get('color', 'season') not in ('season', 'year'):
        raise ValueError('color is season (satellite passes near the date) or year (cloud-free yearly mean)')
    if 'camera' in p and 'compose' in p:
        raise ValueError('Use compose or camera, never both')
    if 'compose' in p and (set(p['compose'])-{'target', 'view'} or p['compose'].get('target') not in (10, 301, 'milky-way', *comets.comets())):
        raise ValueError('compose has target (10 for the Sun, 301 for the Moon, milky-way or the name of a comet) and view')
    if 'world' in p and ('aurora' in p or p.get('comets')):
        raise ValueError('aurora and comets belong to the sky of Earth, not to an invented moon')
    if 'aurora' in p:
        aurora.check(p['aurora'])
    if 'aurora_seconds' in p:
        if 'aurora' not in p:
            raise ValueError('aurora_seconds needs an aurora')
        number(p['aurora_seconds'], .001, 120, 'aurora_seconds')
    if set(p.get('comets', []))-set(comets.comets()):
        raise ValueError('comets lists names from library/comets')
    cam = p.get('camera', {})
    if set(cam)-{'az', 'el', 'hfov'}:
        raise ValueError('camera has az, el and hfov')
    for k, lo, hi in (('az', -360, 360), ('el', -90, 90), ('hfov', 1, 120)):
        if k in cam:
            number(cam[k], lo, hi, k)
    for k, lo, hi in (('width', 64, 8192), ('height', 64, 8192), ('spp', 1, 256), ('seed', 0, 2**32-1)):
        if k in p:
            if type(p[k]) is not int:
                raise ValueError(k+' is a whole number')
            number(p[k], lo, hi, k)


def surf(s):
    """Breaking waves at a shore. height_m is the height of the swell before it feels the ground."""
    if not isinstance(s, dict) or set(s)-{'height_m', 'period_s', 'time_s', 'sand'} or 'height_m' not in s:
        raise ValueError('surf has height_m, and may have period_s, time_s and sand (red, green and blue of dry sand, 0 to 1)')
    for k, lo, hi in (('height_m', .1, 4), ('period_s', 4, 18), ('time_s', 0, 3600)):
        if k in s:
            number(s[k], lo, hi, 'surf '+k)
    sand = s.get('sand', [.26, .215, .17])
    if not isinstance(sand, list) or len(sand) != 3:
        raise ValueError('surf sand is a list of red, green and blue, 0 to 1')
    for v in sand:
        number(v, 0, 1, 'surf sand')
    return dict(surf=s['height_m'], surf_period=s.get('period_s', 9), surf_time=s.get('time_s', 0), surf_sand=sand)


PLANTS = dict(parasol=0, plume=1, fern=2, rosette=3, cushion=5, lantern=7)  # Numbers as in engine/earth/main.cpp.
WORLD = dict(lat=(-89, 89), east=(-180, 180), star_el=(-60, 90), turn=(-360, 360), season=(0, 360))


def check_world(p):
    """A landscape borrowed for another world: its own star, sky, air and plants. No date, as nobody has a calendar for it."""
    w = p['world']
    if not isinstance(w, dict) or set(w)-{'name', 'evening', *WORLD} or not {'name', 'lat', 'east', 'star_el'} <= set(w):
        raise ValueError(f"world needs name, lat, east and star_el, and may set evening and turn. Names: {', '.join(exomoon.names())}")
    for k in set(w) & set(WORLD):
        number(w[k], *WORLD[k], 'world '+k)
    if 'plants' in p and not isinstance(p['plants'], list):
        raise ValueError('plants is a list')
    if 'utc' in p or 'compose' in p or 'camera' not in p or p.get('weather', 'clear') == 'real':
        raise ValueError('A landscape with a world takes star_el instead of utc, a camera instead of compose, and a weather preset, clouds of your own or clear')
    exomoon.load(w['name'])
    for q in p.get('plants', []):
        if not isinstance(q, dict) or set(q) != {'type', 'at', 'height_m'} or q['type'] not in PLANTS or len(q['at']) != 2:
            raise ValueError(f"plants is a list of type ({', '.join(PLANTS)}), at [azimuth, distance in m] and height_m")
        number(q['at'][0], -360, 360, 'azimuth')
        number(q['at'][1], 1, 3000, 'distance')
        number(q['height_m'], .1, 40, 'height_m')


def check_weather(w):
    """Weather of a scene on Earth: real, clear, a preset name, or settings."""
    if isinstance(w, str) and w not in ('real', 'clear'):
        w = skies.preset(w)
    if w not in ('real', 'clear'):
        if not isinstance(w, dict) or set(w)-{*WEATHER, 'clouds', 'fog', 'lightning'}:
            raise ValueError(f"weather is real, clear, {', '.join(skies.names(skies.WEATHER))}, or an object with some of clouds, fog, lightning, {', '.join(sorted(WEATHER))}")
        for k, v in w.items():
            if k == 'clouds':
                skies.check_clouds(v)
            elif k == 'fog':
                skies.check_fog(v)
            elif k == 'lightning':
                skies.check_lightning(v)
            else:
                number(v, *WEATHER[k], k)


def scene(at, utc, look=None, view='landscape', lens=None, placed=(), stops=None, weather='real', glow=None):
    """A complete job from the command line options."""
    if not at or not utc:
        raise ValueError('An Earth landscape needs --at LAT EAST (or a named place) and --utc')
    from engine import place
    lat, east = place.site(atlas.body('earth'), at)
    p = dict(name='earth', landscape='earth', lat=lat, east=east, utc=utc, weather=weather)
    if lens:
        p['camera'] = dict(zip(('az', 'el', 'hfov'), lens))
    elif look:
        targets = {'sun': 10, 'moon': 301, 'milky-way': 'milky-way', **{k: k for k in comets.comets()}}
        if look not in targets:
            raise ValueError('From the ground on Earth --look takes sun, moon, milky-way or a comet of library/comets. Planets appear as points of light at night')
        p['compose'] = dict(target=targets[look], view=view)
    if glow:
        p['aurora'] = glow
    if placed:
        p['models'] = list(placed)
    if stops is not None:
        p['stops'] = stops
    return p


def lifted(el, pressure, celsius):
    """Apparent elevation after refraction, Saemundsson 1986."""
    if el < -2:
        return el
    return el+1.02/tan(radians(el+10.3/(el+5.11)))/60*pressure/1010*283/(273+celsius)


def raised(body, air):
    """A sky object moved to where refraction shows it, with the flattening of its disk."""
    q, r = dict(body), body['diameter']/2
    top, low = (lifted(body['el']+s*r, *air) for s in (1, -1))
    q['true_el'], q['el'] = body['el'], lifted(body['el'], *air)
    q['squash'] = max(.5, (top-low)/(2*r))
    return q


AZIMUTHS = np.arange(0, 360, 6)


def horizon(levels, start, stop, x=0., y=0.):
    """Highest terrain angle in degrees for each azimuth, between two distances from a spot in m."""
    n = earth.SIZE//2
    out = np.full(len(AZIMUTHS), -90.)
    here = height(levels, x, y)+1.6
    a = np.radians(AZIMUTHS)[:, None]
    for lv in levels:
        half = lv['step']*(n-2)-max(abs(x), abs(y))
        if half <= start:
            continue
        d = np.geomspace(max(half*.1, start), half, 160)
        d = d[d < stop]
        if not len(d):
            continue
        i = np.round((x+d*np.sin(a))/lv['step']).astype(int)+n
        j = np.round((y+d*np.cos(a))/lv['step']).astype(int)+n
        z = lv['z'][j, i]-here-d*d/(2*6371000*BEND)
        out = np.maximum(out, np.degrees(np.arctan2(z, d)).max(1))
    return out


def height(levels, x, y):
    lv = levels[0] if max(abs(x), abs(y)) < 1000 else levels[1]
    n = earth.SIZE//2
    return float(lv['z'][round(y/lv['step'])+n, round(x/lv['step'])+n])


def rate(levels, sun=None, x=0., y=0.):
    """How much each direction shows: distant peaks that no near slope hides, or an open view."""
    near, far = horizon(levels, 15, 1200, x, y), horizon(levels, 1200, 1e9, x, y)

    def spread(v):
        return np.convolve(np.r_[v[-3:], v, v[:3]], np.ones(7)/7, 'valid')
    score = spread(np.clip(far, 0, 15)-1.5*np.maximum(0, near-far))
    if sun:
        # Light from the side or behind shows more than a view into the glare.
        score = score-1.5*np.maximum(0, np.cos(np.radians(AZIMUTHS-sun['az'])))
    return score, np.maximum(0, spread(np.maximum(near, far)))


def choose(levels, sun):
    score, skyline = rate(levels, sun)
    best = int(np.argmax(score))
    return dict(az=float(AZIMUTHS[best]), el=float(min(18, max(1.5, skyline[best]*.45))), hfov=62.)


def viewpoints(lat, east, online=False, most=5):
    """Spots within 900 m with the freest view of distant relief. A few meters decide what a hill hides."""
    levels, _, _ = earth.land(lat, east, online)
    n, lv, found = earth.SIZE//2, levels[1], []
    for r in (0, 50, 110, 190, 290, 410, 560, 730, 900):
        for a in np.radians(np.arange(0, 360, 360/max(1, min(24, r//12)))):
            x, y = r*sin(a), r*cos(a)
            i, j = round(x/lv['step'])+n, round(y/lv['step'])+n
            z = lv['z'][j-1:j+2, i-1:i+2]
            slope = np.hypot(z[1, 2]-z[1, 0], z[2, 1]-z[0, 1])/(2*lv['step'])
            if slope > .45 or lv['cover'][j, i] in (earth.FOREST, earth.WATER, earth.BUILT):
                continue
            score, _ = rate(levels, None, x, y)
            best = int(np.argmax(score))
            found.append((float(score[best])-2*slope, x, y, int(AZIMUTHS[best]), r))
    found.sort(reverse=True)
    out = []
    for score, x, y, az, r in found:
        if all((x-q['x'])**2+(y-q['y'])**2 > 150**2 for q in out):
            la, ea = earth.geodetic(lat, east, np.array([x]), np.array([y]))
            out.append(dict(lat=round(float(la[0]), 5), east=round(float(ea[0]), 5), elevation_m=round(height(levels, x, y)), az=az, away_m=r, score=round(score, 1), x=x, y=y))
        if len(out) == most:
            break
    return out


def forecast(p, online, notes):
    """Weather for the job: measured by default, then the changes the job asks for."""
    w = p.get('weather', 'real')
    calm = dict(cloud_low=0., cloud_mid=0., cloud_high=0., cloud_base_m=None, cloud_water_kg_m2=.05, wind_m_s=3., wind_from=270.,
                temperature_c=15., humidity=.5, pressure_hpa=None, ozone_du=300, snow_depth_m=0., rain_mm_h=0., model_ground_m=0.,
                tall_type=0, low_type=0, tall_leaf_area=3., low_leaf_area=2., source=None)
    if 'world' in p:
        w = p.get('weather', 'clear')
    try:
        real = calm if 'world' in p else weather.at(p['lat'], p['east'], p['utc'], online)
    except weather.Offline:
        raise
    except ValueError as why:
        notes.append(f'no recorded weather, clear sky assumed ({why})')
        real = calm
    if w == 'clear':
        if 'world' not in p:
            notes.append('clouds removed on request')
        return dict(real, cloud_low=0., cloud_mid=0., cloud_high=0., rain_mm_h=0., clouds=[])
    if isinstance(w, str) and w != 'real':
        notes.append(f'weather is the preset {w}, not the recorded weather')
        w = dict(skies.preset(w), rain_mm_h=0., snow_depth_m=skies.preset(w).get('snow_depth_m', 0.))
    elif isinstance(w, dict):
        notes.append('weather changed on request: '+', '.join(sorted(w)))
        if 'clouds' in w:
            w = dict(dict(rain_mm_h=0.), **w)
    if isinstance(w, dict):
        real = dict(real, **w)
    return real


def kinds(w, elevation, lat):
    """Cloud types that fit the record: cover, base, liquid water, rain and stored storm energy."""
    out = []
    water, wet = w['cloud_water_kg_m2'] or .06, w['rain_mm_h']
    low, mid, high = w['cloud_low'], w['cloud_mid'], w['cloud_high']
    if low > .04:
        base = max(w['model_ground_m']+(w['cloud_base_m'] or 1000), elevation+(180 if low > .82 else 700))
        if wet > .3 and (w.get('cape_j_kg') or 0) > 900 and w['temperature_c'] > 8:
            out.append(dict(type='cumulonimbus', base_asl_m=base, cover=min(.3, .3*low)))
        if low > .7 and wet > .3 and mid > .5:
            out.append(dict(type='nimbostratus', base_asl_m=base, cover=low, optical_depth=min(80, max(15, 150*water))))
        elif low > .7:
            out.append(dict(type='stratocumulus', base_asl_m=base, cover=low, optical_depth=min(40, max(6, 150*water))))
        else:  # The more heaps there are, the wider and taller the largest.
            out.append(dict(type='cumulus', base_asl_m=base, cover=low, thickness_m=700+1300*low, cell_m=1300+2600*low))
    if mid > .06:
        base = 3600-600*(abs(lat) > 55)
        if not out and w['cloud_base_m']:  # The lowest cloud in the record is this one.
            base = min(6500, max(base, w['model_ground_m']+w['cloud_base_m']))
        top = 0
        for c in out:
            if c['type'] != 'cumulonimbus':
                top = c['base_asl_m']+c.get('thickness_m', skies.kind(c['type'])['thickness_m'])+500
        base = max(base, elevation+700, top)
        # Optical depth 1.5 x water / (density x 8 micron drops), for the cloudy part of the sky.
        tau = min(25, max(2.5, 190*water/mid)) if not out else 6 if mid < .9 else 12
        out.append(dict(type='altocumulus', base_asl_m=base, cover=mid, optical_depth=tau))
    if high > .06:
        out.append(dict(type='cirrus', base_asl_m=max(7200+4200*cos(radians(lat))**2, elevation+2500), cover=high))
    return out


def atmosphere(w, elevation, lat, notes):
    """Everything in the air: cloud layers, fog, and what falls near the camera."""
    chosen = 'clouds' in w
    clouds = w['clouds'] if chosen else kinds(w, elevation, lat)
    mist = w.get('fog')
    if mist is None and not chosen and w['cloud_low'] > .5 and (w['cloud_base_m'] or 1e4) < 100 and w['humidity'] > .93:
        mist = dict(visibility_m=400, depth_m=80, patchy=.4)
        notes.append('the weather record puts cloud on the ground here, so fog is drawn. Its density and depth are assumed')
    rows, full = skies.layers(clouds, elevation, w['temperature_c'], w['rain_mm_h'] if w['rain_mm_h'] >= .1 else 0.)
    rate = max([c.get('rain_mm_h', 0.) for c in full], default=0.)
    if w['rain_mm_h'] >= .1 and not full:
        notes.append('rain is recorded without cloud and not drawn')
    elif rate and not chosen:
        notes.append(f"{'snow' if w['temperature_c'] < 1 else 'rain'} is drawn at the recorded mean of {w['rain_mm_h']} mm per hour. Where the showers stand is invented")
    return dict(clouds=rows, layers=[{k: v for k, v in c.items() if k != 'rains'} for c in full], fog=skies.fog(mist, elevation), lightning=skies.lightning(w.get('lightning')), drops=[rate, float(w['temperature_c'] < 1)])


def beach_facts(p):
    return ['Breaking waves, foam, wet sand, the color of the sand and the shape of the beach near the water. Only the shore line is measured'] if 'surf' in p else []


def beach(levels, sand):
    """The cover map calls some beaches water. Whatever stands above the sea near it is sand."""
    for lv in levels[:2]:
        wrong = (lv['cover'] == earth.WATER) & (lv['z'] >= .35) & (lv['z'] < 12)
        lv['cover'] = np.where(wrong, 60, lv['cover']).astype(lv['cover'].dtype)
        lv['rgb'] = np.where(wrong[..., None], np.array(sand, 'f'), lv['rgb']).astype(lv['rgb'].dtype)


def dress(levels, flora):
    """Give borrowed land the plants of another world: whatever is green on Earth takes their color, bare rock and soil keep theirs."""
    for lv in levels:
        c = lv['rgb'].astype('f')
        wet = lv['cover'] == earth.WATER
        green = np.clip(((c[..., 1]-c[..., 0])/np.maximum(.01, c[..., 1]+c[..., 0])+.12)/.16, 0, 1)
        green = np.maximum(green, .75*(lv['cover'] == earth.FOREST))[..., None]
        y = (c@np.array([.2126, .7152, .0722], 'f'))[..., None]
        # Rock under thin plants: the red of the pixel without its green.
        rock = .55*y*np.array([1.16, .97, .80], 'f')+.45*c*np.array([1, .86, .9], 'f')
        leaf = np.array(flora['color'], 'f')*(.7+.6*np.clip(y/.08, 0, 1.5))
        lv['rgb'] = np.where(wet[..., None], np.minimum(c, [.006, .018, .028]), rock*(1-green)+leaf*green).astype('f2')


def ground(p, online, notes):
    """Terrain with the color of the season, or of the yearly mean."""
    levels, singles, land = earth.land(p['lat'], p['east'], online)
    passes = None
    if 'surf' in p:
        beach(levels, surf(p['surf'])['surf_sand'])
    if 'world' in p:
        dress(levels, exomoon.load(p['world']['name'])['flora'])
    elif p.get('color', 'season') == 'season':
        try:
            passes = earth.season(levels, p['lat'], p['east'], p['utc'], online)
        except satellite.Offline:
            raise
        except ValueError as why:
            notes.append(f'yearly mean color ({why})')
    if passes and passes['covered'][0] < .5:
        notes.append('clouds or darkness hid most of the ground around this date, so its color is the yearly mean')
    return levels, singles, land, passes


def plan(p, online=False):
    """Everything the renderer needs except the arrays, as plain data."""
    validate(p)
    if 'world' in p:
        return plan_world(p, online)
    notes = []
    request = dict(body=399, lat=p['lat'], east=p['east'], utc=p['utc'], targets=[dict(id=301)])
    g = sky.custom(request, online)
    w = forecast(p, online, notes)
    levels, singles, land, passes = ground(p, online, notes)
    n = earth.SIZE//2
    elevation = float(levels[0]['z'][n, n])
    pressure = w['pressure_hpa'] or 1013.25*exp(-elevation/8400)
    air = (pressure, w['temperature_c'])
    sun, moon = raised(g['sun'], air), raised(g['targets'][0], air)
    shown = dict(g, sun=sun, targets=[moon], planet=None)
    width = p.get('width', 640)
    height = p.get('height', round(width*.8))
    if p.get('compose', {}).get('target') == 'milky-way':
        # The bright middle of the Milky Way.
        x, y, z = stars.GALACTIC[0]@stars.orientation(g, online)[4].T
        cam = dict(az=degrees(atan2(x, y)) % 360, el=degrees(asin(z)), hfov=70.)
        if cam['el'] < 8 or sun['el'] > -12:
            raise ValueError(f"The middle of the Milky Way stands at {cam['el']:.0f} degrees and the Sun at {sun['el']:.0f}. It needs more than 8 and less than -12")
        cam['el'] = min(cam['el'], 32.)
    elif p.get('compose', {}).get('target') in comets.comets():
        if sun['el'] > -6:
            notes.append('the Sun is less than 6 degrees below the horizon, so twilight hides most of the comet')
        cam = lights.aim(g, p['compose']['target'], p['compose'].get('view'), online)
    elif 'compose' in p:
        target = p['compose']['target']
        body = sun if target == 10 else moon
        if body['el'] < -.3:
            raise ValueError(f"The {'Sun' if target == 10 else 'Moon'} is {-body['el']:.0f} degrees below the horizon at this place and minute")
        if p['compose'].get('view') == 'detail':
            cam = dict(az=body['az'], el=body['el'], hfov=body['diameter']/.6*max(1, width/height))
        else:
            field = min(100., max(50., 2.3*body['el']))
            cam = dict(az=body['az'], el=max(2., body['el']*.55), hfov=field)
    else:
        cam = {**(aurora.aim(p['aurora'], p['lat'], p['east'], p.get('seed', 84)) if 'aurora' in p and 'camera' not in p else choose(levels, sun)), **p.get('camera', {})}
    share, _, by = lighting.eclipse(g['sun'], g['targets'])
    if by and sun['el'] > -1:
        if share < .02:
            raise ValueError('A total solar eclipse on Earth needs light from outside the shadow, which is not modeled yet')
        notes.append(f'partial solar eclipse, {share:.0%} of the light left')
    # The Moon as a lamp: a diffuse globe with the opposition surge left out.
    glow = lighting.reflected(moon)*.12*2/3
    sources = []
    for body, power in ((sun, share), (moon, glow)):
        if body['el'] > -19 and (body is sun or sun['el'] < -4) and power > 1e-9:
            sources.append(dict(direction=sky.direction(body['az'], body['el']).tolist(), power=float(power)))
    rh = w['humidity']
    arid = float((levels[2]['cover'] == 60).mean()) > .5 and abs(p['lat']) < 48
    dusty = arid and rh < .4
    dust = w.get('dust_optical_depth')  # Asked for, never part of the record.
    dusty = dusty or bool(dust)
    aod = p.get('aod', dust)
    if aod is None:
        # Clean background air, swollen by humidity, thinner above high ground.
        aod = (.10 if dusty else .10 if abs(p['lat']) < 60 else .05)*min(2.2, max(.8, ((1-min(rh, .95))/.5)**-.35))*exp(-max(0, elevation)/2500)
    near = levels[1]
    sea = float((levels[2]['cover'] == earth.WATER).mean()) > .25
    needle = NEEDLES.get(w['tall_type'], .8 if abs(p['lat']) > 50 else .25)
    cold = abs(p['lat'])+max(0, elevation)/110  # Climbing 110 m chills like one degree toward the pole.
    if abs(p['lat']) > 23:
        needle = max(needle, min(.95, max(0., (cold-46)/14)))
    bare = w['tall_type'] in DECIDUOUS and w['tall_leaf_area'] < 1.4 or (w['tall_type'] in DECIDUOUS and w['temperature_c'] < -4)
    fresh = min(1., max(0., (w['snow_depth_m']-.02)/.10)) if w['temperature_c'] < 4 else 0.
    asked = p.get('weather')
    asked = skies.preset(asked) if isinstance(asked, str) and asked not in ('real', 'clear') else asked
    if passes and passes['covered'][1] > .5 and not passes['other_year'] and not (isinstance(asked, dict) and 'snow_depth_m' in asked):
        fresh = 0.  # The satellite saw whether there was snow.
    # Winter: bare trees, drifts, and a load of snow on the branches while it freezes and the wind is weak.
    white = max(fresh, float(np.clip((passes['snow'][0]-.35)/.25, 0, 1)) if passes and fresh == 0 else 0.)
    if white > 0 and p['lat'] > 35 and w['temperature_c'] < 8:
        bare = True
    burden = white*float(np.clip((1-w['temperature_c'])/6, 0, 1))*float(np.clip(1.25-w['wind_m_s']/12, .3, 1))*.7
    set_ = dict(aod=round(aod, 4), angstrom=.35 if dusty else .7 if sea else 1.3, blue_absorb=.02 if dusty else 0., eye=p.get('eye', 1.6),
                grass_height=p.get('grass_height', .10 if elevation > 2200 or abs(p['lat']) > 62 else .24), grass=p.get('grass', 1.), stones=p.get('stones', 1.),
                roughness=p.get('roughness', 1.), snowfall=p.get('snowfall', round(fresh, 3)), needle=p.get('needle', needle),
                leafless=p.get('leafless', float(bare)), clearing=p.get('clearing', 4.), bare_earth=int(land['bare_earth_product']), massive=p.get('massive', 1. if arid else .35), rills=p.get('rills', 0.), crumble=p.get('crumble', 0.),
                # Desert plants too small for the cover map show up in the leaf area of the climate record.
                scrub=p.get('scrub', float(np.clip(2*(w.get('low_leaf_area') or 0), 0, 1))*min(1, p.get('grass', 1)) if arid else 0.), stone_share=p.get('stone_share', .05*min(1, p.get('stones', 1)) if arid else 0.), fetch=1. if sea else .4)
    set_.update(winter=p.get('winter', round(white, 3)), snow_load=p.get('snow_load', round(burden, 3)), snow_depth=round(max(.25, w['snow_depth_m']), 2), frozen=int(fresh > .5 and w['temperature_c'] < -2))
    if set_['snow_load'] > 0:
        notes.append('how much snow lies on the trees is a guess from temperature and wind')
    here = near['trees'][near['trees'] > 3]
    set_['tree_height'] = p.get('tree_height', float(np.clip(np.median(here), 6, 40)) if len(here) > 400 else 14. if abs(p['lat']) < 60 else 9.)
    wet = atmosphere(w, elevation, p['lat'], notes)
    if float((near['cover'] == earth.BUILT)[n-60:n+61, n-60:n+61].mean()) > .1:
        notes.append('built-up area: houses and roads are not drawn, only the ground color from above')
    if near['cover'][n, n] == earth.WATER:
        notes.append('the camera stands on water')
    if 'aurora' in p:
        polar = aurora.place(aurora.check(p['aurora']), p['lat'], p['east'])
        notes.append('the aurora is a preset, not a record of this night')
        if polar['highest_deg'] < 2:
            notes.append(f"this aurora stays below the {polar['toward']} horizon here. Choose a higher Kp or go toward the pole")
        if sun['el'] > -8:
            notes.append('the sky is too bright for aurora. The Sun should stand more than 8 degrees below the horizon')
    if sun['el'] < -1 and moon['el'] < 0:
        notes.append('no Sun and no Moon: light from twilight, stars and airglow only. City light is missing')
    return dict(landscape=dict(p, width=width, height=height), camera={k: float(v) for k, v in cam.items()}, geometry=shown, weather=w,
                air=wet, sources=sources, settings=set_, elevation_m=round(elevation, 1), pressure_hpa=round(pressure, 1),
                land=land, color=passes, notes=notes)


def plan_world(p, online):
    """The same for a borrowed landscape under the sky of a moon that nobody has seen."""
    notes, asked = [], p['world']
    world = exomoon.load(asked['name'])
    w = forecast(p, online, notes)
    levels, _, land, _ = ground(p, online, notes)
    n = earth.SIZE//2
    elevation = float(levels[0]['z'][n, n])
    pressure = 1013.25*world['air']['pressure_bar']
    seen = exomoon.sky_at(world, asked['lat'], asked['east'], asked['star_el'], asked.get('evening', True), asked.get('turn', 0.))
    # star_el is where the star appears, so its true place is a little lower.
    star = dict(seen['star'], squash=raised(seen['star'], (pressure, w['temperature_c']))['squash'])
    trees = levels[1]['trees'][levels[1]['trees'] > 3]
    set_ = dict(aod=p.get('aod', w.get('dust_optical_depth', .09)), angstrom=1.4, blue_absorb=0., eye=p.get('eye', 1.6), grass=p.get('grass', 1.),
                roughness=p.get('roughness', 1.), snowfall=p.get('snowfall', 0.), clearing=p.get('clearing', 4.), stone_share=p.get('stone_share', .10), massive=p.get('massive', .35), fetch=1., rills=p.get('rills', 1.), crumble=p.get('crumble', 1.5),
                tree_height=p.get('tree_height', float(np.clip(np.median(trees), 5, 14)) if len(trees) > 400 else 9.))
    if 'cloud_seed' in p:
        set_['cloud_seed'] = p['cloud_seed']
    facts = exomoon.facts(world)
    notes.append('invented world. The shape of the land is borrowed from a place on Earth, its plants, sky and weather are not')
    width = p.get('width', 640)
    return dict(landscape=dict(p, width=width, height=p.get('height', round(width*.8))), camera={k: float(v) for k, v in p['camera'].items()},
                geometry=dict(utc='no date', sun=star, targets=[], planet=seen['planet'], others=seen['others']), world=dict(world, facts=facts), weather=w,
                air=atmosphere(w, elevation, p['lat'], notes), sources=[dict(direction=star['middle'], power=facts['light_received_earth']*star['visible'])] if star['el'] > -19 and star['visible'] > 0 else [],
                settings=set_, elevation_m=round(elevation, 1), pressure_hpa=round(pressure, 1), land=land, color=None, notes=notes)


def summary(q):
    g, cam, w = q['geometry'], q['camera'], q['weather']
    if 'world' in q:
        f, s, p = q['world']['facts'], g['sun'], g['planet']
        behind = '' if s['visible'] == 1 else f", {s['visible']:.1%} of it past the edge of the planet"
        return (f"{q['world']['title'].split(',')[0]} | star {s['diameter']:.2f}° wide{behind} at {s['el']:.1f}° az {s['az']:.0f}° | planet {p['diameter']:.1f}° wide at {p['el']:.1f}° az {p['az']:.0f}°, {p['lit']:.0%} lit | "
                f"light {f['light_received_earth']:.2f} of Earth's | day {f['day_days']:.2f} d, year {f['year_days']:.1f} d | orbit {f['orbit_in_hill_radii']:.2f} Hill radii | "
                f"clouds {', '.join(c['type'] for c in q['air']['layers']) or 'none'} | az/el/fov {cam['az']:.1f}/{cam['el']:.1f}/{cam['hfov']:.1f}°")
    lit = g['targets'][0]
    clouds = ', '.join(f"{c['type']} {c['cover']:.0%}" for c in q['air']['layers']) or 'none'
    clouds += ', fog' if q['air']['fog'] else ''
    clouds += f", {'snow' if q['air']['drops'][1] else 'rain'} {q['air']['drops'][0]:.2g} mm/h" if q['air']['drops'][0] else ''
    moon = f"Moon {lit['el']:.1f}°, {lit['lit']:.0%} lit" if lit['el'] > 0 else 'Moon down'
    return (f"{g['utc']} | Sun {g['sun']['el']:.1f}° az {g['sun']['az']:.0f}° | {moon} | ground {q['elevation_m']:g} m, measured ~{q['land']['spacing_m']} m, "
            f"{q['land']['trees_found']} mapped trees | clouds {clouds} | wind {w['wind_m_s']:.0f} m/s, {w['temperature_c']:.0f} °C | "
            f"az/el/fov {cam['az']:.1f}/{cam['el']:.1f}/{cam['hfov']:.1f}°")


def build():
    files = sorted([*SOURCE.glob('*.[ch]pp'), *(ROOT/'engine/weather').glob('*.hpp'), *(ROOT/'engine/rock').glob('*.hpp'), ROOT/'engine/lights.hpp'])
    digest = hashlib.sha256(b''.join(f.read_bytes() for f in files)).hexdigest()[:16]
    work = ROOT/'.build'
    work.mkdir(exist_ok=True)
    exe = work/('earth-'+digest)
    if not exe.exists():
        with tempfile.TemporaryDirectory(dir=work) as d:
            subprocess.run(['g++', '-std=c++20', '-O3', '-march=native', '-fopenmp', str(SOURCE/'main.cpp'), '-o', d+'/earth'], check=True)
            os.replace(d+'/earth', exe)
    return exe


def night(q, online):
    """Stars and the Milky Way as the renderer wants them, when the sky is dark enough."""
    sun, g = q['geometry']['sun'], q['geometry']
    if sun['el'] > -5 and sun.get('visible', 1) > .02:
        return None
    if 'world' in q:
        x, y, z = np.array(sun['axes'])
        a = radians(q['landscape']['world'].get('season', 0))
        # The stars turn once per year against the star of this world.
        g = dict(axes_icrf=np.array([x*cos(a)+y*sin(a), y*cos(a)-x*sin(a), z]).T)
    try:
        return stars.sky(g, online, q['camera'], q['landscape']['width'])
    except ValueError as why:
        q['notes'].append(f'stars left out: {why}')


def draw(q, out, online=False, *, terrain=None):
    """Render a plan to a PNG and return the evidence record."""
    p, g, cam = q['landscape'], q['geometry'], q['camera']
    exe = build()
    levels, singles = ground(p, online, [])[:2] if terrain is None else terrain
    w, h, spp = p['width'], p['height'], p.get('spp', 4)
    fine = w >= 1000
    sun, moon = g['sun'], g['targets'][0] if 'world' not in q and g['targets'] else None
    lines = dict(width=w, height=h, spp=spp, seed=p.get('seed', 84), **cam, **q['settings'], levels=len(levels), n=earth.SIZE,
                 steps=[lv['step'] for lv in levels], spacing=q['land']['spacing_m'], radius=q['land']['radius_m']*BEND,
                 cell=.008 if fine else .014, grid=2305 if fine else 1281, singles=len(singles), mapped=1000 if len(singles) else 0,
                 ozone=q['weather']['ozone_du'], pressure=q['pressure_hpa']/1013.25*exp(max(0, q['elevation_m'])/8400),
                 wind=q['weather']['wind_m_s'], wind_from=q['weather']['wind_from'],
                 sources=[x for s in q['sources'] for x in (*s['direction'], s['power'])], clouds=[x for c in q['air']['clouds'] for x in c], fog=q['air']['fog'], drops=q['air']['drops'], lightning=q['air']['lightning'],
                 sun_dir=sky.direction(sun['az'], sun['el']), sun_up=int(sun['el'] > -1.5), sun_size=radians(sun['diameter']/2), sun_squash=sun['squash'],
                 soil=levels[2]['rgb'].astype('f').mean((0, 1)), airglow=np.array([1., 1.1, .85])*1.6e-9)
    left, top, right, low = crop = [round(c*n) for c, n in zip(p.get('crop', [0, 0, 1, 1]), (w, h, w, h))]
    lines['crop'] = crop
    if 'surf' in p:
        lines.update(surf(p['surf']))
    if moon:
        lines.update(moon=int(moon['el'] > -1), moon_dir=sky.direction(moon['az'], moon['el']), moon_light=moon['solar_enu'], moon_size=radians(moon['diameter']/2),
                     moon_squash=moon['squash'])
    damp = .76 if q['air']['drops'][0] >= .3 and not q['air']['drops'][1] else 1.  # Wet soil and rock are darker.
    with tempfile.TemporaryDirectory() as d:
        folder = Path(d)
        for i, lv in enumerate(levels):
            lv['z'].astype('f').tofile(folder/f'z{i}')
            (lv['rgb'].astype('f')*damp).tofile(folder/f'rgb{i}')
            lv['cover'].astype('u1').tofile(folder/f'cover{i}')
            lv['trees'].astype('u1').tofile(folder/f'trees{i}')
        if 'sections' in q:
            rows=q['sections']
            lines.update(sections=len(rows), origin=q['origin'], interval=q['interval'])
            rows.astype('f').tofile(folder/'sections')
        singles.astype('f').tofile(folder/'singles')
        grown.write(folder, {c['form'] for c in q['air']['layers']})
        rows, placed = models.place(p.get('models', []))
        rows.tofile(folder/'mesh')
        lines['triangles'] = len(rows)
        source = None
        if moon:
            pole = np.array(moon['pole_enu'])
            back = -sky.direction(moon['az'], moon['true_el'])
            meridian = sky.unit(back-pole*(back@pole))
            a = radians(moon['sub_east'])
            chart, source = atlas.disk(atlas.body('moon'), 1024, online)
            chart.astype('f').tofile(folder/'moon')
            lines.update(moon_pole=pole, moon_prime=meridian*cos(a)-np.cross(pole, meridian)*sin(a), moon_w=chart.shape[1], moon_h=chart.shape[0])
        elif 'world' in q:
            chart, source = atlas.disk(atlas.body('jupiter'), 2048, online)
            chart = exomoon.clouds(q['world'], chart)
            chart.tofile(folder/'chart')
            giant, flora = q['world']['planet'], q['world']['flora']
            rows = sorted([(g['planet'], giant['color'], giant['flattening'], 1), *((o, o['color'], 0, 0) for o in g['others'])], key=lambda v: v[0]['distance_km'])
            lines.update(star=q['world']['star']['teff_k'], globes=[x for v, c, f, gas in rows for x in (*v['direction'], *v['pole'], *c, v['radius'], f, gas)],
                         globe_light=sun['direction'], star_power=q['world']['facts']['light_received_earth'], shine=int(sun['el'] < 0),
                         **({'edge_'+k: v for k, v in exomoon.edge(q['world']).items()} if sun['el'] > -2 and radians(g['planet']['from_star']) < g['planet']['radius']+.06 else {}), own_moon=q['world']['moon']['radius_earth']*exomoon.EARTH_KM/g['planet']['distance_km'], chosen=[x for v in p.get('plants', []) for x in (PLANTS[v['type']], v['at'][1]*sin(radians(v['at'][0])), v['at'][1]*cos(radians(v['at'][0])), v['height_m'])],
                         chart_w=chart.shape[1], chart_h=chart.shape[0], flora=1, flora_gloss=flora['gloss'],
                         **{'flora_'+k: flora[k] for k in ('color', 'glow', 'litter')})
        heaven = night(q, online) if terrain is None else None
        dark, seen, polar = sun['el'] < -4, [], None
        asked = [*p.get('comets', []), *([p['compose']['target']] if p.get('compose', {}).get('target') in comets.comets() else [])]
        if terrain is None and 'world' not in q and (dark or asked):
            seen = lights.sky(g, cam, w, h, folder, asked, p.get('seed', 84), online)
        if 'aurora' in p:
            sheet = aurora.check(p['aurora'])
            shine, dome = aurora.paint(sheet, p['lat'], p['east'], cam, w, h, q['elevation_m']/1000, p.get('seed', 84), seconds=p.get('aurora_seconds', 0))
            lights.write(folder/'close', cam, shine, dome=dome)
            polar = dict(sheet, **aurora.place(sheet, p['lat'], p['east']))
            if 'aurora_seconds' in p:
                polar.update(seconds=p['aurora_seconds'], motion='Modeled curtains only. Other sky and terrain are static.')
        if heaven:
            heaven['rows'].tofile(folder/'stars')
            heaven['glow'].tofile(folder/'glow')
            x, y, z = heaven['axes']
            lines.update(stars=len(heaven['rows']), glow_w=heaven['glow'].shape[1], glow_h=heaven['glow'].shape[0], glow_x=x, glow_y=y, glow_z=z)
        text = '\n'.join(k+' '+' '.join(f'{float(x):.9g}' for x in np.ravel(v)) for k, v in lines.items())
        said = subprocess.run([str(exe), d, str(folder/'image')], input=text, text=True, check=True, stdout=subprocess.PIPE).stdout
        stats = {k: v[0] if len(v) == 1 else v for k, *v in ([k, *map(float, v)] for k, *v in map(str.split, said.splitlines()))}
        a = np.fromfile(folder/'image', 'f').reshape(h, w, 3)[top:low, left:right]
    if not np.isfinite(a).all():
        raise ValueError('Non-finite output')
    white = adapt(stats, stats.get('star_tint') if 'world' in q else None) if not p.get('linear') else np.ones(3, 'f')
    a = a*white
    weigh = np.array([.2126, .7152, .0722], 'f')
    shown = polar and np.percentile(shine[top:low, left:right, :3]@weigh, 97) > .2*np.percentile(a@weigh, 97)
    # An aurora sets the exposure alone. The sky around it stays dark.
    exposure = p.get('exposure', None) or (.36/float(np.percentile(a@weigh, 97)) if shown else expose(a, .11 if asked and seen else 0))
    exposure *= 2**p.get('stops', 0)
    if p.get('linear'):
        np.save(out.with_suffix('.npy'), a*exposure)
    info = PngImagePlugin.PngInfo()
    info.add(b'sRGB', b'\x00')
    info.add_text('Description', 'Scientific visualization, not a photograph. See the paired JSON for evidence and assumptions.')
    Image.fromarray(develop(a*exposure, p.get('seed', 84), shade=p.get('shade'), **(dict(keep=.75, strange=True, most=2400. if sun['visible'] == 0 else 25000. if sun['visible'] < .5 else None) if 'world' in q else {}))).save(out, pnginfo=info)
    if terrain is not None:
        return dict(audit=stats, exposure=exposure, camera=cam, settings=q['settings'],
                    lighting=sun, clouds=q['air']['layers'], fictional=True, measured=[], modeled=q['notes'])
    if 'world' in q:
        return dict(audit=stats, exposure=exposure, white_balance=[float(x) for x in white], placed_models=placed, world=q['world'], weather=q['weather'], clouds=q['air']['layers'], fog=q['air']['fog'],
                    settings=q['settings'], camera=cam, geometry=g, land=q['land'], notes=q['notes'],
                    sky_objects=dict(stars=heaven and heaven['report']),
                    sources=[*q['land']['sources'], dict(credit=source['credit']+' Pattern only.'), dict(credit=q['world']['source'])],
                    measured=['Shape of the land, from a real place on Earth that stands in for this moon'],
                    modeled=['The star, planet and moon, from their masses, sizes and orbits', 'Color of the light, from the temperature of the star, and its path through the air',
                             'Plants, stones, clouds, waves and relief finer than the elevation data', *q['world']['assumptions'], *beach_facts(p), 'Camera response'])
    return dict(audit=stats, exposure=exposure, white_balance=[float(x) for x in white], sky_objects=dict(moon_map=source, stars=heaven and heaven['report']), placed_models=placed,
                weather=q['weather'], clouds=q['air']['layers'], fog=q['air']['fog'], comets=seen, aurora=polar,
                settings=q['settings'], camera=cam, geometry=g, land=q['land'], notes=q['notes'], color=q['color'], sources=[*q['land']['sources'], *([dict(credit=q['color']['credit'])] if q['color'] else []), q['weather']['source']],
                measured=['Terrain height down to its stated spacing', 'Ground color per 10 m, from the listed satellite passes or the yearly mean of 2021', 'Land cover per 10 m',
                          'Tree positions and heights within 1 km where the 1 m map has data', 'Cloud amount, wind, temperature, air pressure and ozone per 28 km and hour',
                          'Position, size and phase of Sun and Moon, star positions and brightness'],
                modeled=['Relief finer than the elevation data', 'Shape and place of every cloud, cloud thickness', 'Species and shape of plants, all grass and stones',
                         'Amount of haze, unless the scene sets aod', 'Waves, from wind speed only', *beach_facts(p), 'Camera response'])


def expose(a, show=0):
    """Meter like a camera: middle gray for the frame, but keep the bright parts in range.

    show: for a light in a dark sky, how bright its best parts come out at least. Photographers leave the shutter open for it.
    """
    y = a@np.array([.2126, .7152, .0722], 'f')
    y = np.maximum(y, 1e-12)
    top = float(np.percentile(y, 97))
    gray = float(np.exp(np.log(np.clip(y, top*1e-4, top*2)).mean()))
    # A night picture stays dark, or it would pass for a day.
    key = .012+.198*float(np.clip((np.log10(top)+8.3)/5.3, 0, 1))**1.3
    return max(min(key/gray, 1.7*key/.21/top), show/top)


def adapt(stats, home=None):
    """White balance. A camera, like the eye, takes away part of a strong tint of the light, never all of it.

    home is the color of the star outside the air. Someone who lives there sees noon as nearly white, so most of it goes.
    """
    light = np.maximum(np.array(stats['sky_light'])+np.array(stats['sun_light']), 1e-15)
    if home:
        home = np.array(home)/(np.array(home)@np.array([.2126, .7152, .0722]))
        rest = light/home
        gain = np.maximum(home, .02)**-.20*np.clip(rest/(rest@np.array([.2126, .7152, .0722])), .05, 20)**-.15
        return (gain/(gain@np.array([.2126, .7152, .0722]))).astype('f')
    light = light/(light@np.array([.2126, .7152, .0722]))
    # Lightning is photographed with daylight balance, which leaves the dusk blue.
    gain = light**(-.62 if light[2] > light[0] and not stats.get('flashes_to_ground') else -.25)
    return (gain/(gain@np.array([.2126, .7152, .0722]))).astype('f')


def balance(a, strength=.14):
    """Hold back the sky and open the shade, as a graduated filter or a phone camera does.

    Works on the brightness of large areas only (guided filter), so edges get no halos.
    """
    h, w = a.shape[:2]
    y = np.log(np.maximum(a@np.array([.2126, .7152, .0722], 'f'), 1e-6))
    k = max(1, w//320)
    small = np.asarray(Image.fromarray(y.astype('f')).resize((w//k, h//k), Image.Resampling.BOX))
    r = max(2, small.shape[1]//14)
    mean = earth.box(small, r)
    spread = np.maximum(0, earth.box(small*small, r)-mean*mean)
    slope = spread/(spread+.35)
    offset = earth.box(mean*(1-slope), r)
    slope = earth.box(slope, r)
    up = [np.asarray(Image.fromarray(q).resize((w, h), Image.Resampling.BICUBIC)) for q in (slope, offset)]
    base = np.clip(up[0]*y+up[1], np.log(.004), np.log(6.))
    return a*np.exp(strength*(np.log(.18)-base))[..., None].astype('f')


def develop(a, seed, keep=.65, strange=False, shade=None, most=None, exact=False):
    """Lens glare, film-like tone curve and a trace of sensor noise.

    keep is the share of the curve that works on brightness alone. More of it keeps deep orange from turning yellow.
    strange marks the light of another star. Its narrow reds would leave the range of any screen.
    shade opens the shadows and holds back the sky, from 0 (not at all) to about .6.
    exact keeps the exposure as it is. Otherwise a dull picture is lifted a little.
    """
    a = np.maximum(a, 0)
    if most:  # During an eclipse, what is far too bright for the exposure keeps its hue in the glare.
        a = a*np.minimum(1, most/np.maximum(a.max(2, keepdims=True), 1e-9))
    a = np.minimum(a, max(4000. if strange else 40000., most or 0))
    if strange:  # The color filters of a sensor overlap, so no channel stays empty.
        a = a@np.array([[.95, .04, .02], [.05, .92, .09], [0, .04, .89]], 'f')
    wide = np.zeros_like(a)
    unit = max(1., a.shape[1]/1200) if strange else 1.
    for size, share in ((round(3*unit), .9), (round(10*unit), .5), (round(40*unit), .35)) if strange else ((3, .35), (8, .6), (24, .4)):
        h, w = (max(1, n//size) for n in a.shape[:2])
        small = np.stack([np.asarray(Image.fromarray(np.minimum(a[..., k], max(2500., most or 0)) if strange else a[..., k]).resize((w, h), Image.Resampling.BOX)) for k in range(3)], -1)
        for _ in range(3):
            q = np.pad(small, ((2, 2), (2, 2), (0, 0)), 'edge')
            q = (q[:-4]+4*q[1:-3]+6*q[2:-2]+4*q[3:-1]+q[4:])/16
            small = (q[:, :-4]+4*q[:, 1:-3]+6*q[:, 2:-2]+4*q[:, 3:-1]+q[:, 4:])/16
        wide += share*np.stack([np.asarray(Image.fromarray(small[..., k]).resize(a.shape[1::-1], Image.Resampling.BICUBIC)) for k in range(3)], -1)
    # Cameras render blue sky less violet than exact colorimetry does. Neutral tones stay neutral.
    a = np.maximum(0, a@np.array([[1.05, 0, 0], [0, .87, 0], [-.05, .13, 1]], 'f'))
    a = balance(np.maximum(0, a*.985+wide*(.024 if strange else .015)), shade if shade is not None else .38 if strange else .14)
    y = a@np.array([.2126, .7152, .0722], 'f')
    if np.median(y) > .03 and not exact:
        # A dull day still has something near white. Night stays dark.
        a = a*float(np.clip(1.3/np.percentile(y, 99.5), 1, 1.4))
    c, gray = 1.38, .18
    m = gray**c*(1/gray-1)

    def curve(x):
        x = np.power(x, c)
        return x/(x+m)*1.04
    y = np.maximum(a@np.array([.2126, .7152, .0722], 'f'), 1e-9)[..., None]
    together = a*(curve(y)/y)
    out = np.clip((1-keep)*curve(a)+keep*np.minimum(together, 1.05), 0, 1)
    if strange:  # Far beyond full, every color of a sensor clips, so the disk of a red star burns out to pale.
        out = out+(1-out)*(.62*np.clip(np.log(y/2.5)/np.log(60), 0, 1)**1.3)
    out = np.where(out < .0031308, 12.92*out, 1.055*np.power(out, 1/2.4)-.055)
    out += np.random.default_rng(seed).normal(0, .0035, (*out.shape[:2], 1)).astype('f')
    return np.uint8(np.clip(255*out+.5, 0, 255))


def review(q, meta):
    """Things to look at before delivering."""
    out, s = list(q['notes']), meta['audit']
    if s['nearest_m'] < .5:
        out.append('a plant or stone stands right in front of the lens. Change seed or raise clearing')
    if s['ground_fraction'] > .93:
        out.append('almost no sky. Run scout earth with --at for a freer spot nearby')
    if s['leaf_fraction'] > .7:
        out.append('leaves fill the frame. The camera may stand inside a forest')
    if s['moon_visible'] >= 0 and 'world' not in q and s['moon_visible'] < .5 and q['landscape'].get('compose', {}).get('target') == 301:
        out.append('the Moon is hidden by terrain or trees')
    return out
