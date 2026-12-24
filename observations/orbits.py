"""Where small bodies are: compact orbit tables fetched once from JPL Horizons and shipped.

No public kernel in reach covers asteroids and comets. A body.json with an `orbit` entry gets a
table of positions and velocities in data/orbits, so that scenes there need no network. Between
two rows a cubic curve through both positions and velocities is exact to a few hundred km for the
slow part of an orbit. Close passes by a planet get rows every 20 minutes.

    python -m observations.orbits bennu
"""
import csv
from functools import lru_cache
import json
from pathlib import Path
import sys
import urllib.parse
import urllib.request

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
FOLDER = ROOT/'data/orbits'
API = 'https://ssd.jpl.nasa.gov/api/horizons.api'


@lru_cache(None)
def small():
    """Bodies that bring their own orbit, by numeric ID."""
    out = {}
    for path in (ROOT/'bodies').glob('*/body.json'):
        d = json.loads(path.read_text(encoding='utf-8'))
        if 'orbit' in d:
            out[d['id']] = dict(d, key=path.parent.name)
    return out


def constants():
    """Size, pole and rotation from the body files, named as in a planetary constants kernel."""
    out = {}
    for i, d in small().items():
        out[f'BODY{i}_RADII'] = d['radii_km']
        for ours, theirs in (('pole_ra', 'POLE_RA'), ('pole_dec', 'POLE_DEC'), ('meridian', 'PM')):
            out[f'BODY{i}_{theirs}'] = [*d['spin'][ours], 0., 0.][:3] if isinstance(d['spin'][ours], list) else [d['spin'][ours], 0., 0.]
    return out


@lru_cache(None)
def table(key):
    path = FOLDER/(key+'.npz')
    if not path.exists():
        raise ValueError(f'No orbit table for {key}. Run python -m observations.orbits {key}')
    with np.load(path, allow_pickle=False) as f:
        return f['t'], f['p'], f['v'].astype(float)


def state(d, et):
    """Position (km) and velocity (km/s) from the solar system barycenter, ICRF."""
    t, p, v = table(d['key'])
    if not t[0] <= et <= t[-1]:
        raise ValueError(f"The orbit table of {d['name']} covers {d['orbit']['from']} to {d['orbit']['to']}")
    i = min(int(np.searchsorted(t, et, 'right'))-1, len(t)-2)
    h = t[i+1]-t[i]
    s = (et-t[i])/h
    a, b = v[i]*h, v[i+1]*h
    step = p[i+1]-p[i]
    c, e = 3*step-2*a-b, a+b-2*step
    return p[i]+s*(a+s*(c+s*e)), (a+s*(2*c+3*s*e))/h


def moon(q, et, pole):
    """Position of a moon from its asteroid (km, ICRF), et in TDB seconds. pole: the axis its orbit swings around.

    `a_km`, `e`, and the angles `i`, `node`, `peri` in degrees on the J2000 equator hold at the moment `peri_jd`,
    when the moon stands at its closest point. `period_d` runs from one closest point to the next, or once around
    the sky if the orbit is a circle. A long asteroid turns the orbit of its moon quickly: `swing_deg_day` is the
    speed for an orbit over the equator, and `node` and `peri` move by the usual share of it.
    """
    i, node, w = np.radians([q['i'], q['node'], q['peri']])
    axis = np.array([np.sin(i)*np.sin(node), -np.sin(i)*np.cos(node), np.cos(i)])
    x = np.array([np.cos(node), np.sin(node), 0.])
    near = x*np.cos(w)+np.cross(axis, x)*np.sin(w)
    days = et/86400+2451545-q['peri_jd']
    e, m = q['e'], 2*np.pi*((days/q['period_d']) % 1)
    u = m+e*np.sin(m)
    for _ in range(30):
        u -= (u-e*np.sin(u)-m)/(1-e*np.cos(u))
    r = q['a_km']*((np.cos(u)-e)*near+np.sqrt(1-e*e)*np.sin(u)*np.cross(axis, near))
    swing, c = np.radians(q.get('swing_deg_day', 0.))*days, axis@pole
    if not swing:
        return r
    def turn(v, k, a):
        return v*np.cos(a)+np.cross(k, v)*np.sin(a)+k*(k@v)*(1-np.cos(a))
    return turn(turn(r, axis, swing*(2-2.5*(1-c*c))), pole, -swing*c)


def doubts(ids, utc):
    """Moons whose place on their orbit is not known at this date, in words for a caption."""
    out = []
    for i in ids:
        d = small().get(i, {})
        known = d.get('orbit', {}).get('known')
        if known and not known[0] <= utc[:10] <= known[1]:
            out.append(f"{d['name']}: orbit measured, but its place on the orbit is only known from {known[0]} to {known[1]}")
    return out


def vectors(command, start, stop, step, center='@0'):
    """Rows of TDB seconds past J2000, position and velocity from Horizons."""
    q = dict(format='json', COMMAND=f"'{command}'", OBJ_DATA='NO', EPHEM_TYPE='VECTORS', CENTER=f"'{center}'", REF_PLANE='FRAME',
             START_TIME=f"'{start}'", STOP_TIME=f"'{stop}'", STEP_SIZE=f"'{step}'", VEC_TABLE='2', CSV_FORMAT='YES')
    with urllib.request.urlopen(API+'?'+urllib.parse.urlencode(q), timeout=120) as f:
        text = json.load(f).get('result', '')
    if '$$SOE' not in text:
        raise ValueError('Horizons has no such orbit: '+text[-400:])
    rows = [[float(x) for x in (r[0], *r[2:8])] for r in csv.reader(text.split('$$SOE')[1].split('$$EOE')[0].strip().splitlines())]
    a = np.array(rows)
    a[:, 0] = (a[:, 0]-2451545)*86400
    return a


def build(key):
    d = json.loads((ROOT/'bodies'/key/'body.json').read_text(encoding='utf-8'))
    o = d['orbit']
    if 'around' in o:
        return print(key, 'follows', o['around'], 'and needs no table')
    parts = [vectors(o['horizons'], o['from'], o['to'], f"{o.get('step_days', 10)}d")]
    for start, stop in o.get('close', []):
        parts.append(vectors(o['horizons'], start, stop, '20m'))
    a = np.concatenate(parts)
    a = a[np.unique(np.round(a[:, 0], 1), return_index=True)[1]]
    FOLDER.mkdir(exist_ok=True)
    np.savez_compressed(FOLDER/(key+'.npz'), t=a[:, 0], p=a[:, 1:4], v=a[:, 4:].astype('f4'))
    # Compare with rows that the table did not see.
    middle = str(int(o['from'][:4])+(int(o['to'][:4])-int(o['from'][:4]))//2)
    table.cache_clear()
    test = vectors(o['horizons'], middle+'-02-03', middle+'-12-09', '37d')
    miss = max(np.linalg.norm(state(dict(d, key=key), r[0])[0]-r[1:4]) for r in test)
    print(f"{key}: {len(a)} rows, {(FOLDER/(key+'.npz')).stat().st_size//1024} KB, largest error in {middle} {miss:.0f} km")


if __name__ == '__main__':
    small.cache_clear()
    for name in sys.argv[1:] or [d['key'] for d in small().values()]:
        build(name)
