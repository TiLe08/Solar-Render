"""Bright comets: where they are, how bright, and which way their dust and gas went.

One file per comet, library/comets/NAME.json, holds the orbit from JPL Horizons and the measured
brightness. python -m observations.comets NAME DESIGNATION DATE fetches an orbit for a new one.
"""
from datetime import datetime
from functools import lru_cache
import json
from math import pi, radians, sqrt
from pathlib import Path
import re
import sys
import urllib.parse
import urllib.request

import numpy as np

from observations.zodiacal import ECLIPTIC

ROOT = Path(__file__).resolve().parents[1]
FOLDER = ROOT/'library/comets'
MU = 2.9591220828559e-4  # GM of the Sun, au^3/day^2.
BRIGHT = 3.5  # Comets up to this total magnitude belong to every night sky.


@lru_cache(1)
def comets():
    return {p.stem: json.loads(p.read_text(encoding='utf-8')) for p in sorted(FOLDER.glob('*.json'))}


def julian(et):
    return 2451545+et/86400


def kepler(orbit, jd):
    """Heliocentric position and velocity in au and au/day, ICRF axes. Good for any eccentricity."""
    q, e = orbit['q_au'], orbit['e']
    t = float(jd)-orbit['perihelion_jd']
    # Universal variable from perihelion (Battin, An Introduction to the Mathematics of Astrodynamics, ch. 4).
    alpha = (1-e)/q
    v0 = sqrt(MU*(1+e)/q)
    x = np.cbrt(6*sqrt(MU)*t) if t else 0.
    for _ in range(200):
        c, s = stumpff(alpha*x*x)
        f = q*x+(1-alpha*q)*x**3*s-sqrt(MU)*t
        r = q+(1-alpha*q)*x*x*c
        step = f/r
        x -= max(-1., min(1., step))
        if abs(step) < 1e-13:
            break
    c, s = stumpff(alpha*x*x)
    r = q+(1-alpha*q)*x*x*c
    along, across = q-x*x*c, (t-x**3*s/sqrt(MU))*v0
    va, vc = -sqrt(MU)*x*(1-alpha*x*x*s)/r, (1-x*x*c/r)*v0
    # x**2*c/q == 1-f of Lagrange, with the start at distance q.
    P, Q = axes(orbit)
    return P*along+Q*across, P*va+Q*vc


def stumpff(z):
    if z > 1e-4:
        r = np.sqrt(z)
        return (1-np.cos(r))/z, (r-np.sin(r))/r**3
    if z < -1e-4:
        r = np.sqrt(-z)
        return (np.cosh(r)-1)/-z, (np.sinh(r)-r)/r**3
    return .5-z/24+z*z/720, 1/6-z/120+z*z/5040


def axes(orbit):
    """Directions to perihelion and along the motion there, ICRF."""
    i, n, w = (radians(orbit[k]) for k in ('inclination_deg', 'node_deg', 'argument_deg'))
    ci, si, cn, sn, cw, sw = np.cos(i), np.sin(i), np.cos(n), np.sin(n), np.cos(w), np.sin(w)
    P = np.array([cn*cw-sn*sw*ci, sn*cw+cn*sw*ci, sw*si])
    Q = np.array([-cn*sw-sn*cw*ci, -sn*sw+cn*cw*ci, cw*si])
    return P@ECLIPTIC, Q@ECLIPTIC


def phase(angle):
    """Brightness of dust by phase angle in radians, 1 at 0. Marcus 2007, compound Henyey-Greenstein, dust to gas 10."""
    c = np.cos(np.asarray(angle, float))
    def raw(c):
        g, b, k = .9, -.6, .95
        return k*((1+g*g)/(1+g*g+2*g*c))**1.5+(1-k)*((1+b*b)/(1+b*b+2*b*c))**1.5
    return raw(c)/raw(1.)


def magnitude(c, r, delta, angle):
    b = c['brightness']
    m = b['H']+5*np.log10(delta)+2.5*b['n']*np.log10(r)
    return float(m-2.5*np.log10(phase(angle))) if b.get('forward', True) else float(m)


def where(c, eye, jd):
    """The comet as seen from a heliocentric position in au: direction, distances, magnitude."""
    at, v = kepler(c['orbit'], jd)
    at, v = kepler(c['orbit'], jd-np.linalg.norm(at-eye)/173.1446)
    to = at-eye
    delta, r = np.linalg.norm(to), np.linalg.norm(at)
    angle = np.arccos(np.clip(to@at/delta/r, -1, 1))
    return dict(position=at, velocity=v, direction=to/delta, delta=float(delta), r=float(r), phase_deg=float(np.degrees(angle)),
                magnitude=magnitude(c, r, delta, angle))


def bright(eye, jd, names=()):
    """Comets that this sky should show: those asked for, and all that are bright on this date."""
    out = {}
    for k, c in comets().items():
        near = abs(jd-c['orbit']['perihelion_jd']) < c['orbit'].get('valid_days', 400)
        if not near:
            if k in names:
                raise ValueError(f"The orbit of {c['title']} holds within {c['orbit'].get('valid_days', 400)} days of {calendar(c['orbit']['perihelion_jd'])}. Choose such a date")
            continue
        s = where(c, eye, jd)
        if k in names or s['magnitude'] < BRIGHT:
            out[k] = dict(s, comet=c)
    return out


def calendar(jd):
    from datetime import timedelta
    return (datetime(2000, 1, 1, 12)+timedelta(days=jd-2451545)).strftime('%Y-%m-%d')


def fetch(designation, date):
    """Osculating orbit near a date from JPL Horizons, as the "orbit" of a comet file."""
    from observations.sky import API
    q = dict(format='text', COMMAND=f"'DES={designation};CAP;NOFRAG'", OBJ_DATA="'NO'", MAKE_EPHEM="'YES'", EPHEM_TYPE="'ELEMENTS'",
             CENTER="'500@10'", START_TIME=f"'{date}'", STOP_TIME=f"'{date} 01:00'", STEP_SIZE="'1h'", OUT_UNITS="'AU-D'", REF_PLANE="'ECLIPTIC'", REF_SYSTEM="'ICRF'")
    with urllib.request.urlopen(API+'?'+urllib.parse.urlencode(q), timeout=60) as f:
        text = f.read().decode()
    if '$$SOE' not in text:
        raise ValueError(text[-600:])
    row = text.split('$$SOE')[1].split('$$EOE')[0]
    v = {k: float(re.search(r'\b'+k+r'\s*=\s*([-+.\dE]+)', row)[1]) for k in ('EC', 'QR', 'IN', 'OM', 'W', 'Tp')}
    return dict(q_au=v['QR'], e=v['EC'], inclination_deg=v['IN'], node_deg=v['OM'], argument_deg=v['W'], perihelion_jd=v['Tp'],
                valid_days=400, credit=f'JPL Horizons, osculating elements of {designation} on {date}')


if __name__ == '__main__':
    if len(sys.argv) != 4:
        sys.exit('Use: python -m observations.comets NAME "C/2020 F3" 2020-07-06, with a date near the perihelion')
    name, designation, date = sys.argv[1:4]
    path = FOLDER/(name+'.json')
    if not re.fullmatch('[a-z0-9]+(-[a-z0-9]+)*', name) or path.exists():
        sys.exit(f'{name} exists already or is not a lower-case name with hyphens')
    path.write_text(json.dumps(dict(
        title=f'Comet {name.title()}, {designation}', words='', orbit=fetch(designation, date),
        brightness=dict(H=6., n=4, forward=False, credit='H and n are chosen by hand'),
        dust=dict(share=.88, beta=[.002, 1.6], days=30, speed_km_s=.35, bands=0), ion=dict(share=.08, length_au=.2, rays=18),
        source=dict(credit='NASA/JPL Horizons', url='https://ssd.jpl.nasa.gov/horizons/'),
        assumptions=['Sizes, speeds and release times of the dust are typical values, not a fit to this comet', 'Rays of the gas tail have random places',
                     'A steady solar wind of 400 km/s']), indent=1)+'\n', encoding='utf-8')
    print(f'Wrote {path.relative_to(ROOT)}. Compare its brightness and tails with photographs, then run: python solar.py check {name}')
