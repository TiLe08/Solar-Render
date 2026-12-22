"""Skies of planets around other stars, from the published orbits in library/worlds.

No image of any exoplanet surface exists. Sizes, distances, star color and the positions of
sibling planets follow from the cited fit. Ground, relief and the tidal lock are assumptions
that each world file has to state.
"""
from datetime import datetime
import json
from math import acos, asin, atan2, cos, degrees, exp, pi, radians, sin
from pathlib import Path

import numpy as np

from observations import galaxy

LIBRARY = Path(__file__).resolve().parents[1]/'library/worlds'
AU, SUN_KM, EARTH_KM = 149597870.7, 695700., 6371.


def systems():
    return {p.stem: json.loads(p.read_text(encoding='utf-8')) for p in sorted(LIBRARY.glob('*.json'))}


def find(name):
    """System and planet letter for a name like trappist-1-e, or None."""
    for key, s in systems().items():
        if name.startswith(key+'-') and name[len(key)+1:] in s['planets']:
            return s, name[len(key)+1:]


def star_rgb(teff):
    """Color of a star relative to the Sun at 610, 550 and 465 nm, from Planck's law."""
    planck = lambda t: np.array([1/(exp(.0143877688/(w*t))-1) for w in (610e-9, 550e-9, 465e-9)])
    c = planck(teff)/planck(5772.)
    return (c/c.max()).tolist()


def visual(teff):
    """Visible light per total light of a star, relative to the Sun, for a black body at 550 nm."""
    share = lambda t: 1/(exp(.0143877688/(550e-9*t))-1)/t**4
    return share(teff)/share(5772.)


def compass(s):
    """Galactic directions of the system's own axes: x to the Sun, z the pole of the orbits.

    A transiting planet passes between its star and us, so x is known for real systems. How the
    orbits are turned around that line is not, unless the file gives the pole as galactic
    longitude and latitude.
    """
    eye = galaxy.place(s['place'])
    if 'pole_galactic' in s:
        l, b = map(radians, s['pole_galactic'])
        z = np.array([cos(b)*cos(l), cos(b)*sin(l), sin(b)])
        x = -eye-z*(z@-eye)
    else:
        x = -eye
        x = x/np.linalg.norm(x)
        z = np.array([0, 0, 1.])-x*x[2]
    x, z = x/np.linalg.norm(x), z/np.linalg.norm(z)
    return np.array([x, np.cross(z, x), z])


def geometry(p):
    """Same fields as observations.sky.custom, for a tidally locked planet on a circular orbit."""
    found = find(p['world'])
    if not found:
        raise ValueError(f"No world called {p['world']}. The library has: "
                         + ' '.join(f'{k}-{q}' for k, s in systems().items() for q in s['planets']))
    s, own = found
    planets = s['planets']
    t = (datetime.strptime(p['utc'], '%Y-%m-%dT%H:%MZ')-datetime(1970, 1, 1)).total_seconds()/86400+2440587.5
    def orbit(q):
        a = 2*pi*((t-q['t0_bjd']) % q['period_d'])/q['period_d']
        return q['a_au']*AU*np.array([cos(a), sin(a), 0.])
    here = orbit(planets[own])
    # Body frame: x toward the star at longitude zero, z along the orbit pole.
    x = -here/np.linalg.norm(here)
    frame = np.array([x, np.cross([0, 0, 1.], x), [0, 0, 1.]])
    lat, east = radians(p['lat']), radians(p['east'])
    up = np.array([cos(lat)*cos(east), cos(lat)*sin(east), sin(lat)])
    right = np.array([-sin(east), cos(east), 0.])
    enu = np.array([right, np.cross(up, right), up])@frame
    radius = planets[own]['radius_earth']*EARTH_KM
    eye = here+enu[2]*radius
    def view(at, size):
        v = enu@(at-eye)
        d = np.linalg.norm(v)
        return dict(az=degrees(atan2(v[0], v[1])) % 360, el=degrees(asin(v[2]/d)), diameter=degrees(2*asin(size/d)),
                    distance_km=float(d), au=float(d/AU)), v/d
    sun, _ = view(np.zeros(3), s['star']['radius_sun']*SUN_KM)
    sun['observer_axes_km'] = [radius]*3
    targets = []
    for i, (k, q) in enumerate(planets.items()):
        if k == own:
            continue
        at = orbit(q)
        out, ray = view(at, q['radius_earth']*EARTH_KM)
        light = enu@(-at/np.linalg.norm(at))
        phase = acos(float(np.clip(-ray@light, -1, 1)))
        size = q['radius_earth']*EARTH_KM
        out.update(id=9001+i, name=f"{p['world'][:-len(own)]}{k}", radii_km=[size, size], phase=degrees(phase), lit=(1+cos(phase))/2,
                   pole_enu=(enu@[0, 0, 1.]).tolist(), solar_enu=light.tolist(), sub_east=0.,
                   color=[a*b for a, b in zip(q.get('color', [.25, .23, .21]), star_rgb(s['star']['teff_k']))])
        targets.append(out)
    total = s['star']['radius_sun']**2*(s['star']['teff_k']/5772)**4/sun['au']**2
    sky = {}
    if 'place' in s:
        sky = dict(eye_kpc=galaxy.place(s['place']).tolist(), to_galactic=(enu@compass(s)).tolist(),
                   light_vs_sun=float(total*visual(s['star']['teff_k'])))
    turn = (-2*pi/(planets[own]['period_d']*86400)*enu[:, 2]).tolist()
    return dict(**sky, sky_turn=turn, site=p['world'], station=0, lat=p['lat'], east=p['east'] % 360, radius=radius*1000, utc=p['utc'], body=9000,
                parent=None, observer_m=1.6, vent_xy_m=None, sun=sun, planet=targets[0] if targets else None, targets=targets,
                star_rgb=star_rgb(s['star']['teff_k']), assumptions=s['assumptions'], source=s['source'],
                irradiance_W_m2=1361*total)
