"""Moons of giant planets at other stars, as a place to stand on.

library/exomoons holds one file per system. facts() derives what follows from it, sky_at() says where star,
planet and other moons stand for a place on the moon. The moon is tidally locked: longitude 0 faces the planet.
"""
import json
from math import acos, asin, atan2, cos, degrees, pi, radians, sin

import numpy as np

from engine.bundle import ROOT

FOLDER = ROOT/'library/exomoons'
AU, SUN_KM, JUPITER_KM, EARTH_KM = 149597870.7, 695700., 71492., 6371.
SHAPE = dict(star=dict(mass_sun=(.075, 2), radius_sun=(.08, 5), teff_k=(2300, 9000)),
             planet=dict(mass_jupiter=(.02, 13), radius_jupiter=(.2, 2.5), a_au=(.005, 20), flattening=(0, .2), contrast=(0, 2)),
             moon=dict(mass_earth=(.05, 5), radius_earth=(.3, 2), a_km=(5e4, 5e7)),
             air=dict(pressure_bar=(.2, 5), ozone_du=(0, 1000)), flora=dict(gloss=(0, 1)))
COLORS = dict(planet=('color',), flora=('color', 'glow', 'litter'))


def names():
    return sorted(p.stem for p in FOLDER.glob('*.json'))


def load(name):
    if name not in names():
        raise ValueError(f"Unknown world {name}. Choose from {', '.join(names())}, or add library/exomoons/{name}.json")
    q = json.loads((FOLDER/(name+'.json')).read_text())
    for group, limits in SHAPE.items():
        if set(q.get(group, {})) != {*limits, *COLORS.get(group, ())}:
            raise ValueError(f"{name}: {group} needs exactly {', '.join([*limits, *COLORS.get(group, ())])}")
        for k, (lo, hi) in limits.items():
            if type(q[group][k]) not in (int, float) or not lo <= q[group][k] <= hi:
                raise ValueError(f'{name}: {group} {k} is a number from {lo:g} to {hi:g}')
        for k in COLORS.get(group, ()):
            if len(q[group][k]) != 3 or not all(0 <= v <= 1 for v in q[group][k]):
                raise ValueError(f'{name}: {group} {k} is three numbers from 0 to 1')
    for m in q.get('others', []):
        if set(m) != {'title', 'radius_km', 'a_km', 'longitude', 'color'}:
            raise ValueError(f'{name}: each of the others needs title, radius_km, a_km, longitude and color')
    if not q.get('title') or not q.get('source') or not q.get('assumptions'):
        raise ValueError(f'{name}: fill in title, source and assumptions')
    facts(q)
    return q


def facts(q):
    """What follows from masses and distances. Refuses a moon that its planet could not keep."""
    s, p, m = q['star'], q['planet'], q['moon']
    light = s['radius_sun']**2*(s['teff_k']/5772)**4
    year = 365.25*(p['a_au']**3/s['mass_sun'])**.5
    planet = p['mass_jupiter']/1047.35  # In solar masses.
    hill = p['a_au']*AU*(planet/(3*s['mass_sun']))**(1/3)
    lap = 365.25*((m['a_km']/AU)**3/(planet+m['mass_earth']/332946))**.5
    # Inside this distance tides and gravity would pull a rocky moon apart.
    roche = 2.44*p['radius_jupiter']*JUPITER_KM*(p['mass_jupiter']*1.326/p['radius_jupiter']**3/(m['mass_earth']*5.51/m['radius_earth']**3))**(1/3)
    if not roche < m['a_km'] < .4895*hill:
        raise ValueError(f"No stable orbit: a moon can last from {roche:.0f} to {.4895*hill:.0f} km from this planet, not at {m['a_km']:.0f} km")
    return dict(star_luminosity_sun=light, light_received_earth=light/p['a_au']**2, year_days=year, month_days=lap, day_days=1/(1/lap-1/year),
                hill_radius_km=hill, orbit_in_hill_radii=m['a_km']/hill, star_diameter_deg=degrees(2*asin(s['radius_sun']*SUN_KM/(p['a_au']*AU))),
                planet_diameter_deg=degrees(2*asin(p['radius_jupiter']*JUPITER_KM/m['a_km'])), gravity_earth=m['mass_earth']/m['radius_earth']**2)


def unit(v):
    return np.asarray(v, float)/np.linalg.norm(v)


def sky_at(q, lat, east, star_el, evening=True, turn=0.):
    """Directions as east, north, up when the star stands at an elevation, in the evening or the morning.

    turn rotates the sky about the zenith against the borrowed terrain, in degrees clockwise.
    """
    la, lo = radians(lat), radians(east)
    up = np.array([cos(la)*cos(lo), cos(la)*sin(lo), sin(la)])
    e = np.array([-sin(lo), cos(lo), 0])
    frame = np.array([e, np.cross(up, e), up])
    t = radians(turn)
    frame = np.array([[cos(t), sin(t), 0], [-sin(t), cos(t), 0], [0, 0, 1]])@frame
    # The star circles above the equator, once per day, westward.
    height = sin(radians(star_el))/max(1e-9, cos(la))
    if abs(height) >= 1:
        raise ValueError(f'The star never reaches {star_el:g} degrees at latitude {lat:g}')
    away = lo+(-1 if evening else 1)*acos(height)
    star = np.array([cos(away), sin(away), 0.])
    here = up*q['moon']['radius_earth']*EARTH_KM

    def globe(place, radius):
        v = place-here
        d = np.linalg.norm(v)
        return dict(direction=(frame@(v/d)).tolist(), radius=asin(radius/d), distance_km=float(d), light=(frame@star).tolist(), pole=(frame@[0, 0, 1.]).tolist())
    m = q['moon']['a_km']
    giant = dict(globe(np.array([m, 0, 0.]), q['planet']['radius_jupiter']*JUPITER_KM), flattening=q['planet']['flattening'])
    others = []
    for o in q.get('others', []):
        # Longitude counts around the planet from the moon we stand on.
        a = radians(o['longitude'])
        others.append(dict(globe(np.array([m-o['a_km']*cos(a), -o['a_km']*sin(a), 0]), o['radius_km']), color=o['color'], title=o['title']))
    s = frame@star
    apart = acos(float(np.clip(s@giant['direction'], -1, 1)))
    seen, middle = uncovered(s, radians(facts(q)['star_diameter_deg']/2), giant)

    def point(v):
        return dict(az=degrees(atan2(v[0], v[1])) % 360, el=degrees(asin(v[2])))
    return dict(star=dict(direction=s.tolist(), **point(s), diameter=facts(q)['star_diameter_deg'], visible=seen, middle=middle, axes=[(frame@v).tolist() for v in (star, np.cross([0, 0, 1.], star), [0, 0, 1.])]), planet=dict(giant, **point(giant['direction']), diameter=degrees(2*giant['radius']),
                lit=(1-cos(apart))/2, from_star=degrees(apart)), others=[dict(o, **point(o['direction']), diameter=degrees(2*o['radius'])) for o in others])


def uncovered(star, size, giant, n=400):
    """Share of the light of the star that passes the planet, limb darkening included, and where in the sky it comes from."""
    a = unit(np.cross(star, [0, 0, 1.]))
    b = np.cross(a, star)
    x, y = np.meshgrid(*[(np.arange(n)+.5)/n*2-1]*2)
    r = np.hypot(x, y)
    light = np.where(r < 1, 1-.6*(1-np.sqrt(np.maximum(0, 1-r*r))), 0)
    d = star+size*(x[..., None]*a+y[..., None]*b)
    d /= np.linalg.norm(d, axis=-1, keepdims=True)
    pole, c = np.array(giant['pole']), np.array(giant['direction'])
    # Stretched along its axis the planet is a ball.
    k = 1/(1-giant.get('flattening', 0))-1
    d2, c2 = d+(d@pole)[..., None]*pole*k, c+c@pole*pole*k
    d2 /= np.linalg.norm(d2, axis=-1, keepdims=True)
    along = d2@c2
    free = light*(c2@c2-along*np.maximum(along, 0) > np.sin(giant['radius'])**2)
    share = float(free.sum()/light.sum())
    middle = unit((d*free[..., None]).sum((0, 1))) if share else star
    return share, middle.tolist()


def edge(q):
    """The air above the clouds of the planet: radius and scale height in km, pressure in bar at the cloud tops, haze along the horizon."""
    p = q['planet']
    warmth = max(80., 278.5*facts(q)['light_received_earth']**.25*(1-.35)**.25)
    gravity = 6.674e-11*p['mass_jupiter']*1.898e27/(p['radius_jupiter']*JUPITER_KM*1e3)**2
    return dict(radius=p['radius_jupiter']*JUPITER_KM, scale=1.381e-23*warmth/(2.3*1.661e-27*gravity)/1e3, bar=.5, haze=1.)


def clouds(q, chart):
    """Map of the planet: the pattern of a known giant in the colors and contrast of this one."""
    y = chart@np.array([.2126, .7152, .0722], 'f')
    # Hue differences stay, much weaker.
    hue = chart/np.maximum(y, 1e-3)[..., None]
    hue = 1+.35*(hue/hue.mean((0, 1))-1)
    k = q['planet']['contrast']
    return np.clip(np.array(q['planet']['color'], 'f')*(np.maximum(y, .02)/y.mean())[..., None]**k*hue, 0, .95).astype('f')
