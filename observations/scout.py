"""Find when and where a sky object is worth photographing, before rendering anything.

Geometry only, a few milliseconds per epoch. It searches real positions: a target that
never clears the horizon from a site is reported as such, never moved.
"""
from datetime import datetime, timedelta
from math import asin, degrees

import numpy as np

from observations import ephemeris, orbits, shape

FMT = '%Y-%m-%dT%H:%MZ'


def _geometry(e, body, target, utc):
    """Body-fixed directions to the Sun and the target, target radius and lit fraction."""
    et = ephemeris.seconds(utc)
    p, v = e.state(body, et)
    m = e.frame(body, et)
    sun = m@e.apparent(p, v, 10, et)[1]
    t = ephemeris.view(e, p, v, target, et)
    return sun, (m@t['direction'])*t['distance_km'], t['axes_km'][0], t['lit']


def _sites(body, axes, lats, easts, online):
    """Position and vertical at many sites."""
    d = orbits.small().get(body, {})
    if 'shape' in d:
        return shape.sites(d, lats, easts, online)
    a, _, c = axes
    p, q = np.radians(lats), np.radians(easts)
    up = np.stack([np.cos(p)*np.cos(q), np.cos(p)*np.sin(q), np.sin(p)], -1)
    n = a*a/np.sqrt((a*np.cos(p))**2+(c*np.sin(p))**2)
    return up*n[..., None]*[1, 1, (c/a)**2], up


def _look(pos, up, sun, target, size):
    """Sun and target elevation in degrees at many sites, with parallax."""
    ray = target-pos
    d = np.linalg.norm(ray, axis=-1)
    el = np.degrees(np.arcsin(np.clip((ray*up).sum(-1)/d, -1, 1)))
    return np.degrees(np.arcsin(np.clip(up@sun, -1, 1))), el, np.degrees(np.arcsin(np.minimum(1, size/d)))


def search(body, target, start, days=30., lat=None, east=None, sun_el=(8, 55), low=True, steps=240, online=False):
    """Rank epochs, and sites if none is given. Prefers a well lit disk close to the horizon."""
    if (lat is None) != (east is None):
        raise ValueError('Give both latitude and longitude, or neither')
    if not 0 < days <= 40000 or not 2 <= steps <= 5000:
        raise ValueError('Search between 0 and 40000 days with 2 to 5000 steps')
    e = ephemeris.shared(online)
    axes = e.radii(body)
    if lat is None:
        lats, easts = np.meshgrid(np.arange(-80, 81, 5.), np.arange(0, 360, 5.), indexing='ij')
    else:
        lats, easts = np.array([[float(lat)]]), np.array([[float(east) % 360]])
    pos, up = _sites(body, axes, lats, easts, online)
    begin = datetime.strptime(start, '%Y-%m-%dT%H:%MZ')
    found, best_seen = [], -90.
    for i in range(steps):
        utc = (begin+timedelta(days=days*i/(steps-1))).strftime(FMT)
        if i and utc > e.until(body, target):
            break
        sun, at, size, lit = _geometry(e, body, target, utc)
        s, el, half = _look(pos, up, sun, at, size)
        best_seen = max(best_seen, float((el+half).max()))
        # The quick gravity of small bodies is good to a few degrees. Leave room for that.
        margin = (6. if low else 25.)+(9. if 'shape' in orbits.small().get(body, {}) else 0.)
        ideal = np.clip(half+margin, 0, 75)
        good = (s >= sun_el[0]) & (s <= sun_el[1]) & (el > half+1)
        if not good.any():
            continue
        score = np.where(good, lit*2-abs(el-ideal)/40-abs(s-25)/60, -np.inf)
        k = np.unravel_index(score.argmax(), score.shape)
        found.append(dict(score=round(float(score[k]), 3), utc=utc, lat=float(lats[k]), east=float(easts[k]),
                          sun_el=round(float(s[k]), 1), target_el=round(float(el[k]), 1),
                          diameter_deg=round(float(2*half[k]), 3), lit=round(lit, 3)))
    if not found:
        where = 'anywhere on this body' if lat is None else 'from this site'
        raise ValueError(f'No epoch shows the whole disk in daylight {where}. Highest limb reached {best_seen:.1f} degrees')
    return sorted(found, key=lambda r: -r['score'])
