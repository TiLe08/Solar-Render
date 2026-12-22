"""Comets, aurora and plumes as layers of light for one camera, read by engine/lights.hpp.

distant lies behind the planets of a sky, close in front of them. Values use the unit of the
renderers: a white card in full sunlight at the place of the camera has the value 1.
"""
from math import pi, radians, tan
from pathlib import Path

import numpy as np

from observations import comets, ephemeris, stars
from observations.remote import Offline
from observations.sky import direction


def write(path, cam, light, through=None, dome=None):
    h, w = light.shape[:2]
    dome = np.zeros((0, 0, 3), 'f') if dome is None else dome
    vectors = [direction(cam['az'], cam['el']), direction(cam['az']+90, 0), direction(cam['az'], cam['el']+90)]
    with open(path, 'wb') as f:
        np.array([w, h, dome.shape[1], dome.shape[0]], 'i4').tofile(f)
        np.array([*np.ravel(vectors), 2*tan(radians(cam['hfov']/2))/w], 'f').tofile(f)
        np.concatenate([light, np.ones((h, w, 1)) if through is None else through[..., None]], 2).astype('f').tofile(f)
        dome.astype('f').tofile(f)


def eye(g, online=False):
    """Where the camera is, seen from the Sun in au, the turn from ICRF to east, north, up, and the day."""
    e, et, m, pos, local = stars.orientation(g, online)
    return (e.state(g['body'], et)[0]+m.T@pos-e.state(10, et)[0])/ephemeris.AU, local, comets.julian(et)


def find(g, name, online=False):
    """Place and brightness of one comet in the sky of a site."""
    at, local, jd = eye(g, online)
    s = comets.bright(at, jd, (name,))[name]
    v = local@s['direction']
    # The dust tail points away from the Sun.
    w = local@(s['direction']*s['delta']+s['position']/s['r']*.12*s['delta'])
    w /= np.linalg.norm(w)
    def angles(v):
        return float(np.degrees(np.arctan2(v[0], v[1])) % 360), float(np.degrees(np.arcsin(np.clip(v[2], -1, 1))))
    return dict(zip(('az', 'el'), angles(v)), tail=angles(w), magnitude=s['magnitude'], phase_deg=s['phase_deg'], au=s['delta'])


def aim(g, name, view='landscape', online=False):
    """Camera that holds a comet and its tail over the horizon."""
    s = find(g, name, online)
    if s['el'] < 1:
        raise ValueError(f"{comets.comets()[name]['title']} is {-s['el']:.0f} degrees below the horizon at this place and minute")
    if view == 'detail':
        return dict(az=round((s['az']+.35*((s['tail'][0]-s['az']+180) % 360-180)) % 360, 2), el=round(.65*s['el']+.35*s['tail'][1], 2), hfov=18.)
    turn = (s['tail'][0]-s['az']+180) % 360-180
    return dict(az=round((s['az']+.5*float(np.clip(turn, -20, 20))) % 360, 2), el=round(max(6., min(60., .5*(s['el']+max(s['el'], s['tail'][1])))), 2), hfov=round(min(70., max(38., 1.7*s['el'])), 1))


def sky(g, cam, w, h, folder, names=(), seed=1, online=False):
    """Write every comet that belongs to this sky. Returns the record for the evidence file."""
    if 'eye_kpc' in g:
        return []
    try:
        at, local, jd = eye(g, online)
    except Offline:
        # Without the ephemeris file at hand, only a comet that was asked for is worth stopping for.
        if names:
            raise
        return []
    unit = 10**(.4*stars.SUN)*pi*g['sun']['au']**2
    total, out = 0, []
    for k, s in comets.bright(at, jd, names).items():
        v = local@s['direction']
        el = float(np.degrees(np.arcsin(np.clip(v[2], -1, 1))))
        if el < -25 or v@direction(cam['az'], cam['el']) < np.cos(radians(min(170, cam['hfov']*.8+35))):
            continue
        total = total+comet_light(s, at, jd, local, cam, w, h, unit, seed)
        out.append(dict(name=k, title=s['comet']['title'], magnitude=round(s['magnitude'], 2), el=round(el, 2), sun_au=round(s['r'], 4),
                        camera_au=round(s['delta'], 5), orbit=s['comet']['orbit']['credit'], assumptions=s['comet']['assumptions']))
    if out:
        write(Path(folder)/'distant', cam, total)
    return out


def comet_light(s, at, jd, local, cam, w, h, unit, seed):
    from engine import comet
    return comet.paint(s, at, jd, local, cam, w, h, unit, seed)
