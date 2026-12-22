"""Turn "this body, this spot, this minute, look at that" into a complete scene.

The result is an ordinary scene JSON with every choice written out, so it can be saved,
edited and rendered again. Nothing in the sky is moved: if the target is below the
horizon the planner says so and suggests where or when to go instead.
"""
from datetime import datetime, timedelta, timezone

import numpy as np

from observations import atlas, galaxy, scout, stars, worlds
from observations.sky import custom


def site(d, at):
    """Latitude and east longitude from a place name or two numbers."""
    if len(at) == 1:
        return atlas.place(d, at[0])
    if len(at) != 2:
        raise ValueError('Use --at LAT EAST, or --at with a named place')
    try:
        return [float(at[0]), float(at[1]) % 360]
    except ValueError:
        raise ValueError('Use --at LAT EAST in degrees, or --at with a named place') from None


def suggest(d, look, utc, at, online, days):
    """Best epoch and site from the geometry search, or None if there is nothing to look for."""
    lat, east = at or (None, None)
    # A chosen site is taken as it is: near a pole the Sun never climbs high.
    sun = (8, 55) if at is None else (.3, 80)
    return scout.search(d['id'], look['id'], utc, days, lat, east, sun, steps=2 if days < .01 else 200, online=online)


def aim(p, look, geometry, matrix, sun_up):
    """Point the camera at a galaxy, a nebula or our Sun, with the horizon in view."""
    ray, distance = galaxy.toward(look, np.array(geometry.get('eye_kpc', np.zeros(3))))
    v = matrix@ray
    el, az = np.degrees(np.arcsin(np.clip(v[2], -1, 1))), np.degrees(np.arctan2(v[0], v[1])) % 360
    if el < 1:
        raise ValueError(f'{look} is {-el:.0f} degrees below the horizon here. '+('Leave out --at to have a spot chosen' if 'world' in p else 'Choose another time or place'))
    if sun_up:
        print(f'{look} is in the sky, but the star is up, so the exposure for the sunlit ground leaves it black. Choose the night side.')
    p['camera'] = dict(az=round(float(az), 2), el=round(float(np.clip(el-14, 4, 80)), 2), hfov=75.)


def dark_spot(p, look):
    """Where on this world a landmark stands well above the horizon of the night side, and how well."""
    best = None
    for lat in range(-75, 76, 15):
        for east in range(0, 360, 15):
            g = worlds.geometry(dict(p, lat=lat, east=east))
            ray, _ = galaxy.toward(look, np.array(g['eye_kpc']))
            el = np.degrees(np.arcsin((np.array(g['to_galactic'])@ray)[2]))
            score = -abs(el-28)-2*max(0, g['sun']['el']+15)
            if el > 5 and g['sun']['el'] < -10 and (best is None or score > best[0]):
                best = score, lat, east
    return best


def world(name, at, utc, look, view, lens, models):
    system, _ = worlds.find(name)
    if look in galaxy.landmarks():
        if 'place' not in system:
            raise ValueError('This world file gives no place, so its sky is unknown')
        if not at:
            # The year of the planet decides whether the star hides it. Without a date, try a whole one.
            period = system['planets'][worlds.find(name)[1]]['period_d']
            days = [utc] if utc else [(datetime.now(timezone.utc)+timedelta(days=period*i/8)).strftime('%Y-%m-%dT%H:%MZ') for i in range(8)]
            spots = [(s, u) for u in days for s in [dark_spot(dict(world=name, utc=u), look)] if s]
            if not spots:
                raise ValueError(f'{look} does not stand in the night sky of this world on this date. Leave out --utc to have one chosen')
            (_, *at), utc = max(spots)
    if not at or len(at) != 2 or not utc:
        raise ValueError('A world scene needs --at LAT EAST and --utc. The star stands above longitude 0')
    p = dict(name=name, world=name, lat=float(at[0]), east=float(at[1]), utc=utc, exposure='auto', **system['ground'])
    if 'place' in system:
        p['stars'] = True
    if lens or not look or look in ('sun', 'star'):
        s = worlds.geometry(p)['sun']
        p['camera'] = dict(zip(('az', 'el', 'hfov'), lens or (s['az'], max(4., s['el']*.6), 50.)))
    elif look in galaxy.landmarks():
        g = worlds.geometry(p)
        aim(p, look, g, np.array(g['to_galactic']), g['sun']['el'] > 0)
    else:
        t = next((t for t in worlds.geometry(p)['targets'] if t['name'] == look), None)
        if not t:
            raise ValueError(f'No planet {look} in this system')
        p['compose'] = dict(target=t['id'], view=view)
    if models:
        p['models'] = list(models)
    return p


def scene(name, at=None, utc=None, look=None, also=(), view='landscape', lens=None, models=(), online=False):
    if worlds.find(name):
        return world(name, at, utc, look, view, lens, models)
    d = atlas.body(name)
    if 'ground' not in d:
        raise ValueError(f"{d['name']} has no supported solid surface. Look at it from a moon, or use flyby")
    air = d.get('atmosphere')
    if look is None and d['parent'] != 10 and not lens and not air:
        look = atlas.bodies()[d['parent']]['key']
    far = look if look in galaxy.landmarks() else None
    if far and (not at or not utc):
        raise ValueError(f'Give --at and --utc to look at {far}')
    target = atlas.body(look) if look and look != 'sun' and not far else None
    if target and target['id'] == d['id']:
        raise ValueError('Look at another body, or leave out --look for a landscape')
    where = site(d, at) if at else None
    if target and not air and (utc is None or where is None):
        start = utc or datetime.now(timezone.utc).strftime('%Y-%m-%dT00:00Z')
        # A fixed minute searches the whole surface. An open date searches the next half year.
        best = suggest(d, target, start, where, online, .005 if utc else 180.)[0]
        utc, where = utc or best['utc'], where or [best['lat'], best['east']]
    if utc is None or where is None:
        raise ValueError('Give --at and --utc, or a --look target so that the scout can choose')
    ground = d['ground']
    p = dict(name=d['key'], body=d['id'], lat=where[0], east=where[1], utc=utc)
    ids = []
    for t in ([target] if target else [])+[atlas.body(a) for a in also]:
        if t['id'] not in ids and t['id'] not in (10, d['id']):
            ids.append(t['id'])
    parent = d['parent']
    if parent != 10 and parent not in ids:
        ids.append(parent)  # Always present, because it can eclipse the Sun or light the night.
    p['targets'] = [] if air else [dict(id=i) for i in ids]
    if lens:
        p['camera'] = dict(zip(('az', 'el', 'hfov'), lens))
    elif target and not air:
        p['compose'] = dict(target=target['id'], view=view)
    else:
        p['camera'] = dict(az=0., el=2., hfov=70.)
    p.update(ground, exposure='auto')
    if far:
        g = custom(p, online)
        aim(p, far, g, stars.orientation(g, online)[4]@galaxy.GALACTIC.T, g['sun']['el'] > 0)
    if not air:
        p['stars'] = True
    if 'elevation' in d or 'shape' in d:
        p['terrain'] = 'auto'  # Measured where the archive has data, else synthetic with a warning.
    if models:
        p['models'] = list(models)
    return p
