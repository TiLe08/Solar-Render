"""Turn "this body, this spot, this minute, look at that" into a complete scene.

The result is an ordinary scene JSON with every choice written out, so it can be saved,
edited and rendered again. Nothing in the sky is moved: if the target is below the
horizon the planner says so and suggests where or when to go instead.
"""
from datetime import datetime, timedelta, timezone
import json

import numpy as np

from observations import atlas, comets, ephemeris, galaxy, orbits, scout, stars, worlds
from engine import lights, plume, surface
from engine.models import LIBRARY
from observations.sky import custom, table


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


def meeting(name, at, utc, look):
    """A spot and a minute where the star stands low and a sister planet is well placed."""
    system, own = worlds.find(name)
    start = datetime.strptime(utc, '%Y-%m-%dT%H:%MZ') if utc else datetime.now(timezone.utc).replace(second=0, microsecond=0, tzinfo=None)
    span = min(400., 4*max(q['period_d'] for q in system['planets'].values()))
    best = None
    for days in [0.] if utc else np.linspace(0, span, 160):
        when = (start+timedelta(days=float(days))).strftime('%Y-%m-%dT%H:%MZ')
        for lat, east in [at] if at else ((8., 72.), (8., 288.), (35., 65.), (-35., 295.)):
            g = worlds.geometry(dict(world=name, lat=float(lat), east=float(east), utc=when))
            sun = g['sun']
            good = 0.
            for t in g['targets']:
                if look and t['name'] != look:
                    continue
                apart = abs((t['az']-sun['az']+180) % 360-180)
                if t['el'] > 4 and t['lit'] > .12 and (look or 5 < apart < 24 and t['el'] < 32):
                    good = max(good, float(np.log2(1+t['diameter']*20))+t['lit']-(abs(t['el']-20)/15 if look else 0))
            if look and not good:
                continue
            if best is None or good > best[0]:
                best = good, [lat, east], when
    if best is None:
        raise ValueError(f'{look} does not stand in the daylit or night sky here. Leave out --at or --utc to have one chosen')
    return best[1:]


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
    if at and len(at) != 2:
        raise ValueError('Nothing on this world has a name. Use --at LAT EAST. The star stands above longitude 0')
    at = [float(x) for x in at] if at else None
    if not at or not utc:
        sister = look if look and any(look == f'{name[:-len(worlds.find(name)[1])]}{k}' for k in system['planets']) else None
        at, utc = meeting(name, at, utc, sister)
        print(f'Chose --at {at[0]:g} {at[1]:g} --utc {utc}.')
    p = dict(name=name, world=name, lat=float(at[0]), east=float(at[1]), utc=utc, exposure='auto',
             surface={**surface.defaults(system['ground']), **system.get('surface', {})}, **system['ground'])
    if 'place' in system:
        p['stars'] = True
    if lens or not look or look in ('sun', 'star'):
        s = worlds.geometry(p)['sun']
        p['camera'] = dict(zip(('az', 'el', 'hfov'), lens or (s['az'], float(np.clip(s['el']*.6, 4., 60.)), 50.)))
    elif look in galaxy.landmarks():
        g = worlds.geometry(p)
        aim(p, look, g, np.array(g['to_galactic']), g['sun']['el'] > 0)
    else:
        t = next((t for t in worlds.geometry(p)['targets'] if t['name'] == look), None)
        if not t:
            raise ValueError(f'No planet {look} in this system')
        p['compose'] = dict(target=t['id'], view=view)
    if models:
        t = next((t for t in worlds.geometry(p)['targets'] if t['id'] == p['compose']['target']), None) if 'compose' in p else None
        p['models'] = park(models, t['az'] if t else p['camera']['az'], 60. if t else p['camera']['hfov'], bool(t) or not lens)
    return p


def skyline(d, at, online):
    """Terrain horizon every five degrees of azimuth, or None where there is no measured terrain."""
    if 'elevation' not in d and 'shape' not in d:
        return None
    try:
        return atlas.skyline(d, at[0], at[1], online)
    except ValueError as why:
        if 'no data' in str(why):
            return None
        raise


def begin(d):
    """Where a search for a date starts: the time of the mission that mapped a small body, else today."""
    return d.get('visit', datetime.now(timezone.utc).strftime('%Y-%m-%d'))+'T00:00Z'


def daylight(d, at, online, high=25., toward=None):
    """A minute from now on when the Sun stands about 25 degrees high at a site, clear of the terrain. toward: a wanted azimuth."""
    e = ephemeris.shared(online)
    ridge = skyline(d, at, online)
    start = datetime.strptime(begin(d), '%Y-%m-%dT%H:%MZ')
    pos, enu = ephemeris.stand(d['id'], e.radii(d['id']), at[0], at[1], 0., online)
    best = None
    # One turn of the body first, then its seasons, for places near a pole or in a deep valley.
    for span, steps in ((360/abs(e.pck[f"BODY{d['id']}_PM"][1]), 73), (900., 400)):
        for i in range(steps):
            when = (start+timedelta(days=span*i/(steps-1))).strftime('%Y-%m-%dT%H:%MZ')
            if when > e.until(d['id']):
                break
            et = ephemeris.seconds(when)
            v = enu@(e.frame(d['id'], et)@e.apparent(*e.state(d['id'], et), 10, et)[1])
            el = float(np.degrees(np.arcsin(np.clip(v[2], -1, 1))))
            clear = el-max(0., ridge[0][int(np.degrees(np.arctan2(v[0], v[1]))/5+.5) % 72] if ridge else 0.)
            score = abs(el-high)+(0 if clear > min(4, high*.7) else 100-clear)
            if toward is not None:
                score += abs((float(np.degrees(np.arctan2(v[0], v[1])))-toward+180) % 360-180)/6
            if best is None or score < best[0]:
                best = score, when, el
        if best[0] < 17:
            break
    if best[0] > 90:
        raise ValueError(f'The Sun does not reach this site within two years. Give --utc for a night scene, or move')
    return best[1]


def overlook(d, at, sun, online):
    """Camera for a landscape: light from the side, open view, and the most interesting skyline."""
    az = np.arange(0, 360, 5.)
    side = abs((az-sun['az']+180) % 360-180)
    score = -abs(side-105)/45
    tilt = 0.
    ridge = skyline(d, at, online)
    if ridge:
        up, far = ridge
        around = [np.roll(up, k) for k in range(-6, 7)]
        top, low = np.max(around, 0), np.min(around, 0)
        # A few degrees of distant relief help. A wall in front of the lens or a drop at the feet does not.
        score = score+np.clip(top-low, 0, 12)/9-np.clip(top-16, 0, 60)/8-np.clip(-low-12, 0, 60)/12+np.clip(np.log10(np.maximum(far, 1)), 0, 4.5)/5
    i = int(score.argmax())
    if ridge:
        tilt = float(np.clip(np.mean(around, 0)[i]-7, -25, 25))
    return dict(az=float(az[i]), el=round(tilt, 1), hfov=65.)


def park(models, az, hfov, beside=False):
    """Stand models without a position in front of the camera, turned a little toward it."""
    out, nearest = [], 0.
    for i, m in enumerate(models):
        if 'east' not in m:
            info = json.loads((LIBRARY/m['name']/'model.json').read_text(encoding='utf-8')) if (LIBRARY/m['name']/'model.json').exists() else None
            if not info:
                raise ValueError(f"No model called {m['name']}. The library has: {' '.join(sorted(p.parent.name for p in LIBRARY.glob('*/model.json')))}")
            size = max(info['size_m'])
            # Alone it fills two fifths of the frame. Beside a planet it stays to the left.
            distance = size/(2*np.tan(np.radians(hfov/2))*(.3 if beside else .4))+size/2
            nearest = max(nearest, .8*distance)
            distance = max(distance, nearest)
            toward = np.radians(az-(.27*hfov if beside else .08*hfov)+i*.33*hfov)
            m = dict(m, east=round(float(distance*np.sin(toward)), 2), north=round(float(distance*np.cos(toward)), 2), az=round((az+145) % 360, 1))
        out.append(m)
    return out


def local(d, at, online=False):
    """Ground and surface settings of a site. Regions of a body differ from the rest of it."""
    ground, own = dict(d['ground']), dict(d.get('surface', {}))
    for r in regions(d, at, online):
        ground.update(r.get('ground', {}))
        own.update(r.get('surface', {}))
    return ground, own


def regions(d, at, online=False):
    """The special regions of a body that a site lies in."""
    out, a = [], np.radians([at[0], at[1]])
    for r in d.get('regions', []):
        b = np.radians(r['near'][:2])
        away = np.arccos(np.clip(np.sin(a[0])*np.sin(b[0])+np.cos(a[0])*np.cos(b[0])*np.cos(a[1]-b[1]), -1, 1))
        if away*np.mean(ephemeris.shared(online).radii(d['id'])) <= r['near'][2]:
            out.append(r)
    return out


def scene(name, at=None, utc=None, look=None, also=(), view='landscape', lens=None, models=(), online=False, erupting=()):
    if worlds.find(name):
        if erupting:
            raise ValueError('Plumes stand on Io, Enceladus and Triton only')
        return world(name, at, utc, look, view, lens, models)
    d = atlas.body(name)
    if 'ground' not in d:
        raise ValueError(f"{d['name']} has no supported solid surface. Look at it from a moon, or use flyby")
    air = d.get('atmosphere')
    chosen = look is None
    for k in erupting:
        plume.check(k, d['id'])
    if erupting and not look and not lens:
        at = at or plume.spot(erupting[0])
        lens, away, high = plume.view(erupting[0], site(d, at))
        if high < 1:
            raise ValueError(f"{erupting[0]} is below the horizon, {away:.0f} km away. Leave out --at to have a site chosen")
        lens = lens['az'], lens['el'], lens['hfov']
    if chosen and d['parent'] != 10 and not lens and not air:
        look = atlas.bodies()[d['parent']]['key']
    far = look if look in galaxy.landmarks() or look in comets.comets() else None
    if far and (not at or not utc):
        raise ValueError(f'Give --at and --utc to look at {far}')
    target = atlas.body(look) if look and look != 'sun' and not far else None
    if target and target['id'] == d['id']:
        raise ValueError('Look at another body, or leave out --look for a landscape')
    where = site(d, at) if at else None
    if target and not air and (utc is None or where is None):
        start = utc or begin(d)
        # A fixed minute searches the whole surface. An open date searches the next half year.
        try:
            best = suggest(d, target, start, where, online, .0007 if utc else 180.)[0]
            utc, where = utc or best['utc'], where or [best['lat'], best['east']]
        except ValueError:
            if not chosen or where is None:
                raise
            target = None  # Nobody asked for the parent planet, and it never rises here. Show the landscape.
    if where is None and d.get('places'):
        where = next(iter(d['places'].values()))
    if where is None and 'shape' in d:
        where = [10., 90.]
    if where is None:
        raise ValueError('Give --at, or a --look target so that the scout can choose')
    if utc is None:
        # Grains of a plume shine most with the Sun low behind them.
        utc = daylight(d, where, online, 7., lens[0]) if erupting else daylight(d, where, online)
        print(f'No time given. Chose {utc}, when the Sun stands low over this site.')
    ground, own = local(d, where, online)
    p = dict(name=d['key'], body=d['id'], lat=where[0], east=where[1], utc=utc)
    ids = []
    for t in ([target] if target else [])+[atlas.body(a) for a in also]:
        if t['id'] not in ids and t['id'] not in (10, d['id']):
            ids.append(t['id'])
    parent = d['parent']
    if parent != 10 and parent not in ids:
        ids.append(parent)  # Always present, because it can eclipse the Sun or light the night.
    # An asteroid and its moons always belong together. They are close, and any of them can hide the Sun.
    family = orbits.small()
    if d['id'] in family:
        ids += [i for i, b in sorted(family.items()) if i not in (*ids, d['id']) and b['orbit'].get('around') in ({d['id']} | {parent}-{10})]
    p['targets'] = [] if air else [dict(id=i) for i in ids]
    if lens:
        p['camera'] = dict(zip(('az', 'el', 'hfov'), lens))
    elif target and not air:
        p['compose'] = dict(target=target['id'], view=view)
    else:
        p['camera'] = overlook(d, where, table(d['id'], 10, where[0], where[1], 1.6, utc, online) if not air else dict(az=0.), online)
    p.update(ground, exposure='auto', surface={**surface.defaults(ground, bool(air)), **own})
    if erupting:
        p['plumes'] = list(erupting)
    if look in comets.comets():
        p['comets'] = [look]
        if not lens:
            p['camera'] = lights.aim(custom(p, online), look, view, online)
    elif far:
        g = custom(p, online)
        aim(p, far, g, stars.orientation(g, online)[4]@galaxy.GALACTIC.T, g['sun']['el'] > 0)
    if not air:
        p['stars'] = True
    if 'elevation' in d or 'shape' in d:
        p['terrain'] = 'auto'  # Measured where the archive has data, else synthetic with a warning.
    if models:
        if target and not air and not lens:
            az, field = table(d['id'], target['id'], where[0], where[1], 1.6, utc, online)['az'], 60.
        else:
            az, field = p['camera']['az'], p['camera']['hfov']
            if not lens and not far:
                p['camera'].update(el=float(np.clip(p['camera']['el'], -2, 6)), hfov=50.)
                field = 50.
        p['models'] = park(models, az, field, 'compose' in p)
    return p
