"""Flights inside the air of a world without ground: Jupiter, Saturn, Uranus, Neptune, hot Jupiters.

The camera hangs at a height above the level of 1 bar. body.json gives the air and the decks of clouds, engine/weather
draws them, the ephemeris gives the Sun. See guides/flights.md.
"""
import json
import tempfile
from math import asin, atan2, cos, degrees, log, radians, sin
from pathlib import Path

import numpy as np
from PIL import Image

from engine import skies
from observations import atlas

KEYS = {'flight', 'lat', 'east', 'utc', 'height_km', 'camera', 'weather', 'light', 'seed', 'stops', 'width', 'height', 'spp', 'gas', 'haze', 'title', 'quality', 'real_light'}
SPREAD = dict(preview=3, standard=4, final=4)


def world(name):
    """What a flight has to know about a planet: one of ours, or one of another star with a flight in library/worlds."""
    from observations import worlds
    found = worlds.find(str(name))
    if not found:
        return atlas.body(name)
    s, own = found
    q = s['planets'][own]
    if 'flight' not in q:
        raise ValueError(f"{name} has no air to fly in yet. Give planet {own} in library/worlds a flight, see guides/flights.md")
    size = degrees(2*asin(s['star']['radius_sun']*worlds.SUN_KM/(q['a_au']*worlds.AU)))
    return dict(q['flight'], key=name, name=s['title']+' '+own, locked=True, notes=s['assumptions'],
                star=dict(temperature_k=s['star']['teff_k'], diameter_deg=size, distance_au=q['a_au']))


def flies(name):
    """Is this a world to fly in: air to a known depth, but no ground?"""
    try:
        d = world(name)
    except ValueError:
        return False
    return 'deepest_bar' in d.get('air', {}) and 'ground' not in d


def air(d):
    """The gas of a world in the units of the renderer. Heights there count from the deepest level, here from 1 bar."""
    a = d['air']
    return a, a['gas_height_m']*log(a['deepest_bar'])


def height(a, bar):
    """Height above the level of 1 bar in m. One scale height serves for all depths."""
    return -a['gas_height_m']*log(bar)


def starlight(d, far):
    """How bright the light of the star is to the eye at the top of the clouds, relative to sunlight at 1 au."""
    star = d.get('star', {})
    if not star.get('temperature_k'):
        return 1/far**2
    nm = np.arange(400., 701., 10)
    seen = np.exp(-.5*((nm-559)/42)**2)  # The eye by day.
    glow = [float((seen/nm**5/np.expm1(1.4388e7/(nm*k))).sum()) for k in (star['temperature_k'], 5772)]
    return glow[0]/glow[1]*(star['diameter_deg']/.5332)**2


def real_light(light, d, q, k):
    """Exposures that keep the true brightness of a place, and what a light meter would read there.

    camera: the settings for a sunny day on Earth, f/16 and 1/100 s at ISO 100, for every world.
    eye: how bright the place looks once the eye has adapted (Ward 1994), relative to a sunny day on Earth.
    """
    from engine import lighting
    sun = starlight(d, q['sun']['distance_au'] or d.get('distance_au', 1.))
    card = 133000/np.pi*sun  # cd/m2 of a white card in this sunlight, the unit of the picture.
    lum = light@np.array([.2126, .7152, .0722])
    mean = float(np.exp(np.log(np.maximum(lum, 1e-9)).mean())*card)

    def looks(v):
        return v/(1.219+v**.4)**2.5
    share = min(1.15, looks(mean)/looks(8000.))
    return dict(sunlight_lux=float(f'{133000*sun:.3g}'), mean_cd_m2=float(f'{mean:.3g}'), looks_as_bright=round(share, 3),
                camera_gain=float(lighting.FULL_SUN/16**2*sun), eye_gain=float(k*share))


def jets(d, lat, hours):
    """Wind at a latitude from bodies/NAME/winds.json, and how far it slides the clouds past each other in a time.

    Returns the eastward wind in m/s and the shear: 1 if clouds 100 km farther north got 100 km ahead.
    """
    f = atlas.ROOT/'bodies'/d['key']/'winds.json'
    if not f.exists():
        raise ValueError(f"{d['name']} has no table of winds yet. Add bodies/{d['key']}/winds.json like that of Jupiter, or set shear for each sheet")
    at, wind = np.array(json.loads(f.read_text())['winds']).T
    if not at[0]+1 <= lat <= at[-1]-1:
        raise ValueError(f"winds of {d['name']} are known from {at[0]+1:g} to {at[-1]-1:g} degrees")
    step = radians(2)*d['air']['radius_m']  # Over two degrees, as single rows of the table scatter.
    u = np.interp([lat-1, lat, lat+1], at, wind)
    return float(u[1]), float(np.clip((u[2]-u[0])/step*3600*hours, -6, 6))


def decks(d, weather, lat=0.):
    """Clouds of a scene: a list, a preset from library/weather, or the usual ones of this world."""
    a, floor = air(d)
    w = {k: v for k, v in d['weather'].items() if k not in ('lat', 'east', 'height_km')} if weather in (None, 'usual') else {'clouds': []} if weather == 'clear' else skies.preset(weather) if isinstance(weather, str) else weather
    w = dict(w)
    hours, blow = w.pop('jets_h', None), {}
    if hours is not None:
        skies.number(hours, 0, 200, 'jets_h')
        u, shear = jets(d, lat, hours)
        blow = dict(wind_m_s=min(60., abs(u)), wind_from=270. if u >= 0 else 90.)
        w = {**w, **blow, 'clouds': [dict(c, **({'shear': round(shear)} if skies.kind(c['type'])['form'] == 'sheet' and 'shear' not in c else {})) for c in w.get('clouds', [])]}
    skies.check_weather(w)
    out = []
    for c in w.get('clouds', []):
        q = {**{k: v for k, v in skies.kind(c['type']).items() if k in ('base_bar', 'base_m')}, **{k: v for k, v in c.items() if k in ('base_bar', 'base_m')}}
        c = {k: v for k, v in c.items() if k != 'base_bar'}
        c['base_m'] = floor+(height(a, q['base_bar']) if 'base_bar' in q and 'base_m' not in c else q.get('base_m', 0.))
        if not 0 <= c['base_m'] < a['top_m']:
            raise ValueError(f"{c['type']} lies outside the air that is drawn. Its base must be deeper than {a['deepest_bar']} bar at most")
        out.append(c)
    return dict(w, clouds=out)


def sun(d, lat, east, utc, online):
    """Direction east, north, up, and distance in au."""
    if d.get('locked'):  # The star stands still over longitude 0.
        a, b = radians(lat), radians(east)
        return np.array([-sin(b), -sin(a)*cos(b), cos(a)*cos(b)]), d['star']['distance_au']
    from observations import ephemeris
    e, et = ephemeris.shared(online), ephemeris.seconds(utc)
    _, enu = ephemeris.stand(d['id'], e.radii(d['id']), lat, east, 0., online)
    v = enu@(e.frame(d['id'], et)@np.asarray(e.apparent(*e.state(d['id'], et), 10, et)[1]))
    far = np.linalg.norm(np.asarray(e.state(d['id'], et)[0])-np.asarray(e.state(10, et)[0]))/1.495978707e8
    return v/np.linalg.norm(v), float(far)


def resolve(p, online=False):
    from engine import place
    if set(p)-KEYS or 'flight' not in p:
        raise ValueError(f"a flight has {', '.join(sorted(KEYS))}")
    d = world(p['flight'])
    if 'deepest_bar' not in d.get('air', {}):
        raise ValueError(f"{d['name']} has no air to fly in yet. Give its body.json an air with deepest_bar, see guides/flights.md")
    a, floor = air(d)
    q = dict(p, flight=d['key'], lat=float(p.get('lat', d['weather'].get('lat', 10.))), east=float(p.get('east', d['weather'].get('east', 30.))))
    skies.number(q['lat'], -89, 89, 'lat')
    q.setdefault('height_km', d['weather'].get('height_km', 20.))
    skies.number(q['height_km'], -floor/1000+1, (a['top_m']-floor)/1000, 'height_km')
    if 'light' in p:  # A Sun set by hand: height and azimuth.
        el, az = map(radians, p['light'])
        v, far = np.array([sin(az)*cos(el), cos(az)*cos(el), sin(el)]), d.get('star', {}).get('distance_au')
    else:
        if 'utc' not in q and not d.get('locked'):
            q['utc'] = place.daylight(d, (q['lat'], q['east']), online, high=22.)
        v, far = sun(d, q['lat'], q['east'], q.get('utc'), online)
    q['sun'] = dict(el=round(degrees(asin(v[2])), 2), az=round(degrees(atan2(v[0], v[1])) % 360, 2), direction=[float(x) for x in v], distance_au=far)
    q.setdefault('camera', dict(az=round((q['sun']['az']+75) % 360, 1), el=-3., hfov=65.))
    for k, r in dict(az=(-360, 360), el=(-89, 89), hfov=(1, 120)).items():
        skies.number(q['camera'][k], *r, k)
    q['weather'] = decks(d, p.get('weather'), q['lat'])
    if q.get('real_light') and 'lightning' in q['weather']:
        raise ValueError('--real-light needs daylight. A flash is counted over the whole shutter time')
    q.setdefault('seed', 84)
    return q


def rings(d, q, pic, floor):
    """The rings of a planet behind its air, lit by the Sun: brightness of a white card times the share of light they reflect."""
    r = d.get('rings_seen')
    if not r:
        return pic[..., :3]
    fine_px = 3  # Ringlets are finer than a pixel.
    h, w = pic.shape[0]*fine_px, pic.shape[1]*fine_px
    cam, px = q['camera'], 2*np.tan(radians(q['camera']['hfov'])/2)/w
    az, el, lat = radians(cam['az']), radians(cam['el']), radians(q['lat'])
    F, R = np.array([sin(az)*cos(el), cos(az)*cos(el), sin(el)]), np.array([cos(az), -sin(az), 0])
    U = np.cross(R, F)
    x, y = np.meshgrid((np.arange(w)+.5-.5*w)*px, (.5*h-np.arange(h)-.5)*px)
    v = F+x[..., None]*R+y[..., None]*U
    v /= np.linalg.norm(v, axis=2, keepdims=True)
    axis = np.array([0, cos(lat), sin(lat)])  # The pole of the planet as seen from here.
    out = np.cross(np.array([1, 0, 0]), axis)
    out = out if out[2] > 0 else -out
    R0 = d['radius_m']/1000
    eye = np.array([0, 0, R0+q['height_km']])
    s = np.array(q['sun']['direction'])
    with np.errstate(divide='ignore', invalid='ignore'):
        t = -(eye@axis)/(v@axis)
        hit = eye+v*t[..., None]
        far = np.linalg.norm(hit, axis=2)
        edge, tau, bright = (np.array(r[k], float) for k in ('edges_km', 'optical_depth', 'reflects'))
        k = np.clip(np.searchsorted(edge, far)-1, 0, len(tau)-1)
        # Many fine ringlets, invented in place, inside the measured regions.
        rng = np.random.default_rng(5)
        fine = np.interp(far, np.linspace(edge[0], edge[-1], 1800), np.convolve(rng.normal(0, 1, 1800), [.1, .2, .4, .2, .1], 'same'))
        cover = (1-np.exp(-tau[k]*np.exp(.6*fine)/np.maximum(.05, abs(v@axis))))*(t > 0)*(far > edge[0])*(far < edge[-1])
        same = np.sign(s@axis) == np.sign(eye@axis)
        glow = bright[k]*abs(s@axis)**.25*(1 if same else .18)
        toward = hit@s  # In the shadow of the planet?
        dark = (toward < 0) & (np.linalg.norm(hit-toward[..., None]*s, axis=2) < R0)
        L = np.nan_to_num(cover*glow*~dark)
    L = L.reshape(pic.shape[0], fine_px, pic.shape[1], fine_px).mean((1, 3))
    return pic[..., :3]+pic[..., 3:]*L[..., None]*np.array(r['color'])


def draw(q, out, quality='preview', online=False):
    """Render a resolved flight. Returns what the picture holds."""
    from engine.landscape import develop
    d = world(q['flight'])
    a, floor = air(d)
    w, h = q.get('width', 1280), q.get('height', 720)
    d = dict(d, radius_m=a['radius_m'])
    star = d.get('star', {})
    air_weather = q['weather']
    if 'lightning' in air_weather:  # Counted against the light of the star, which is weaker out here.
        flash = air_weather['lightning']
        far = q['sun']['distance_au'] or d.get('distance_au', 1.)
        air_weather = dict(air_weather, lightning=dict(flash, energy_mj=min(1e8, flash.get('energy_mj', 1000.)*far**2)))
    with tempfile.TemporaryDirectory() as t:
        facts = skies.compute(t, {**a, **({'dust_optical_depth': q['haze']} if 'haze' in q else {})}, a['radius_m'], [(q['sun']['direction'], 1.)], q['camera'], w, h, a['abyss'],
                              air_weather, star_k=star.get('temperature_k', 0), eye=floor+1000*q['height_km'], spp=q.get('spp', SPREAD[quality]), seed=q['seed'])
        pic = skies.picture(t).copy()
    light = rings(d, q, pic, floor)
    # The disk of the star, if it is in the frame.
    cam, px = q['camera'], 2*np.tan(radians(q['camera']['hfov'])/2)/w
    az, el = radians(cam['az']), radians(cam['el'])
    F, R = np.array([sin(az)*cos(el), cos(az)*cos(el), sin(el)]), np.array([cos(az), -sin(az), 0])
    s = np.array(q['sun']['direction'])
    size = radians(star.get('diameter_deg', .533/(q['sun']['distance_au'] or 1.)))
    if s@F > .1:
        x, y = .5*w+(s@R)/(s@F)/px, .5*h-(s@np.cross(R, F))/(s@F)/px
        if -50 < x < w+50 and -50 < y < h+50:
            X, Y = np.meshgrid(np.arange(w)+.5, np.arange(h)+.5)
            r = max(.5*size/px, .6)
            disk = np.clip(r+.5-np.hypot(X-x, Y-y), 0, 1)*(.5*size/px/r)**2
            edge = np.sqrt(np.clip(1-(np.hypot(X-x, Y-y)/r)**2, 0, 1))  # Darker and redder toward the limb.
            light = light+pic[..., 3:]*disk[..., None]*min(4/size**2, 3e5)*(1-np.array([.45, .58, .72])*(1-edge[..., None]))
    lum = light@np.array([.2126, .7152, .0722])
    stops = q.get('stops', 0.)
    k = 0.5/max(1e-12, np.percentile(lum, 88), .04*np.percentile(lum, 99.7))*2**stops
    rgb = develop((light*k).astype('f'), q['seed'])
    Image.fromarray(rgb).save(out)
    real = real_light(light, d, q, k/2**stops)
    if q.get('real_light'):
        for name in ('camera', 'eye'):
            Image.fromarray(develop((light*real[name+'_gain']).astype('f'), q['seed'], shade=0. if name == 'camera' else None, exact=True)).save(out.with_name(name+'.png'))
    return dict(real_light=real, sun=q['sun'], exposure=round(float(k), 4), cloud_in_view=facts['cloud_in_view'], pressure_bar=round(float(np.exp(-1000*q['height_km']/a['gas_height_m'])), 3), seed=q['seed'], air=a, layers=facts['layers'])


def summary(q):
    d = world(q['flight'])
    a, _ = air(d)
    bar, c, s = np.exp(-1000*q['height_km']/a['gas_height_m']), q['camera'], q['sun']
    return (f"{d['name']} {q['lat']:g} {q['east']:g} | {q.get('utc', 'Sun set by hand' if 'light' in q else 'the star never moves here')} | {q['height_km']:g} km above 1 bar, {bar:.2g} bar | Sun {s['el']}° az {s['az']}°"
            f" | clouds {', '.join(x['type'] for x in q['weather'].get('clouds', [])) or 'none'} | az/el/fov {c['az']}/{c['el']}/{c['hfov']}°")


def notes(q, meta, report, repeat):
    d = world(q['flight'])
    a = d['air']
    kinds = [skies.kind(c['type']) for c in q['weather'].get('clouds', [])]
    m, real = meta['real_light'], []
    if 'lightning' not in q['weather']:
        real = [f"- Real brightness: the Sun gives {m['sunlight_lux']:g} lux over the clouds, on Earth 133000. The view has {m['mean_cd_m2']:g} cd/m2 on average"]
    if q.get('real_light'):
        real += ['- `camera.png` keeps f/16, 1/100 s and ISO 100, right for a sunny day on Earth', f"- `eye.png` shows how bright it looks to an adapted eye, {m['looks_as_bright']:.0%} of a sunny day on Earth, by the model of Ward (1994). It is an estimate"]
    lines = [f"# {q.get('title') or 'Inside the air of '+d['name']}", '', report['summary'], '', '## Measured', '',
             '- Nothing about the time: the light was set by hand' if 'light' in q else '- Size, color and distance of the star' if d.get('locked') else '- Position of the Sun: JPL ephemerides', f"- Air: {a['source']}",
             *[f"- {k['title']}: {k['source']}" for k in kinds], '', '## Modeled', '', *[f'- {x}' for x in a['assumptions']+d.get('notes', [])],
             *sorted({f'- {x}' for k in kinds for x in k['assumptions']}), '- Shape and place of every cloud. No spacecraft has photographed clouds from inside the air of a giant planet',
             '- Exposure. The picture is exposed for the light at this place, so a faint Sun looks as bright as at home', *real, '', '## Again', '', f'`{repeat}`', '']
    return '\n'.join(lines)
