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

KEYS = {'light_distance_au', 'flight', 'lat', 'east', 'utc', 'height_km', 'camera', 'weather', 'light', 'seed', 'stops', 'width', 'height', 'spp', 'gas', 'haze', 'title', 'quality', 'real_light'}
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
    return glow[0]/glow[1]*(sin(radians(star['diameter_deg']/2))/sin(radians(.5332/2)))**2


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


def settling(model, pressure_bar):
    """Terminal fall in still gas at the base. SI, sphere drag, no lift or slip."""
    if not all(np.isfinite(v) and (k=='relative_wind_m_s' or v>0) for k,v in model.items()) or not 0<pressure_bar<=100:
        raise ValueError('Check condensate properties and cloud pressure')
    g, diam = model['gravity'], 2.e-6*model['radius_um']
    rho = pressure_bar*1.e5*model['molar_mass']/(8.314462618*model['gas_k'])
    particle, mu = model['grain_density'], model['viscosity']
    if particle<=rho:
        raise ValueError('Check falling grain, gas and depth parameters')
    lo, hi = 0., 1000.
    for _ in range(60):
        v = (lo+hi)*.5
        re = rho*diam*v/mu
        cd = 24/re*(1+.15*re**.687)
        if .75*cd*rho*v*v > (particle-rho)*g*diam:
            hi = v
        else:
            lo = v
    if re >= 800 or hi > 999:
        raise ValueError('Grain leaves the modeled sphere drag range')
    seconds = model['depth_m']/v
    return dict(speed_m_s=v, gas_kg_m3=rho, reynolds=re, fall_s=seconds,
                drift_m=seconds*model['relative_wind_m_s'], depth_m=model['depth_m'],
                optical_depth=model['optical_depth'], base_bar=pressure_bar)


def disk_radiance(camera, direction, size, w, h):
    """Project a spherical stellar cap with linear limb darkening. Size is diameter in radians."""
    az, el = radians(camera['az']), radians(camera['el'])
    f = np.array([sin(az)*cos(el), cos(az)*cos(el), sin(el)])
    right = np.array([cos(az), -sin(az), 0])
    step = 2*np.tan(radians(camera['hfov'])/2)/w
    star = np.asarray(direction)
    half = .5*size
    if star@f < np.cos(np.arctan(.5*step*np.hypot(w,h))+half+step):
        return 0.
    x = (np.arange(w)+.5-w*.5)*step
    y = (h*.5-np.arange(h)[:,None]-.5)*step
    mu = (star@f+(star@right)*x+(star@np.cross(right,f))*y)/np.sqrt(1+x*x+y*y)
    # Approximate pixel integration only at the rim. Use the true angular separation
    # even when the disk center lies outside the field.
    distance = np.arccos(np.clip(mu,-1,1))
    radius = max(half,.62*step)
    inside = np.clip(.5+(radius-distance)/step,0,1)
    limb = np.sqrt(np.clip(1-(np.sin(distance)/np.sin(radius))**2,0,1))
    coeff = np.array([.45,.58,.72])
    return inside[...,None]*(1-coeff*(1-limb[...,None]))/((1-coeff/3)*np.sin(radius)**2)


def resolve(p, online=False):
    if p.get('mist'):
        from engine import mist
        return mist.resolve(p)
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
    if 'light_distance_au' in p:
        if 'light' not in p or d.get('star'):
            raise ValueError('light_distance_au needs a manual Solar System light')
        skies.number(p['light_distance_au'], .01, 1000, 'light_distance_au')
    if 'light' in p:  # A Sun set by hand: height and azimuth.
        el, az = map(radians, p['light'])
        v, far = np.array([sin(az)*cos(el), cos(az)*cos(el), sin(el)]), p.get('light_distance_au', d.get('star', {}).get('distance_au'))
    else:
        if 'utc' not in q and not d.get('locked'):
            q['utc'] = place.daylight(d, (q['lat'], q['east']), online, high=22.)
        v, far = sun(d, q['lat'], q['east'], q.get('utc'), online)
    q['sun'] = dict(el=round(degrees(asin(v[2])), 2), az=round(degrees(atan2(v[0], v[1])) % 360, 2), direction=[float(x) for x in v], distance_au=far)
    q.setdefault('camera', d.get('camera') or dict(az=round((q['sun']['az']+75) % 360, 1), el=-3., hfov=65.))
    for k, r in dict(az=(-360, 360), el=(-89, 89), hfov=(1, 120)).items():
        skies.number(q['camera'][k], *r, k)
    q['weather'] = decks(d, p.get('weather'), q['lat'])
    if q.get('real_light') and 'lightning' in q['weather']:
        raise ValueError('--real-light needs daylight. A flash is counted over the whole shutter time')
    if 'thermal' in d:
        hot, lapse, cold = d['thermal']
        if not (0 < cold <= hot <= 6000 and 0 <= lapse <= hot):
            raise ValueError('Check thermal profile in kelvin per scale height')
    if 'condensate' in d:
        storms = [c for c in q['weather'].get('clouds', []) if skies.kind(c['type'])['form']=='storm']
        if storms:
            if any('at' not in c for c in storms):
                raise ValueError('A grain curtain needs every storm at a known position')
            if len({c['base_m'] for c in storms})!=1:
                raise ValueError('Storms with grain curtains need the same base_bar')
            level = storms[0]['base_m']
            if level < d['condensate']['depth_m']:
                raise ValueError('Grain curtain extends below the modeled atmosphere')
            q['settling'] = settling(d['condensate'], float(np.exp((floor-level)/a['gas_height_m'])))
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
    axis = np.array([0, cos(lat), sin(lat)])  # The pole of the planet as seen from here.
    R0 = d['radius_m']/1000
    eye = np.array([0, 0, R0+q['height_km']])
    s = np.array(q['sun']['direction'])
    # Sample the original subpixel grid in strips. Keep only the final
    # single-channel ring radiance at full resolution.
    edge, tau, bright = (np.array(r[k], float) for k in ('edges_km', 'optical_depth', 'reflects'))
    radii = np.linspace(edge[0], edge[-1], 1800)
    profile = np.convolve(np.random.default_rng(5).normal(0, 1, len(radii)), [.1, .2, .4, .2, .1], 'same')
    same = np.sign(s@axis) == np.sign(eye@axis)
    bright *= abs(s@axis)**.25*(1 if same else .18)
    x = (np.arange(w)+.5-.5*w)*px
    L = np.empty(pic.shape[:2])
    for start in range(0, len(L), 32):
        end = min(start+32, len(L))
        y = (.5*h-np.arange(start*fine_px, end*fine_px)-.5)*px
        v = F+x[:, None]*R+y[:, None, None]*U
        v /= np.linalg.norm(v, axis=2, keepdims=True)
        mu = v@axis
        t = np.divide(-(eye@axis), mu, out=np.zeros_like(mu), where=mu!=0)
        hit = eye+v*t[..., None]
        far = np.linalg.norm(hit, axis=2)
        k = np.clip(np.searchsorted(edge, far)-1, 0, len(tau)-1)
        fine = np.interp(far, radii, profile)
        cover = (1-np.exp(-tau[k]*np.exp(.6*fine)/np.maximum(.05, abs(mu))))*(t > 0)*(far > edge[0])*(far < edge[-1])
        toward = hit@s
        dark = (toward < 0) & (np.linalg.norm(hit-toward[..., None]*s, axis=2) < R0)
        strip = cover*bright[k]*~dark
        L[start:end] = strip.reshape(end-start, fine_px, pic.shape[1], fine_px).mean((1, 3))
    return pic[..., :3]+pic[..., 3:]*L[..., None]*np.array(r['color'])


def draw(q, out, quality='preview', online=False):
    """Render a resolved flight. Returns what the picture holds."""
    if q.get('mist'):
        from engine import mist
        return mist.draw(q, out, quality)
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
    size = radians(star.get('diameter_deg', .533/(q['sun']['distance_au'] or 1.)))
    drop = q.get('settling')
    fall = [drop[k] for k in ('depth_m','drift_m','optical_depth')] if drop else None
    with tempfile.TemporaryDirectory() as t:
        facts = skies.compute(t, {**a, **({'dust_optical_depth': q['haze']} if 'haze' in q else {})}, a['radius_m'], [(q['sun']['direction'], 1.)], q['camera'], w, h, a['abyss'],
                              air_weather, stellar_disk=size, thermal=d.get('thermal'), fall=fall, star_k=star.get('temperature_k', 0), eye=floor+1000*q['height_km'], spp=q.get('spp', SPREAD[quality]), seed=q['seed'])
        pic = skies.picture(t).copy()
    light = rings(d, q, pic, floor)
    # The disk of the star, if it is in the frame.
    light = light+pic[..., 3:]*disk_radiance(q['camera'],q['sun']['direction'],size,w,h)
    if not np.all(np.isfinite(light)):
        raise ValueError('Nonfinite radiance in the flight')
    lum = light@np.array([.2126, .7152, .0722])
    stops = q.get('stops', 0.)
    k = 0.5/max(1e-12, np.percentile(lum, 88), .04*np.percentile(lum, 99.7))*2**stops
    rgb = develop((light*k).astype('f'), q['seed'])
    Image.fromarray(rgb).save(out)
    real = real_light(light, d, q, k/2**stops)
    if q.get('real_light'):
        for name in ('camera', 'eye'):
            Image.fromarray(develop((light*real[name+'_gain']).astype('f'), q['seed'], shade=0. if name == 'camera' else None, exact=True)).save(out.with_name(name+'.png'))
    return dict(real_light=real, stellar_diameter_deg=degrees(size), thermal_profile=d.get('thermal'),
                settling=drop, stellar_source=star, sun=q['sun'], exposure=round(float(k), 4), cloud_in_view=facts['cloud_in_view'], pressure_bar=round(float(np.exp(-1000*q['height_km']/a['gas_height_m'])), 3), seed=q['seed'], air=a, layers=facts['layers'])


def summary(q):
    if q.get('mist'):
        from engine import mist
        return mist.summary(q)
    d = world(q['flight'])
    a, _ = air(d)
    bar, c, s = np.exp(-1000*q['height_km']/a['gas_height_m']), q['camera'], q['sun']
    return (f"{d['name']} {q['lat']:g} {q['east']:g} | {q.get('utc', 'Sun set by hand' if 'light' in q else 'the star never moves here')} | {q['height_km']:g} km above 1 bar, {bar:.2g} bar | Star {s['el']}° az {s['az']}°"
            f" | clouds {', '.join(x['type'] for x in q['weather'].get('clouds', [])) or 'none'} | az/el/fov {c['az']}/{c['el']}/{c['hfov']}°")


def notes(q, meta, report, repeat):
    if q.get('mist'):
        from engine import mist
        return mist.notes(q, meta, report, repeat)
    d = world(q['flight'])
    a = d['air']
    kinds = [skies.kind(c['type']) for c in q['weather'].get('clouds', [])]
    m, real = meta['real_light'], []
    if 'lightning' not in q['weather']:
        real = [f"- Estimated starlight is {m['sunlight_lux']:g} lux over the clouds (Earth reference 133000). The view has {m['mean_cd_m2']:g} cd/m2 on average"]
    if q.get('real_light'):
        real += ['- `camera.png` keeps f/16, 1/100 s and ISO 100, right for a sunny day on Earth', f"- `eye.png` shows how bright it looks to an adapted eye, {m['looks_as_bright']:.0%} of a sunny day on Earth, by the model of Ward (1994). It is an estimate"]
    lines = [f"# {q.get('title') or 'Inside the air of '+d['name']}", '', report['summary'], '', '## Geometry and sources', '',
             f"- Chosen lighting with no assigned date. Solar distance {q['sun']['distance_au'] or 1.} au." if 'light' in q else f"- Stellar diameter {meta['stellar_diameter_deg']:.2f}° from the adopted orbit and radius"  if d.get('locked') else '- Position of the Sun: JPL ephemerides', f"- Air: {a['source']}",
             *[f"- {k['title']}: {k['source']}" for k in kinds], '', '## Modeled', '', *[f'- {x}' for x in a['assumptions']+d.get('notes', [])],
             *sorted({f'- {x}' for k in kinds for x in k['assumptions']}), '- Shape and place of every cloud. No spacecraft has photographed clouds from inside the air of a giant planet',
             '- Exposure. The picture is exposed for the light at this place, so a faint Sun looks as bright as at home', *real, '', '## Again', '', f'`{repeat}`', '']
    if q.get('settling'):
        grain=q['settling']
        lines[lines.index('## Again'):lines.index('## Again')] = [
            f"At the assumed cloud base a spherical grain settles at {grain['speed_m_s']:.1f} m/s with Reynolds number {grain['reynolds']:.1f}. The curtain drifts {grain['drift_m']/1000:.1f} km relative to its source.",
            'The grain size, chromium tint, storm and rain are hypothetical. No ruby rainfall has been detected.', '']
    return '\n'.join(lines)
