"""A camera that floats in space beside an asteroid, with all its moons at their true places.

    python solar.py hover kleopatra --utc 2008-09-20T06:00Z --tilt 60 --turn 40
    python solar.py hover kleopatra --beside cleoselene
    python solar.py hover psyche --at -30 60 --altitude 190 --lens 270 -50 45

Sun, shapes, spins and orbits come from the body files. Only the place of the camera is chosen.
"""
from datetime import datetime, timedelta
import hashlib
import json
import os
from math import atan, cos, degrees, radians, sin, tan
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from PIL import Image, ImageDraw, ImageFont, PngImagePlugin

from engine import imaging, rubble
from observations import atlas, ephemeris, orbits, relief, shape

ROOT = Path(__file__).resolve().parents[1]
KEYS = {'hover', 'utc', 'tilt', 'turn', 'zoom', 'beside', 'side', 'share', 'width', 'height', 'spp', 'stops', 'seed', 'hfov', 'away_km', 'at', 'altitude_km', 'lens', 'roll', 'what_if', 'stretch'}
FMT = '%Y-%m-%dT%H:%MZ'


def family(d):
    """An asteroid and its moons, or a moon with its asteroid and sisters. The one asked for comes first."""
    small = orbits.small()
    root = d['orbit'].get('around', d['id'])
    return [d]+[b for i, b in sorted(small.items()) if i != d['id'] and (i == root or b['orbit'].get('around') == root)]


def body(name):
    d = atlas.body(name)
    d = orbits.small().get(d['id'])
    if not d or 'shape' not in d:
        names = ' '.join(b['key'] for b in orbits.small().values() if 'shape' in b)
        raise ValueError(f'hover needs a small body with a shape model: {names}. For planets and large moons use flyby')
    return d


def variant(d, name):
    """The body as it would be if `what_if` NAME of its file were true. Always labeled in the picture."""
    known = d.get('what_if', {})
    if name not in known:
        raise ValueError(f"{d['name']} has no what-if called {name}. Known: "+(' '.join(known) or 'none'))
    w = known[name]
    s = dict(d['shape'], relief={**d['shape']['relief'], **w.get('relief', {})}, **{k: w[k] for k in ('metal', 'compounds') if k in w})
    if 'dust' in w:  # What lies between the compounds, so that all of them together keep the measured color.
        d = dict(d, disk=dict(d['disk'], color=w['dust']))
    return dict(d, shape=s, assumptions=w['assumptions'], speculation=w)


def places(e, bodies, et):
    """Centers in km from the first body, rows of the body axes in ICRF, and the direction of the Sun."""
    home = e.state(bodies[0]['id'], et)[0]
    at = [e.state(b['id'], et)[0]-home for b in bodies]
    sun = e.apparent(home, e.state(bodies[0]['id'], et)[1], 10, et)[0]
    return at, [e.frame(b['id'], et) for b in bodies], sun


def reach(b, online):
    """Half length and mean radius of a body in km."""
    v, _, _ = shape.coarse(b, online)
    far = np.linalg.norm(v, axis=1)
    return float(far.max()), float(far.mean())


def above(axis, line, sun):
    """Up in the picture along a line of sight: the pole on the side the light comes from. Craters lit from below look like domes."""
    up = axis-line*(axis@line)
    return up if up@sun >= 0 else -up


def beside(p, bodies, at, axes, sun, online):
    """Camera beyond a moon, looking past it at the body it circles."""
    k = next((i for i, b in enumerate(bodies) if b['key'] == p['beside']), 0)
    if not k:
        raise ValueError(f"beside takes a moon of {bodies[0]['name']}: "+(' '.join(b['key'] for b in bodies[1:]) or 'it has none'))
    line = at[k]/np.linalg.norm(at[k])
    up = above(axes[0][2], line, sun)
    right = np.cross(up, line)
    right /= np.linalg.norm(right)
    up = np.cross(line, right)
    size, _ = reach(bodies[k], online)
    long, far = reach(bodies[0], online)[0], np.linalg.norm(at[k])
    # The asteroid fills 60 percent of the width left of the middle, the moon stands clear of it.
    wide = tan(radians(p['hfov']/2)) if 'hfov' in p else min(.6, long/far/.6)
    away = size/(p.get('share', .2)*wide)
    side = p.get('side', 1. if sun@right > 0 else -1.)  # The moon stands on the side the light comes from.
    eye = at[k]+line*away+(up*.24-right*side*.98)*wide*away
    look = -eye/np.linalg.norm(eye)+(right*side*.30-up*.06)*wide
    return eye, look/np.linalg.norm(look), degrees(2*atan(wide))


def around(p, bodies, axes, sun, online):
    """Camera at a tilt and turn around the first body. Left out, the Sun stands to the side of the camera."""
    m = axes[0]
    if 'turn' in p or 'tilt' in p:
        a, b = radians(p.get('tilt', 70.)), radians(p.get('turn', 0.))
        ray = np.array([sin(a)*cos(b), sin(a)*sin(b), cos(a)])@m
    else:
        # Of all directions 50 degrees from the Sun, the one that shows most lit ground and a long outline.
        s = sun/np.linalg.norm(sun)
        x = np.cross(s, m[2])
        x /= np.linalg.norm(x)
        y = np.cross(s, x)
        v, t, _ = shape.coarse(bodies[0], online)
        v = v@m
        n = np.cross(v[t[:, 1]]-v[t[:, 0]], v[t[:, 2]]-v[t[:, 0]])
        n = n[n@s > 0]
        rays = [s*cos(.87)+(x*cos(w)+y*sin(w))*sin(.87) for w in np.linspace(0, 2*np.pi, 73)[:-1]]
        ray = max(rays, key=lambda r: np.maximum(n@r, 0).sum()*np.linalg.norm(v-np.outer(v@r, r), axis=1).max())
    size, _ = reach(bodies[0], online)
    hfov = p.get('hfov', 24.)
    # It fills 80 percent of the width, or of the height if it is round.
    up = above(m[2], -ray, sun)
    if np.linalg.norm(up) < 1e-3:
        up = m[0]
    up = up/np.linalg.norm(up)
    v = shape.coarse(bodies[0], online)[0]@m
    side = np.cross(ray, up)
    c, w = cos(radians(p.get('roll', 0.))), sin(radians(p.get('roll', 0.)))
    side, up = side*c+up*w, up*c-side*w
    fill = max(abs(v@side).max(), abs(v@up).max()*p.get('width', 960)/p.get('height', 600))
    away = p.get('away_km', fill/(.80*tan(radians(hfov/2)))/p.get('zoom', 1.))
    if away < 1.05*size:
        raise ValueError(f"The camera would be inside the space the body turns through. Stay beyond {1.05*size:.4g} km")
    return ray*away, -ray, hfov


def low(p, d, axes, online):
    """Camera above a place on the body, as from a low orbit. `lens` is azimuth, elevation and field in degrees."""
    if len(p['at']) != 2 or 'altitude_km' not in p:
        raise ValueError('A low camera needs at: [LAT, EAST] and altitude_km')
    a, b = np.radians(p['at'])
    out = np.array([cos(a)*cos(b), cos(a)*sin(b), sin(a)])
    v, t, _ = shape.coarse(d, online)
    if p['altitude_km'] < .02*reach(d, online)[1]:
        raise ValueError('That is closer than this camera can draw. Stand on the ground instead: python solar.py '+d['key']+' --at LAT EAST')
    eye = out*(shape.surface_radius(v, t, out)+p['altitude_km'])
    east = np.array([-sin(b), cos(b), 0])
    az, el, hfov = p.get('lens', (0., -45., 45.))
    az, el = radians(az), radians(el)
    level = np.cross(out, east)*cos(az)+east*sin(az)
    return eye@axes[0], (level*cos(el)+out*sin(el))@axes[0], hfov, (out*cos(el)-level*sin(el))@axes[0]


def resolve(p, online=False):
    if set(p)-KEYS:
        raise ValueError(f'Unknown hover settings {sorted(set(p)-KEYS)}. Known: '+' '.join(sorted(KEYS)))
    if not 1 <= p.get('stretch', 1) <= 10:
        raise ValueError('stretch makes colors 1 to 10 times stronger')
    d = body(p['hover'])
    if 'what_if' in p:
        variant(d, p['what_if'])
    bodies = family(d)
    e = ephemeris.shared(online)
    if 'utc' not in p:
        start = datetime.strptime(d.get('visit', '2027-01-01'), '%Y-%m-%d')
        best = None
        # Within ten days: light from the side, for the asteroid and for the moon in front.
        for i in range(480 if 'beside' in p else 1):
            when = (start+timedelta(minutes=30*i)).strftime(FMT)
            at, axes, sun = places(e, bodies, ephemeris.seconds(when))
            score = 0.
            if 'beside' in p:
                eye, look, _ = beside(p, bodies, at, axes, sun, online)
                s, back = sun/np.linalg.norm(sun), -look
                long = axes[0][0]
                score = -abs(degrees(np.arccos(np.clip(s@back, -1, 1)))-58)/30+np.linalg.norm(np.cross(long, back))
            if best is None or score > best[0]:
                best = score, when
        p = dict(p, utc=best[1])
    et = ephemeris.seconds(p['utc'])
    at, axes, sun = places(e, bodies, et)
    if 'at' in p:
        if {'beside', 'tilt', 'turn', 'zoom', 'away_km', 'hfov'} & set(p):
            raise ValueError('With at, use only altitude_km and lens to place the camera')
        eye, look, hfov, up = low(p, d, axes, online)
    else:
        eye, look, hfov = beside(p, bodies, at, axes, sun, online) if 'beside' in p else around(p, bodies, axes, sun, online)
        up = above(axes[0][2], look, sun)
    right = np.cross(look, up)
    if np.linalg.norm(right) < 1e-3:
        right = np.cross(look, axes[0][0])
    right /= np.linalg.norm(right)
    up = np.cross(right, look)
    if 'roll' in p:  # Turns the picture to the left, as if the camera were tipped to the right.
        c, s = cos(radians(p['roll'])), sin(radians(p['roll']))
        right, up = right*c-up*s, up*c+right*s
    width, height = p.get('width', 960), p.get('height', 600)
    scale = 2*tan(radians(hfov/2))/width
    s, rows = sun/np.linalg.norm(sun), []
    for b, c in zip(bodies, at):
        v = c-eye
        far, z = float(np.linalg.norm(v)), float(v@look)
        size, mean = reach(b, online)
        if far < size and ('at' not in p or rows):  # A low camera was already put above the ground.
            raise ValueError(f"The camera would stand inside {b['name']}")
        x, y = (.5*width+v@right/z/scale, .5*height-v@up/z/scale) if z > 0 else (None, None)
        wide = size/far/scale
        rows.append(dict(id=b['id'], key=b['key'], name=b['name'], distance_km=round(far, 2), phase_deg=round(degrees(np.arccos(np.clip(-v/far@s, -1, 1))), 1),
                         center_px=None if x is None else [round(float(x), 1), round(float(y), 1)], length_px=round(2*wide, 1),
                         in_frame=bool('at' in p and not rows or x is not None and -wide < x < width+wide and -wide < y < height+wide)))
    return dict(p, width=width, height=height, hfov=hfov, eye_km=eye.tolist(), axes=[look.tolist(), right.tolist(), up.tolist()], sun=s.tolist(),
                sun_au=float(np.linalg.norm(sun)/149597870.7), bodies=rows, doubts=orbits.doubts([b['id'] for b in bodies], p['utc']))


def summary(q):
    seen = ', '.join(f"{b['name']} {b['distance_km']:.4g} km away" for b in q['bodies'] if b['in_frame'])
    told = f"SPECULATIVE, what if {q['what_if']} | " if 'what_if' in q else ''
    told += stretched(q)+' | ' if q.get('stretch', 1) > 1 else ''
    return f"{told}{q['utc']} | camera in space | phase {q['bodies'][0]['phase_deg']:.0f} deg | {seen}"


def build(work, name='hover'):
    work.mkdir(exist_ok=True)
    src = [ROOT/f'engine/{name}.cpp']+([ROOT/'engine/mesh.hpp'] if name == 'hover' else [])
    exe = work/(name+'-'+hashlib.sha256(b''.join(s.read_bytes() for s in src)).hexdigest()[:16])
    if not exe.exists():
        with tempfile.TemporaryDirectory(dir=work) as t:
            subprocess.run(['g++', '-std=c++17', '-O3', '-fopenmp', str(src[0]), '-o', t+'/'+name], check=True)
            os.replace(t+'/'+name, exe)
    return exe


def law(b):
    m = b['shape'].get('metal')
    return _dust(b)+([m['rough']] if m else [0])


def _dust(b):
    """How the ground sends light back: Hapke's parameters where the body file has them, zeros for the simple law."""
    h = b['shape'].get('hapke')
    return [h['w'], h['g'], h['rise'], h['wide'], radians(h['slope_deg'])] if h else [0]*5


def cast(q):
    bodies = [orbits.small()[b['id']] for b in q['bodies']]
    if 'what_if' in q:
        bodies[0] = variant(bodies[0], q['what_if'])
    return bodies


def stretched(q):
    return f"Colors made {q['stretch']:g} times stronger"


def label(rgb, text):
    """Words in the lower left corner, so that a speculative or recolored picture stays marked when it is passed on."""
    im = Image.fromarray(rgb)
    size = max(9, round(im.width/95))
    ImageDraw.Draw(im).text((1.6*size, im.height-1.4*size), text, fill=(205, 205, 205), font=ImageFont.load_default(size), anchor='ls')
    return np.asarray(im)


def draw(q, out, quality, online=False):
    work = ROOT/'.build'
    work.mkdir(exist_ok=True)
    exe = build(work)
    e, et = ephemeris.shared(online), ephemeris.seconds(q['utc'])
    bodies = cast(q)
    at, axes, _ = places(e, bodies, et)
    pixel = 2*tan(radians(q['hfov']/2))/q['width']
    meshes, skins, tints, sources = [], [], [], []
    for i, (b, row) in enumerate(zip(bodies, q['bodies'])):
        # A body outside the frame still throws shadows and light, so a coarse copy will do.
        near = max(row['distance_km']-reach(b, online)[0], .02*row['distance_km'])
        edge, view = near*pixel*1.1 if row['in_frame'] else .1*reach(b, online)[1], None
        if row['in_frame'] and b['shape'].get('relief', {}).get('history'):
            # Fine only where the camera looks, one triangle per pixel.
            edge = near*pixel if 'at' not in q else q['altitude_km']*pixel*.5
            view = dict(eye=(axes[i]@(np.array(q['eye_km'])-at[i])).tolist(), axes=(np.array(q['axes'])@axes[i].T).tolist(), pixel=pixel,
                        wide=tan(radians(q['hfov']/2)), high=tan(radians(q['hfov']/2))*q['height']/q['width'])
        v, t, source = shape.fine(b, edge, online, view)
        x = v@axes[i]+at[i]-q['eye_km']
        n = relief.normals(x, t)
        f, corner, tone = x[t], n[t], None
        if 'blocks' in b['shape'] and row['in_frame']:
            more, turned, tone, strewn = rubble.strew(x*1000, t, b['shape']['blocks'], np.zeros(3), axes[i][2], max(4., 2500*near*pixel))
            f, corner = np.concatenate((f, more/1000)), np.concatenate((corner, turned))
            source = dict(source, modeled_blocks=strewn)
        rows = np.empty((len(f), 15), 'f')
        rows[:, :9] = f.reshape(-1, 9)
        rows[:, 9:12] = b['disk']['color']
        rows[:, 12:] = [0, 0, i]
        if 'relief' in b['shape']:
            rows[:len(t), 9:12] *= relief.skin(b, edge, online, view)[:, None]
        if tone is not None:
            rows[len(t):, 9:12] *= tone[:, None]
        if 'compounds' in b['shape']:
            more, shares = relief.painted(b, v[t].mean(1), relief.mesh(b, edge, online, view)[2][t].mean(1))
            rows[:len(t), 9:12] *= more
            source = dict(source, compounds=shares)
        tint = np.tile(np.array(b['shape'].get('metal', {}).get('reflects', [0]*3), 'f'), (len(f), 1))
        if 'film' in b['shape'].get('metal', {}):
            tint[:len(t)] = relief.tarnish(b, v[t].mean(1), relief.mesh(b, edge, online, view)[2][t, 0].mean(1))
        skin = np.zeros((len(f), 16), 'f')
        skin[:, :9] = corner.reshape(-1, 9)
        skin[:, 15] = -1
        if 'metal' in b['shape']:
            share, bright = relief.bare(b, v, relief.mesh(b, edge, online, view)[2])
            skin[:, 9:15:2], skin[:, 10:15:2] = share[t], bright[t]
            source = dict(source, bare_metal_share=float(share[t[:, 0]].mean()))
        meshes.append(rows)
        skins.append(skin)
        tints.append(tint)
        sources.append(dict(name=b['name'], triangles=len(f), credit=b['shape']['credit'], **source))
    with tempfile.TemporaryDirectory() as t:
        with open(t+'/mesh', 'wb') as f, open(t+'/skin', 'wb') as g, open(t+'/tint', 'wb') as h:
            for a, b, c in zip(meshes, skins, tints):
                a.tofile(f)
                b.tofile(g)
                c.tofile(h)
        count = sum(map(len, meshes))
        del meshes, skins, tints
        shiny = any('metal' in b['shape'] for b in bodies)  # Glints and what they light need more rays.
        spp = q.get('spp', (64 if shiny else 25) if quality == 'final' else 4)
        values = [q['width'], q['height'], spp, q.get('seed', 1), pixel, *(x for a in q['axes'] for x in a), *q['sun'], atan(.00465047/q['sun_au']), len(bodies), count, *(x for b in bodies for x in law(b))]
        r = subprocess.run([str(exe), t, t+'/rgb'], input=' '.join(map(str, values)), text=True, capture_output=True, check=True)
        a = np.fromfile(t+'/rgb', 'f').reshape(q['height'], q['width'], 3)
    light = a.max(2)
    if not (light > 0).any():
        raise ValueError('Nothing in the frame is lit. Choose another time or side')
    # Expose for the sunlit ground, as a camera would. The sky then stays black, as in photographs of asteroids.
    exposure = .56/float(np.percentile(light[light > .2*light.max()], 95))*2**q.get('stops', 0)
    if q.get('stretch', 1) > 1:
        gray = (a@[.2126, .7152, .0722])[..., None]
        a = np.maximum(0, gray+(a-gray)*q['stretch'])
    rgb = imaging.develop(a*exposure, q.get('seed', 1))
    words = [bodies[0]['speculation']['label']] if 'what_if' in q else []
    words += [stretched(q)+'.'] if q.get('stretch', 1) > 1 else []
    if words:
        rgb = label(rgb, ' '.join(words))
    info = PngImagePlugin.PngInfo()
    info.add(b'sRGB', b'\x00')
    info.add_text('Description', ('SPECULATIVE. ' if 'what_if' in q else '')+'Scientific visualization / modeled appearance. See paired JSON for evidence and assumptions.')
    Image.fromarray(rgb).save(out, pnginfo=info)
    hits = [list(map(int, x.split())) for x in r.stdout.splitlines()]
    return dict(settings=q, exposure=exposure, samples=spp, bodies=[dict(s, share_of_frame=h[0]/(spp*a.shape[0]*a.shape[1]), share_lit=h[1]/max(1, h[0])) for s, h in zip(sources, hits)])


def notes(q, meta, report, repeat):
    bodies = cast(q)
    real, model, sources = evidence(bodies, q['utc'])
    odd = ['**This picture is speculative. '+bodies[0]['speculation']['says']+'**', ''] if 'what_if' in q else []
    odd += ['**'+stretched(q)+' than the eye would see. Brightness is untouched.**', ''] if q.get('stretch', 1) > 1 else []
    lines = [f"# {bodies[0]['name']} from space, {q['utc']}", '', *odd, report['summary'], '', '## Measured', '', *real, '', '## Modeled or assumed', '', *model,
             '- Where the camera floats, its lens and exposure. No spacecraft has been there' if 'visit' in bodies[0] and not bodies[0].get('visited') else '- Where the camera floats, its lens and exposure', '',
             '## Sources', '', *sources, '', '## Again', '', f'`{repeat}`', '']
    return '\n'.join(lines)


def evidence(bodies, utc):
    """What is known and what is not about asteroids and their moons, as list items for a caption."""
    real, model, sources = ['- Direction of the Sun, from the JPL orbit'], [], []
    for b in bodies:
        s, o = b['shape'], b['orbit']
        if 'invented' in s:
            model.append(f"- The whole shape of {b['name']}. Only its size is estimated, from its brightness")
        else:
            real.append(f"- Large shape of {b['name']}")
            if 'relief' in s:
                model.append(f"- All craters and hills on {b['name']} smaller than about {s['relief']['largest_km']:g} km")
        if shape.tones(b):
            real.append(f"- Which wide regions of {b['name']} are brighter or darker, from telescope pictures")
        if 'hapke' in s:
            sources.append(f"- {b['name']}, how the ground reflects light: {s['hapke']['credit']}")
        if 'speculation' in b:
            sources += [f'- {x}' for x in b['speculation']['sources']]
        if 'blocks' in s:
            model.append(f"- The places and shapes of the blocks on {b['name']}. How many there are of each size is measured")
            sources.append(f"- {b['name']}, blocks: {s['blocks']['credit']}")
        if 'elements' in o:
            (model if orbits.doubts([b['id']], utc) else real).append(f"- Orbit of {b['name']}, and its place on it")
        model += [f"- {b['name']}: {x[0].lower()+x[1:]}" for x in b.get('assumptions', [])]
        sources += [f"- {b['name']}, shape: {s['credit']}."+(f" {s['url']}" if s.get('url') else ''), f"- {b['name']}, orbit: {o['credit']}", f"- {b['name']}, spin: {b['spin']['credit']}"]
    model += [f'- {x}' for x in orbits.doubts([b['id'] for b in bodies], utc)]
    return real, model, sources
