"""Check, list and start additions to the toolkit: bodies, models, worlds."""
import json
import re

from engine import models
from engine.bundle import ROOT, inventory
from observations import atlas, worlds

SLUG = re.compile('[a-z0-9]+(-[a-z0-9]+)*')
MATERIALS = ('rock', 'ice')
MAX_TRIANGLES, MAX_BYTES = 400000, 20_000_000


def need(ok, message):
    if not ok:
        raise ValueError(message)


def color(v, what):
    need(isinstance(v, list) and len(v) == 3 and all(type(x) in (int, float) and 0 <= x <= 1 for x in v),
         what+' needs three linear RGB values from 0 to 1')


def text(d, *keys):
    for k in keys:
        need(isinstance(d.get(k), str) and d[k].strip() and 'TODO' not in d[k], f'fill in "{k}"')


def ground(g):
    known = {'material', 'albedo', 'roughness', 'fragment_density', 'craters', 'exposure', 'haze', 'sky_rgb'}
    need(set(g) <= known, f'unknown ground settings {sorted(set(g)-known)}')
    need(g.get('material') in MATERIALS, 'ground material is rock or ice')
    color(g.get('albedo'), 'ground albedo')


def check_body(name):
    d = atlas.body(name)
    need(SLUG.fullmatch(d['key']), 'use a lower-case folder name')
    need(type(d['id']) is int and d['id'] > 0, 'id is the numeric JPL body ID')
    need(d['parent'] in (0, 10) or d['parent'] in atlas.bodies(), 'parent has no folder in bodies')
    disk = d['disk']
    if disk.get('color') is not None:
        color(disk['color'], 'disk color')
    else:
        need('map' in disk, 'a disk needs a color or a map')
    if 'map' in disk:
        text(disk['map'], 'url', 'credit')
        need(-360 <= disk['map']['west'] <= 360, 'map west edge is a longitude in degrees east')
        need((atlas.DISKS/(d['key']+'.jpg')).exists(), f"run python -m observations.atlas {d['key']} to ship its disk map")
    for e in d.get('elevation', []):
        text(e, 'url', 'credit')
    if 'shape' in d:
        text(d['shape'], 'url', 'credit')
    if 'ground' in d:
        ground(d['ground'])
    if 'atmosphere' in d:
        color(d['atmosphere']['beam'], 'atmosphere beam')
        color(d['atmosphere']['sky_rgb'], 'atmosphere sky_rgb')
        need(d['atmosphere']['sight_m'] > 0, 'sight_m is a distance in meters')
    for k, (lat, _) in d.get('places', {}).items():
        need(SLUG.fullmatch(k) and -90 <= lat <= 90, f'place {k} needs a lower-case name and LAT EAST')
    parts = [k for k in ('map' if 'map' in disk else '', 'elevation', 'shape', 'atmosphere') if k and (k == 'map' or k in d)]
    return ', '.join(parts) or 'uniform color'


def check_model(name):
    tri, _, info = models.load(name)
    text(info, 'title', 'credit', 'license', 'source', 'accuracy')
    path = models.LIBRARY/name/info['mesh']
    need(path.stat().st_size <= MAX_BYTES and len(tri) <= MAX_TRIANGLES,
         f'keep a model under {MAX_TRIANGLES} triangles and {MAX_BYTES//10**6} MB')
    for k, m in info['materials'].items():
        color(m['color'], 'material '+k)
        need(0 <= m.get('gloss', 0) <= 1, f'material {k}: gloss is 0 to 1')
    lo, hi = tri.min((0, 1)), tri.max((0, 1))
    size = hi-lo
    need(all(abs(a-b) <= .05*max(b, .1) for a, b in zip(size, info['size_m'])),
         f'measured size {[round(float(s), 2) for s in size]} m differs from size_m. Check units, scale and the up axis')
    need(abs(lo[2]) <= .02*size[2]+.05, f'lowest point is {lo[2]:.2f} m, but the origin belongs on the ground')
    need(all(abs(a+b) <= .3*s for a, b, s in zip(lo[:2], hi[:2], size[:2])), 'center the model on its origin')
    return f"{len(tri)} triangles, {size[0]:.1f} x {size[1]:.1f} x {size[2]:.1f} m, {info['license']}"


def check_world(name):
    s = worlds.systems()[name]
    text(s, 'title', 'credit', 'license', 'source')
    need(s.get('assumptions'), 'list what is assumed, not measured')
    ground(s['ground'])
    star = s['star']
    need(1000 < star['teff_k'] < 60000 and star['radius_sun'] > 0, 'check the star')
    masses = []
    for k, q in s['planets'].items():
        need(min(q['radius_earth'], q['period_d'], q['a_au']) > 0, f'planet {k} has a value that is not positive')
        need(q['t0_bjd'] > 2.4e6, f'planet {k}: t0_bjd is a full Julian date')
        masses.append(q['a_au']**3/(q['period_d']/365.25)**2)
    # Kepler's third law gives the same stellar mass for every planet, or a number is wrong.
    need(max(masses)/min(masses) < 1.05, f'periods and distances imply different stellar masses {[round(m, 4) for m in masses]}')
    return f"{len(masses)} planets, star of {masses[0]:.3f} solar masses"


def entries():
    yield from (('body', d['key'], check_body) for d in atlas.bodies().values())
    yield from (('model', p.parent.name, check_model) for p in sorted(models.LIBRARY.glob('*/model.json')))
    yield from (('world', k, check_world) for k in worlds.systems())


def check(only=None):
    """Validate all entries, or one. Returns the problems found."""
    problems, seen = [], False
    for kind, name, test in entries():
        if only and name != only:
            continue
        seen = True
        try:
            print(f'ok      {kind:6} {name}: {test(name)}')
        except (ValueError, KeyError, TypeError, OSError) as e:
            why = f'missing {e}' if isinstance(e, KeyError) else str(e)
            problems.append(f'{kind} {name}: {why}')
            print(f'PROBLEM {kind:6} {name}: {why}')
    if only and not seen:
        raise ValueError(f'Nothing called {only} in bodies or library')
    known = set(inventory())
    loose = [str(p.relative_to(ROOT)) for folder in ('bodies', 'library', 'data/disks') for p in sorted((ROOT/folder).rglob('*'))
             if p.is_file() and '__pycache__' not in p.parts and str(p.relative_to(ROOT)) not in known]
    if loose:
        problems.append('not in bundle.txt: '+', '.join(loose[:8]))
        print('PROBLEM '+problems[-1]+'. Run python -m engine.bundle --sync')
    return problems


TEMPLATES = dict(
    model=('library/models/{}/model.json', dict(
        title='TODO', mesh='mesh.obj', up='z', scale=1, size_m=[1, 1, 1], materials=dict(default=dict(color=[.5, .5, .5], gloss=0)),
        source='TODO address of the drawing, scan or data', credit='TODO', license='TODO SPDX name, must allow redistribution',
        accuracy='TODO what is exact and what is simplified')),
    world=('library/worlds/{}.json', dict(
        title='TODO', star=dict(radius_sun=1., teff_k=5772), planets=dict(b=dict(radius_earth=1., period_d=365.25, a_au=1., t0_bjd=2451545.)),
        ground=dict(material='rock', albedo=[.17, .155, .14], roughness=.8, fragment_density=.8, craters=.3),
        source='TODO address of the paper', credit='TODO', license='Facts from the cited paper', assumptions=['TODO'])),
    body=('bodies/{}/body.json', dict(
        id=0, name='TODO', parent=10, disk=dict(color=[.4, .4, .4]),
        ground=dict(material='rock', albedo=[.15, .14, .13], roughness=.8, fragment_density=.6, craters=1.),
        places={})))


def new(kind, name):
    """Start an entry from a template."""
    need(kind in TEMPLATES, 'use: new model NAME, new world NAME or new body NAME')
    need(name and SLUG.fullmatch(name), 'use a short lower-case name with hyphens')
    where, content = TEMPLATES[kind]
    path = ROOT/where.format(name)
    need(not path.exists(), f'{path.relative_to(ROOT)} exists already')
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(content, indent=1)+'\n', encoding='utf-8')
    return path.relative_to(ROOT)
