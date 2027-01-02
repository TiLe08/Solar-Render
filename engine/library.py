"""Check, list and start additions to the toolkit: bodies, models, worlds, clouds, weather, nebulas, galaxies."""
import json
from math import log10
import re

from black_holes.portrait import portrait
from engine import aurora, exomoon, models, ovals, plume, skies, surface
from engine.bundle import ROOT, inventory
from observations import atlas, comets, galaxy, minerals, orbits, shape, worlds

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
    known = {'material', 'albedo', 'roughness', 'fragment_density', 'craters', 'boulders', 'exposure', 'haze', 'sky_rgb'}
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
        text(d['shape'], 'credit', *(() if 'invented' in d['shape'] else ('url',)))
        need('orbit' not in d or d['shape'].get('gm_km3s2', 0) > 0, 'a shape needs gm_km3s2 for its gravity')
        if 'file' in d['shape']:
            need((shape.FOLDER/d['shape']['file']).exists(), 'the shape file belongs in data/shapes')
        if 'invented' in d['shape']:
            need(set(d['shape']['invented']) == {'radii_km', 'seed'}, 'an invented shape needs radii_km and seed')
        if 'relief' in d['shape']:
            r = d['shape']['relief']
            need(set(r) <= {'craters', 'largest_km', 'rough', 'seed', 'history', 'depth', 'rim', 'wear'} and 0 < r.get('largest_km', 0) < max(d['radii_km']), 'relief needs largest_km, smaller than the body')
            need(0 <= r.get('craters', .6) <= 1 and 0 <= r.get('rough', 1) <= 3, 'relief craters runs from 0 to 1, rough from 0 to 3')
        for k, w in d.get('what_if', {}).items():
            need(SLUG.fullmatch(k) and {'label', 'says', 'assumptions', 'sources'} <= set(w) <= {'label', 'says', 'relief', 'metal', 'compounds', 'dust', 'assumptions', 'sources'}, f'what_if {k} needs label, says, assumptions and sources, and may set relief, metal, compounds and dust')
            color(w.get('dust', d['disk']['color']), f'dust of what_if {k}')
            for c in w.get('compounds', []):
                need({'mineral', 'base', 'most', 'scale_km'} <= set(c) <= {'mineral', 'base', 'most', 'scale_km', 'soft', 'steep', 'fresh', 'dark'} and 0 < c['most'] <= 1 and c['scale_km'] > 0, f'compounds of what_if {k} need mineral, base, most (0 to 1) and scale_km, and may set soft, steep, fresh and dark')
                minerals.powder(c['mineral'])
            need(w['label'].startswith('SPECULATIVE'), f'the label of what_if {k} starts with SPECULATIVE')
            need(d['shape'].get('relief', {}).get('history'), 'what_if needs shape.relief with history')
        if 'hapke' in d['shape']:
            h = d['shape']['hapke']
            text(h, 'credit')
            need(set(h) == {'w', 'g', 'rise', 'wide', 'slope_deg', 'credit'} and 0 < h['w'] < 1 and -1 < h['g'] < 1 and h['wide'] > 0 and 0 <= h['slope_deg'] < 45, 'hapke needs w, g, rise, wide, slope_deg and credit')
        if 'blocks' in d['shape']:
            b = d['shape']['blocks']
            text(b, 'credit')
            need(all(b.get(k, 0) > 0 for k in ('per_km2', 'size_m', 'slope', 'largest_m')), 'blocks need per_km2, size_m, slope and largest_m')
    if 'orbit' in d:
        o = d['orbit']
        text(o, 'credit')
        if 'horizons' in o:
            need((ROOT/'data/orbits'/(d['key']+'.npz')).exists(), f"run python -m observations.orbits {d['key']} to ship its orbit")
        else:
            need('around' in o and (o.get('distance_km', 0) > 0 or 'elements' in o), 'an orbit needs horizons, from and to, or around with distance_km or elements')
        if 'elements' in o:
            q = o['elements']
            need(set(q)-{'swing_deg_day'} == {'a_km', 'e', 'i', 'node', 'peri', 'peri_jd', 'period_d'}, 'elements are a_km, e, i, node, peri, peri_jd, period_d and swing_deg_day')
            need(0 <= q['e'] < 1 and len(o.get('known', [])) == 2, 'check e, and give known: the first and last day on which the moon stands where the orbit says')
            # Kepler's third law ties the orbit to the mass in the partner's file. Papers have misprints.
            gm = orbits.small()[o['around']]['shape']['gm_km3s2']
            mass = 39.478*q['a_km']**3/(q['period_d']*86400)**2/gm
            need(.8 < mass < 1.25, f'distance and period of the orbit give {mass:.2f} times the mass of the body it circles')
        need('spin' in d and len(d.get('radii_km', [])) == 3, 'a body with its own orbit needs spin and radii_km')
        need(-90 <= d['spin']['pole_dec'] <= 90 and 0 <= d['spin']['pole_ra'] < 360 and len(d['spin']['meridian']) >= 2, 'spin needs pole_ra, pole_dec and meridian')
        text(d['spin'], 'credit')
    if 'ground' in d:
        ground(d['ground'])
    if 'surface' in d:
        surface.check(d['surface'])
    for r in d.get('regions', []):
        need(len(r.get('near', [])) == 3 and r['near'][2] > 0 and set(r) <= {'near', 'surface', 'ground', 'basis'}, 'a region needs near with LAT, EAST and radius in km, and may set surface, ground and basis')
        surface.check(r.get('surface', {}))
        ground({**d['ground'], **r.get('ground', {})})
    if 'atmosphere' in d:
        color(d['atmosphere']['beam'], 'atmosphere beam')
        color(d['atmosphere']['sky_rgb'], 'atmosphere sky_rgb')
        need(all(x > 0 for x in d['atmosphere'].get('sight_rgb_m', [1])), 'sight_rgb_m is three distances in meters')
        need(0 <= d['atmosphere'].get('toward_sun', 0) <= 1, 'toward_sun runs from 0 to 1')
        need(d['atmosphere']['sight_m'] > 0, 'sight_m is a distance in meters')
    if 'air' in d:
        skies.check_air(d['air'])
        text(d['air'], 'source')
        if 'deepest_bar' in d['air']:
            check_flight(d)
    for k, (lat, _) in d.get('places', {}).items():
        need(SLUG.fullmatch(k) and -90 <= lat <= 90, f'place {k} needs a lower-case name and LAT EAST')
    parts = [k for k in ('map' if 'map' in disk else '', 'elevation', 'shape', 'orbit', 'atmosphere', 'air') if k and (k == 'map' or k in d)]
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


def check_flight(d):
    """Air and usual clouds of a world without ground."""
    from engine import flight
    skies.check_air(d['air'])
    text(d['air'], 'source')
    need(d['air'].get('assumptions'), 'list what is assumed about the air')
    need({'top_m', 'radius_m', 'abyss', 'deepest_bar'} <= set(d['air']), 'air to fly in needs deepest_bar, top_m, radius_m and abyss')
    flight.decks(d, 'usual')


def check_world(name):
    s = worlds.systems()[name]
    if 'surface' in s:
        surface.check(s['surface'])
    text(s, 'title', 'credit', 'license', 'source')
    need(s.get('assumptions'), 'list what is assumed, not measured')
    if 'ground' in s:
        ground(s['ground'])
    for k, q in s['planets'].items():
        if 'flight' in q:
            check_flight(dict(q['flight'], name=k))
        else:
            need('ground' in s, f'planet {k} needs a ground to stand on, or a flight')
    star = s['star']
    need(1000 < star['teff_k'] < 60000 and star['radius_sun'] > 0, 'check the star')
    if 'place' in s:
        galaxy.place(s['place'])
    masses = []
    for k, q in s['planets'].items():
        need(min(q['radius_earth'], q['period_d'], q['a_au']) > 0, f'planet {k} has a value that is not positive')
        need(q['t0_bjd'] > 2.4e6, f'planet {k}: t0_bjd is a full Julian date')
        masses.append(q['a_au']**3/(q['period_d']/365.25)**2)
    # Kepler's third law gives the same stellar mass for every planet, or a number is wrong.
    need(max(masses)/min(masses) < 1.05, f'periods and distances imply different stellar masses {[round(m, 4) for m in masses]}')
    return f"{len(masses)} planets, star of {masses[0]:.3f} solar masses"+('' if 'place' in s else ', no place, so no stars')+(', invented' if s.get('invented') else '')


def check_nebula(name):
    n = galaxy.nebulas()[name]
    text(n, 'title', 'credit', 'source')
    need(n.get('assumptions'), 'list what is assumed, not measured')
    color(n['rgb'], 'nebula rgb')
    at = galaxy.place(n['place'])
    need(n['radius_pc'] > 0 and n['luminosity_Lsun'] > 0, 'radius_pc and luminosity_Lsun are positive')
    for k in ('shell', 'filaments', 'oxygen', 'dust'):
        need(0 <= n.get(k, 0) <= 1, k+' is 0 to 1')
    distance = float((at**2).sum()**.5)*1000
    seen = 4.83-2.5*log10(n['luminosity_Lsun'])+5*log10(distance/10)
    need(abs(seen-n['magnitude']) < .1, f'luminosity_Lsun gives magnitude {seen:.1f} at this distance, not {n["magnitude"]}')
    return f"magnitude {n['magnitude']}, {distance:.0f} pc away, radius {n['radius_pc']} pc"


def check_galaxy(name):
    g = galaxy.galaxies()[name]
    text(g, 'title', 'credit', 'source')
    need(g.get('assumptions'), 'list what is assumed, not measured')
    if 'images' in g:
        need('maps' in g, 'run python galaxies/build.py '+name)
        for k in ('light.jpg', 'dust.jpg'):
            need((ROOT/'galaxies'/name/k).exists(), 'missing '+k)
    if 'magnitude' in g:
        # The light in the map against photometry. A third of a galaxy's light can lie beyond the map.
        from galaxies.build import read_maps
        light, _, radius = read_maps(name)
        total = float(light[..., 1].sum(dtype='f8'))*(2000*radius/len(light))**2
        seen = 4.83-2.5*log10(total)+5*log10(g['center']['distance_kpc']*100)
        need(abs(seen-g['magnitude']) < .65, f'the map has magnitude {seen:.2f}, published is {g["magnitude"]}')
        return f"magnitude {seen:.2f}, published {g['magnitude']}, {g['center']['distance_kpc']} kpc away, from telescope images"
    d = g['disk']
    need(0 < d['length_kpc'] < 20 and min(d['old_Lsun_pc2'], d['young_Lsun_pc2'], g['bulge_Lsun']) >= 0, 'check the disk')
    total = 6.283*(d['length_kpc']*1000)**2*(d['old_Lsun_pc2']+d['young_Lsun_pc2']+.64*d['thick_Lsun_pc2'])+g['bulge_Lsun']+g['halo_Lsun']
    need(1e6 < total < 1e12, f'{total:.1e} solar luminosities is no galaxy')
    return f"{total:.1e} solar luminosities, {float((g['at']**2).sum()**.5):.0f} kpc away"


def check_weather(name):
    q = json.loads((skies.WEATHER/(name+'.json')).read_text())
    text(q, 'title')
    from engine import landscape
    landscape.check_weather(skies.preset(name))
    return q['title']


def check_comet(name):
    c = comets.comets()[name]
    text(c, 'title')
    text(c['source'], 'credit', 'url')
    need(c.get('assumptions'), 'list what is assumed, not measured')
    o = c['orbit']
    text(o, 'credit')
    need(0 < o['q_au'] < 10 and 0 <= o['e'] < 5 and 2.2e6 < o['perihelion_jd'] < 2.7e6, 'check q_au, e and perihelion_jd')
    p, _ = comets.kepler(o, o['perihelion_jd'])
    need(abs(sum(x*x for x in p)**.5/o['q_au']-1) < 1e-6, 'the orbit misses its own perihelion')
    need(0 <= c['dust']['share']+c['ion']['share'] <= 1, 'the shares of dust and ion tail are together at most 1')
    need(0 < c['dust']['beta'][0] < c['dust']['beta'][1] <= 3, 'beta of the dust goes from small to large')
    return c['title']


def check_aurora(name):
    p = aurora.check(aurora.preset(name))
    text(p, 'title')
    text(p['source'], 'credit', 'url')
    need(p.get('assumptions'), 'list what is assumed, not measured')
    return p['title']


def check_oval(name):
    p = ovals.preset(name)
    text(p, 'title')
    text(p['source'], 'credit', 'url')
    need(p.get('assumptions'), 'list what is assumed, not measured')
    need(p['body'] in atlas.bodies(), 'body has no folder in bodies')
    return p['title']


def check_plume(name):
    p = plume.check(name)
    text(p, 'title')
    text(p['source'], 'credit', 'url')
    need(p.get('assumptions'), 'list what is assumed, not measured')
    need(p['body'] in atlas.bodies(), 'body has no folder in bodies')
    return p['title']


def check_hole(name):
    h = portrait.check(portrait.holes()[name])
    text(h, 'title', 'words')
    for s in h['source']+h['assumptions']:
        need('TODO' not in s, 'fill in source and assumptions')
    return h['title']


def check_exomoon(name):
    f = exomoon.facts(exomoon.load(name))
    return (f"{f['light_received_earth']:.2f} of Earth's light, day {f['day_days']:.2f} d, year {f['year_days']:.1f} d, planet {f['planet_diameter_deg']:.1f} deg, "
            f"star {f['star_diameter_deg']:.2f} deg, {f['orbit_in_hill_radii']:.2f} Hill radii")


def entries():
    yield from (('body', d['key'], check_body) for d in atlas.bodies().values())
    yield from (('model', p.parent.name, check_model) for p in sorted(models.LIBRARY.glob('*/model.json')))
    yield from (('world', k, check_world) for k in worlds.systems())
    yield from (('exomoon', k, check_exomoon) for k in exomoon.names())
    yield from (('cloud', k, skies.check_type) for k in skies.names())
    yield from (('weather', k, check_weather) for k in skies.names(skies.WEATHER))
    yield from (('nebula', k, check_nebula) for k in galaxy.nebulas())
    yield from (('galaxy', k, check_galaxy) for k in galaxy.galaxies())
    yield from (('comet', k, check_comet) for k in comets.comets())
    yield from (('aurora', k, check_aurora) for k in aurora.names())
    yield from (('giant aurora', k, check_oval) for k in ovals.names())
    yield from (('plume', k, check_plume) for k in plume.plumes())
    yield from (('hole', k, check_hole) for k in portrait.holes())
    from engine import guide
    yield from (('shot', s['name'], check_shot) for s in guide.shots())


def check_shot(name):
    from engine import guide
    import solar
    s = next(x for x in guide.shots() if x['name'] == name)
    text(s, 'title', 'run')
    need(SLUG.fullmatch(name), 'use a lower-case name')
    names = set(solar.SURFACES) | set(atlas.bodies()) | {d['key'] for d in atlas.bodies().values()}
    need(name not in names and not worlds.find(name), 'this name already means a body or a world')
    a = solar.parser().parse_args(solar.shlex.split(s['run']))
    if a.command in ('zeel', 'nursery', 'dust'):
        from engine import expedition
        expedition.plan(a)
        return s['title']
    if a.command == 'blackhole':
        need(a.argument in portrait.holes(), f'unknown black hole {a.argument}')
        return s['title']
    if a.command == 'hover':
        from engine import hover
        d = hover.body(a.argument)
        need(not a.beside or a.beside in {b['key'] for b in hover.family(d)[1:]}, f'unknown moon {a.beside}')
        return s['title']
    for k in a.plume or []:
        plume.check(k)
    if a.aurora:
        aurora.preset(a.aurora)
    need(a.command in names or worlds.find(a.command) or a.command in solar.studies.NOTES or a.command in ('surface', 'flyby') and a.file and a.file.exists(), f'unknown place {a.command}')
    for m in a.model or []:
        need((models.LIBRARY/m.split(',')[0]/'model.json').exists(), f'unknown model {m}')
    return s['title']


def check(only=None):
    """Validate all entries, or one. Returns the problems found."""
    problems, seen = [], False
    for kind, name, test in entries():
        if only and name != only:
            continue
        seen = True
        try:
            print(f'ok      {kind:7} {name}: {test(name)}')
        except (ValueError, KeyError, TypeError, OSError) as e:
            why = f'missing {e}' if isinstance(e, KeyError) else str(e)
            problems.append(f'{kind} {name}: {why}')
            print(f'PROBLEM {kind:7} {name}: {why}')
    if only and not seen:
        raise ValueError(f'Nothing called {only} in bodies or library')
    known = set(inventory())
    loose = [str(p.relative_to(ROOT)) for folder in ('bodies', 'library', 'galaxies', 'data/disks', 'data/orbits', 'data/shapes', 'data/clouds') for p in sorted((ROOT/folder).rglob('*'))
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
        title='TODO', place=dict(ra=0., dec=0., distance_pc=0.), star=dict(radius_sun=1., teff_k=5772), planets=dict(b=dict(radius_earth=1., period_d=365.25, a_au=1., t0_bjd=2451545.)),
        ground=dict(material='rock', albedo=[.17, .155, .14], roughness=.8, fragment_density=.8, craters=.3),
        source='TODO address of the paper', credit='TODO', license='Facts from the cited paper', assumptions=['TODO'])),
    cloud=('library/clouds/{}.json', dict(
        title='TODO', form='heaps', cover=.3, base_m=1200, thickness_m=1000, cell_m=1900, extinction_per_m=.06, bumps=1.,
        source='TODO address', assumptions=['Shape and place of each cloud are invented'])),
    weather=('library/weather/{}.json', dict(title='TODO', clouds=[dict(type='cumulus', cover=.3)], wind_m_s=4)),
    aurora=('library/auroras/{}.json', dict(
        title='TODO', words='', kp=4, sheets=[dict(mlat=6, flux=20, energy_kev=5, width_km=1, folds=1, rays=.7, soft=.35)], veil=.1,
        source=dict(credit='TODO', url='TODO'), assumptions=['The place, folds and rays of each curtain are random'])),
    plume=('library/plumes/{}.json', dict(
        title='TODO', words='', body=501, vents=[[0., 0.]], speed_km_s=.5, spread=.2, angle_deg=40, optical_depth=.1, forward=.4, fine=.5, color=[1., 1., 1.], streams=.6,
        source=dict(credit='TODO', url='TODO'), assumptions=['TODO'])),
    blackhole=('library/black-holes/{}.json', dict(
        title='TODO', words='', kind='disk', mass_suns=10, spin=.7, tilt=75, width=60, distance=60, disk=dict(share_of_limit=.01, outer=30, thickness=.02, depth=12, rough=.7),
        source=['TODO'], assumptions=['TODO'])),
    nebula=('library/nebulas/{}.json', dict(
        title='TODO', place=dict(ra=0., dec=0., distance_pc=1000.), magnitude=6., radius_pc=1., luminosity_Lsun=3404., oxygen=.4, dust=.4,
        filaments=.3, shell=0, rgb=[1., .13, .27], seed=1, source='TODO address', credit='TODO', assumptions=['TODO'])),
    galaxy=('galaxies/{}/galaxy.json', dict(
        title='TODO', magnitude=9., center=dict(ra=0., dec=0., distance_kpc=1000.), tilt=dict(inclination_deg=0., position_angle_deg=0., near_side_deg=90.),
        images=dict(radius_kpc=15., pixel_arcsec=.5, faintest=24.8, survey='photographs',
                    profile=dict(disk_Lsun=2e10, length_kpc=3., disk_BV=.6, bulge_Lsun=3e9, bulge_half_light_kpc=.8, bulge_BV=.9)),
        disk=dict(length_kpc=3., old_Lsun_pc2=300., young_Lsun_pc2=100., thick_Lsun_pc2=0.), bulge_Lsun=0, halo_Lsun=0, dust_mag_kpc=5.,
        source='TODO address of the paper', credit='TODO', assumptions=['TODO'])),
    body=('bodies/{}/body.json', dict(
        id=0, name='TODO', parent=10, disk=dict(color=[.4, .4, .4]),
        ground=dict(material='rock', albedo=[.15, .14, .13], roughness=.8, fragment_density=.6, craters=1.),
        places={})))


TEMPLATES['asteroid'] = ('bodies/{}/body.json', dict(
    id=0, name='TODO', parent=10, aliases=[], visit='2027-01-01', radii_km=[1., 1., 1.],
    orbit={'horizons': 'DES=TODO;', 'from': '1950-01-01', 'to': '2099-12-01', 'step_days': 10, 'credit': 'JPL Horizons'},
    spin=dict(pole_ra=0., pole_dec=90., meridian=[0., 360.], credit='TODO'),
    disk=dict(color=[.1, .095, .09]), shape=dict(url='TODO address of a SPICE DSK file', credit='TODO', gm_km3s2=1e-9),
    ground=dict(material='rock', albedo=[.05, .048, .045], roughness=.9, fragment_density=2., craters=0., boulders=1.), places={}))


def new(kind, name):
    """Start an entry from a template."""
    need(kind in TEMPLATES, 'use: new model, world, cloud, weather, nebula, galaxy, aurora, plume, blackhole, body or asteroid, then NAME')
    need(name and SLUG.fullmatch(name), 'use a short lower-case name with hyphens')
    where, content = TEMPLATES[kind]
    path = ROOT/where.format(name)
    need(not path.exists(), f'{path.relative_to(ROOT)} exists already')
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(content, indent=1)+'\n', encoding='utf-8')
    return path.relative_to(ROOT)
