"""Answers for somebody who has never seen the toolkit: what is there, which command, what is real."""
import difflib
import json
import re

from engine import studies
from engine.bundle import ROOT

FILLER = set('a an and are around at by can create for from go i image in into is it make me my of on onto or over photo photograph picture please '
             'render scene see show sky some standing stand surface take that the there to view want what where which with would'.split())


def shots():
    """Tested commands, each with the picture it gives."""
    return json.loads((ROOT/'library/shots.json').read_text(encoding='utf-8'))


def index():
    """Everything with a name: kind, name, words to search, one line about it, command."""
    from engine import flight, models
    from observations import atlas, galaxy, worlds
    known = atlas.bodies()
    for s in shots():
        yield 'shot', s['name'], s['title']+' '+s.get('words', ''), s['title'], 'python solar.py '+s['run']
    for d in known.values():
        words = ' '.join(d.get('aliases', []))+' '+d['name']
        if 'ground' in d or d['key'] == 'earth':
            yield 'body', d['key'], words+(' landscape' if d['key'] == 'earth' else ''), f"stand on {d['name']}", f"python solar.py {d['key']} --online"
            for k, v in d.get('places', {}).items():
                yield 'place', k, f"{d['key']} {words}", f"{d['name']}, {v[0]:g} {v[1]:g}", f"python solar.py {d['key']} --at {k} --online"
        elif flight.flies(d['key']):
            yield 'body', d['key'], words+' fly flight inside clouds air giant planet', f"fly among the clouds of {d['name']}", f"python solar.py {d['key']} --altitude {d['weather']['height_km']:g} --online"
        else:
            yield 'body', d['key'], words, f"{d['name']}, only in the sky", f"python solar.py BODY --look {d['key']} --online"
    for k, s in worlds.systems().items():
        for q in s['planets']:
            yield 'world', f'{k}-{q}', s['title']+' exoplanet planet star'+(' hot jupiter fly flight inside clouds air' if 'flight' in s['planets'][q] else ''), ('fly among the clouds, ' if 'flight' in s['planets'][q] else 'invented planet, ' if s.get('invented') else 'planet around another star, ')+s['title'], f'python solar.py {k}-{q}'
    for p in sorted((ROOT/'library/exomoons').glob('*.json')):
        m = json.loads(p.read_text(encoding='utf-8'))
        yield 'exomoon', p.stem, m['title']+' exomoon habitable alien', m['title'], f'"world": {{"name": "{p.stem}"}} in a scene, see guides/exomoons.md'
    for k, title in dict(home='the Sun seen from another star', **{'milky-way': 'Milky Way', 'andromeda': 'Andromeda galaxy'}, **{k: n['title'] for k, n in galaxy.nebulas().items()}).items():
        yield 'sky', k, title+(' nebula' if k in galaxy.nebulas() else ''), title, f'python solar.py trappist-1-e --look {k}'
    for k, g in galaxy.galaxies().items():
        yield 'galaxy', k, g['title']+' galaxy spiral from outside any side', g['title']+' from any side', f'python solar.py galaxy {k} --tilt 50 --turn 30'
    from black_holes.portrait import portrait
    for k, h in portrait.holes().items():
        yield 'black hole', k, h['title']+' '+h['words']+' blackhole black hole', h['title'], f'python solar.py blackhole {k}'
    from engine import aurora, ovals, plume
    from observations import comets
    for k, c in comets.comets().items():
        yield 'comet', k, c['title']+' '+c.get('words', '')+' comet tail', c['title'], f'python solar.py earth --look {k} --utc TIME --online'
    for k in aurora.names():
        c = aurora.preset(k)
        yield 'aurora', k, c['title']+' '+c.get('words', '')+' aurora northern southern lights polar', c['title'], f'add --aurora {k} to an earth landscape at night'
    for k in ovals.names():
        c = ovals.preset(k)
        yield 'giant aurora', k, c['title']+' '+c.get('words', '')+' aurora northern southern lights polar', c['title'], f"python solar.py flyby --file bodies/{known[c['body']]['key']}/scenes/aurora.json --online"
    for k, c in plume.plumes().items():
        yield 'plume', k, c['title']+' '+c.get('words', '')+' volcano eruption plume geyser jet', c['title'], f"python solar.py {known[c['body']]['key']} --plume {k} --online"
    for p in sorted(models.LIBRARY.glob('*/model.json')):
        m = json.loads(p.read_text(encoding='utf-8'))
        yield 'model', p.parent.name, m['title']+' '+m.get('words', '')+' 3d model', f"{m['title']}, {m['size_m'][1]:g} m long", f'add --model {p.parent.name}'
    for kind, where in (('cloud', 'clouds'), ('weather', 'weather')):
        for p in sorted((ROOT/'library'/where).glob('*.json')):
            w = json.loads(p.read_text(encoding='utf-8'))
            title = w.get('title') or w.get('about') or p.stem
            yield kind, p.stem, f'{title} {kind}', title[:90], f'add --weather {p.stem}' if kind == 'weather' else f'"type": "{p.stem}" under clouds, see guides/weather.md'
    for k, v in studies.NOTES.items():
        yield 'study', k, v+' '+studies.guide(k), v, f'python solar.py {k}'+(' --online' if k in studies.NETWORK else '')
    for p in [*sorted((ROOT/'guides').glob('*.md')), ROOT/'CONTRIBUTING.md', ROOT/'observations/README.md', ROOT/'galaxies/README.md', ROOT/'black_holes/README.md']:
        heads = ' '.join(x.strip('# ') for x in p.read_text(encoding='utf-8').splitlines() if x.startswith('#'))
        yield 'guide', p.stem.lower(), heads, heads[:70], f'read {p.relative_to(ROOT)}'


def tokens(text):
    return re.findall('[a-z0-9]+', text.lower().replace("'s", ''))


def find(text, most=12):
    """Rows of the index that match the words of a request, best first."""
    asked = [w for w in dict.fromkeys(tokens(text)) if w not in FILLER]
    if not asked:
        raise ValueError('Name something, for example: python solar.py find comet')
    rows = list(index())
    bags = [(set(tokens(r[1])), set(tokens(r[2]))) for r in rows]
    vocabulary = set().union(*(a | b for a, b in bags))
    out = []
    # A word that few entries share says more than one that many do.
    weight = {}
    for w in asked:
        forms = {w, w.rstrip('s')} & vocabulary or {v for v in vocabulary if len(w) > 3 and v.startswith(w)} or set(difflib.get_close_matches(w, vocabulary, 1, .82))
        weight[w] = forms, 1/(1+sum(bool(forms & (a | b)) for a, b in bags))**.5
    for r, (name, words) in zip(rows, bags):
        score = sum(k*(2 if forms & name else 1 if forms & words else 0) for forms, k in weight.values())
        hits = sum(bool(forms & (name | words)) for forms, _ in weight.values())
        if hits:
            out.append((hits+score+(.3 if r[0] == 'shot' else 0), r))
    out.sort(key=lambda x: -x[0])
    return [r for s, r in out if s > .45*out[0][0]][:most]


def nearest(name):
    """Hint after a name that does not exist."""
    names = [r[1] for r in index() if r[0] in ('body', 'world', 'study', 'shot')]
    close = difflib.get_close_matches(name, names, 3, .6)
    return (f"Did you mean {', '.join(close)}? " if close else '')+f'Search with: python solar.py find {name}'


def origin(model):
    path = ROOT/'library/models'/model/'model.json'
    return json.loads(path.read_text(encoding='utf-8'))['source'] if path.exists() else ''


def lights_evidence(meta, real, model, sources):
    """What the captions say about comets, aurora, plumes and zodiacal light."""
    from observations import comets
    for c in meta.get('comets') or []:
        q = comets.comets()[c['name']]
        real.append(f"Place of {q['title']} in the sky and direction of its tails, from its orbit by JPL")
        model += [f"{q['title']}: {x}" for x in [*q['assumptions'], q['brightness']['credit']]]
        sources.append(f"{q['orbit']['credit']}. {q['source']['url']}")
    a = meta.get('aurora')
    if a:
        real.append('Direction and tilt of the auroral rays, from the dipole of the magnetic field')
        model += ['The aurora. It is a chosen kind, not a record of that night', *a['assumptions']]
        sources.append(f"{a['source']['credit']}. {a['source']['url']}")
    for q in (meta.get('plumes') or {}).values():
        model += [f"{q['title']}: {x}" for x in q['assumptions']]
        sources.append(f"{q['source']['credit']}. {q['source']['url']}")
    stars = meta.get('stars') or (meta.get('sky_objects') or {}).get('stars') or {}
    if stars.get('zodiacal_light'):
        model.append('Zodiacal light: '+stars['zodiacal_light'])


def notes(plan, meta, report, command):
    """Caption and evidence for one picture, ready to hand over."""
    p, g, cam = plan['scene'], plan['geometry'], plan['camera']
    from observations import atlas
    known = atlas.bodies()
    here = known.get(g['body'], {}).get('name') or p.get('world') or p.get('site')
    t = plan['terrain']
    real, model, sources = [], [], []
    invented = p.get('world') and 'invented' in ' '.join(g.get('assumptions', [])).lower()
    if p.get('world'):
        real.append('Nothing. This planet is invented' if invented else 'Size and orbit of the planets, size and color of the star, from the cited paper')
        model += g.get('assumptions', [])
        sources.append(g['source'])
    else:
        real.append('Direction, size, phase and tilt of the Sun and everything named in the sky, from JPL ephemerides')
    from observations import orbits
    small = orbits.small()
    if t:
        if small.get(g['body'], {}).get('shape', {}).get('relief'):  # Told below, with what is invented about it.
            pass
        else:
            real.append(f"Terrain: {t['kind']}, finest real detail about {t['spacing_m']:.3g} m")
            sources += [f"{s['credit']}. {s['url']}" for s in t['sources']]
        model.append('Rocks, pebbles, small craters and all relief finer than that')
    elif plan['dem']:
        real.append('Terrain from orbital elevation data down to the grid of the product')
        model.append('Rocks and all relief finer than the data')
    else:
        model.append('The whole landscape. No elevation data were used')
    if t and t.get('note') and 'relief' not in small.get(g['body'], {}).get('shape', {}):
        model.append(t['note'])
    if 'surface' in p and g['body'] in known and not p.get('world'):
        from engine import place
        body = known[g['body']]
        sources += ['Shape of the ground: '+x for x in [*body.get('basis', []), *(r['basis'] for r in place.regions(body, [g['lat'], g['east']]) if 'basis' in r)]]
    near = [small[i] for i in dict.fromkeys([g['body'], *(x['id'] for x in plan['framing']['targets'] if x['state'] in ('inside frame', 'possibly clipped'))])
            if 'relief' in small.get(i, {}).get('shape', {}) or 'elements' in small.get(i, {}).get('orbit', {})]
    if near:
        from engine import hover
        for rows, more in zip((real, model, sources), hover.evidence(near, g['utc'])):
            rows += [x[2:] for x in more if 'Direction of the Sun' not in x]
    if p.get('weather') or p.get('air'):
        model.append('The air, its dust and its clouds. Light in them is computed, the amounts are a chosen weather, not that day'+"'s record")
    model.append('Ground color between mapped points, camera response and exposure')
    for m in meta.get('placed_models') or []:
        if near and m['name'] in {b['name'] for b in near}:
            continue
        sources.append(f"Model {m['name']}: {m['credit']}. {m.get('url') or origin(m['name'])}".strip())
        if m.get('modeled_blocks'):
            model.append(f"The places and shapes of {m['modeled_blocks']} blocks on {m['name']}. How many there are of each size is measured")
            sources.append(f"Blocks on {m['name']}: {m['blocks_credit']}")
    lights_evidence(meta, real, model, sources)
    for s in meta.get('sky_models') or []:
        if s.get('map'):
            sources.append(f"Map of {known.get(s['id'], {}).get('name', s['id'])}: {known.get(s['id'], {}).get('disk', {}).get('map', {}).get('credit', 'see image.json')}")
        if s.get('clouds'):
            c = s['clouds']
            sources.append(f"Clouds on Earth: {c['credit']}, {c['day']}. {c['url']}")
            if c['day'] == g['utc'][:10]:
                real.append('Clouds on Earth, from weather satellites on that day')
            else:
                model.append(f"The weather on Earth. The clouds are real, but from {c['day']}")
    stars = meta.get('stars') or {}
    if stars.get('sources') and stars.get('bright_enough_in_frame'):
        sources.append('Stars: '+stars['sources'])
        if stars.get('statistical_stars'):
            model.append('Faint stars drawn at random from measured counts')
    seen = [known.get(x['id'], {}).get('name') or next((q.get('name') for q in g.get('targets') or [] if q.get('id') == x['id']), None) or str(x['id'])
            for x in plan['framing']['targets'] if x['state'] in ('inside frame', 'possibly clipped')]
    lines = [f"# {here}, {g['utc']}", '',
             f"Latitude {g['lat']:.3f}, east longitude {g['east']:.3f}. Camera toward azimuth {cam['az']:.1f}, {cam['el']:.1f} degrees up, {cam['hfov']:.1f} degrees wide. "
             f"The {'star' if p.get('world') else 'Sun'} stands {g['sun']['el']:.1f} degrees high. In frame: {', '.join(seen) or 'no other body'}.", '']
    for title, rows in (('Measured', real), ('Modeled or assumed', model), ('Sources', sources)):
        lines += [f'## {title}', '', *(f"- {r.rstrip('. ')}." if '://' not in r[-200:] else f'- {r}' for r in dict.fromkeys(rows)), '']
    if report['review']:
        lines += ['## Look at this before you deliver', '', *(f'- {w}' for w in report['review']), '']
    lines += ['## Again', '', '```sh', command, '```', '', 'A computer rendering, not a photograph. All numbers are in image.json.', '']
    return '\n'.join(lines)


def world_notes(meta, report, command):
    """The same page for a landscape borrowed for an invented world."""
    g, cam, land, q = meta['geometry'], meta['camera'], meta['land'], meta['world']
    s, p, f = g['sun'], g['planet'], q['facts']
    lines = [f"# {q['title']}", '',
             f"The star is {q['star']['teff_k']} K hot, {s['diameter']:.2f} degrees wide and stands {s['el']:.1f} degrees high. The planet is {p['diameter']:.1f} degrees wide, {p['el']:.1f} degrees high, "
             f"{p['from_star']:.0f} degrees from the star and {p['lit']:.0%} lit. The moon receives {f['light_received_earth']:.2f} times the light of Earth. Its day lasts {f['day_days']:.2f} Earth days, "
             f"the planet's year {f['year_days']:.1f}. Camera toward azimuth {cam['az']:.1f}, {cam['el']:.1f} degrees up, {cam['hfov']:.1f} degrees wide.", '']
    sources = [f"{x['credit'].rstrip('.')}. {x['products'][0]['url'] if x.get('products') else x.get('url', '')}" for x in meta['sources']]
    if s.get('visible', 1) < 1:
        lines += [f"The planet covers the star. {s['visible']:.1%} of its light passes. The thin arc is starlight scattered in the air above the clouds of the planet, with an assumed amount of haze.", '']
    dark = (meta.get('sky_objects') or {}).get('stars')
    if dark:
        sources.append(f"Stars: {dark['sources']}. Their directions against this world are chosen")
    lines += ['## Real', '', f"- The shape of the land, on a grid of {land['spacing_m']:g} m. It belongs to a place on Earth and stands in for this moon", '']
    for title, rows in (('Modeled or invented', meta['modeled']), ('Sources', sources), ('Look at this before you deliver', report['review'])):
        if rows:
            lines += [f'## {title}', '', *(f'- {r}' for r in dict.fromkeys(rows)), '']
    lines += ['## Again', '', '```sh', command, '```', '', 'A computer rendering of an invented place, not a photograph. All numbers are in image.json.', '']
    return '\n'.join(lines)


def earth_notes(meta, report, command):
    """The same page for a landscape of present-day Earth."""
    if 'world' in meta:
        return world_notes(meta, report, command)
    g, cam, land, w = meta['geometry'], meta['camera'], meta['land'], meta['weather']
    moon = next((t for t in g['targets'] if t['id'] == 301), None)
    real = ['Direction and size of the Sun and Moon, from JPL ephemerides',
            f"Terrain on a grid of {land['spacing_m']:g} m, land cover and ground color from satellites"]
    model = ['Shape and place of each cloud', 'Single plants, stones, waves and all relief finer than the grid', 'Exposure and white balance']
    # Any note that weather was changed, missing or replaced means it is not the record of that hour.
    if any('weather' in x or 'clouds' in x for x in report['review']):
        model.insert(0, 'The weather. It was chosen or only partly recorded, see the remarks below')
    else:
        real.append(f"Cloud amount, wind, humidity and temperature: weather record of {w['source']['hour']}" if w.get('source') else 'No weather record was used')
    sources = [f"{s['credit'].rstrip('.')}. {s['products'][0]['url'] if s.get('products') else s.get('url', '')}" for s in land['sources']]
    if w.get('source'):
        sources.append(f"{w['source']['credit']}. {w['source']['url']}")
    lights_evidence(meta, real, model, sources)
    sources += [f"Model {m['name']}: {m['credit']}" for m in meta.get('placed_models') or []]
    lines = [f"# Earth, {g['utc']}", '',
             f"Latitude {g['lat']:.4f}, east longitude {g['east']:.4f}. Camera toward azimuth {cam['az']:.1f}, {cam['el']:.1f} degrees up, {cam['hfov']:.1f} degrees wide. "
             f"The Sun stands at {g['sun']['el']:.1f} degrees"+(f", the Moon at {moon['el']:.1f} degrees." if moon else '.'), '']
    for title, rows in (('Measured', real), ('Modeled or assumed', model), ('Sources', sources), ('Look at this before you deliver', report['review'])):
        if rows:
            lines += [f'## {title}', '', *(f'- {r}' for r in dict.fromkeys(rows)), '']
    lines += ['## Again', '', '```sh', command, '```', '', 'A computer rendering, not a photograph. All numbers are in image.json.', '']
    return '\n'.join(lines)
