"""How the ground of a world looks below its height data: what shaped it, and which stones lie on it.

A scene asks for it with "surface": {...}. An empty one takes every value from the kind of world.
Scenes without the setting keep the older ground, so that finished pictures stay as they were.
"""
KINDS = ('angular', 'slab', 'worn', 'bubbly')
RANGES = dict(gullies=(0, 2), ripples=(0, 1), bedrock=(0, 1), mountains=(0, 9000), wind=(-360, 360), dust=(0, 1),
              stones=(0, .5), opposition=(0, 2), cliffs=(0, 1))


def defaults(ground, dense=False):
    """Settings that follow from what is known about a body: air, ice, craters, number of rocks."""
    windy = dense or ground.get('haze', 0) > .6
    ice = ground.get('material') == 'ice'
    rocky = ground.get('fragment_density', 1.)
    albedo = ground.get('albedo', [.17, .158, .15])
    gray = sum(albedo)/3
    # Broken rock is a little less red than the soil made from it, and comes in several shades.
    shades = [(.55, .30), (.40, .38), (.75, .22), (.95, .15), (.32, .45)] if windy else [(.95, .2), (1.12, .2), (.8, .3), (1.3, .15)]
    if ice:
        shades = [(1., .1), (1.08, .2), (.86, .1)]
    return dict(gullies=.55 if windy else 0., ripples=.45 if windy else 0., bedrock=.35 if windy else 0., mountains=0., wind=70.,
                dust=.55 if windy else 0., stones=min(.5, .045*rocky if windy else .03*rocky**2.2), opposition=.15 if dense else .4 if windy else 1., cliffs=0. if rocky > 2 else 1.,
                kinds=[4, 3, 3, 1.5] if windy else [6, 1, 3, 1] if not ice else [7, 2, 2, 0],
                colors=[[round(min(1., k*((1-m)*c+m*gray)), 4) for c in albedo] for k, m in shades])


def check(s):
    if not isinstance(s, dict):
        raise ValueError('surface is a set of named settings')
    known = {*RANGES, 'kinds', 'colors'}
    if set(s)-known:
        raise ValueError(f'Unknown surface settings {sorted(set(s)-known)}. Known: {" ".join(sorted(known))}')
    for k, (lo, hi) in RANGES.items():
        if k in s and (type(s[k]) not in (int, float) or not lo <= s[k] <= hi):
            raise ValueError(f'surface {k} runs from {lo} to {hi}')
    if 'kinds' in s and (not isinstance(s['kinds'], list) or len(s['kinds']) != 4 or not all(type(x) in (int, float) and x >= 0 for x in s['kinds']) or sum(s['kinds']) <= 0):
        raise ValueError('surface kinds needs four shares: '+' '.join(KINDS))
    for c in s.get('colors', []):
        if not isinstance(c, list) or len(c) != 3 or not all(type(x) in (int, float) and 0 <= x <= 1 for x in c):
            raise ValueError('surface colors are linear RGB triplets')


def numbers(s, geometry, base, material, windy, width, spp, terrain):
    """The settings as the renderer reads them."""
    if s is None:
        return [0]
    grid = (terrain or {}).get('grid_m', [])
    fine = width*min(3, spp**.5) > 2600
    return [1, 2049 if fine else 1025, int(bool(windy)), *(float(s[k]) for k in ('gullies', 'ripples', 'bedrock', 'mountains', 'wind', 'dust', 'stones', 'opposition', 'cliffs')),
            *map(float, s['kinds']), len(s['colors']), *(float(x) for c in s['colors'] for x in c), *map(float, grid)]
