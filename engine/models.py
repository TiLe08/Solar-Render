"""Place triangle models from library/models on the terrain."""
from functools import lru_cache
import hashlib
import json
from math import cos, radians, sin
from pathlib import Path
import re

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
LIBRARY = ROOT/'library/models'


def read_obj(path):
    """Vertices, triangles and the material name of each triangle from a Wavefront OBJ file."""
    v, faces, names, current = [], [], [], 'default'
    for number, line in enumerate(Path(path).read_text(encoding='utf-8').splitlines(), 1):
        word, *rest = line.split() or ['#']
        if word == 'v':
            v.append([float(x) for x in rest[:3]])
        elif word == 'usemtl':
            current = rest[0]
        elif word == 'f':
            k = [int(x.split('/')[0]) for x in rest]
            k = [i-1 if i > 0 else len(v)+i for i in k]
            if len(k) < 3 or min(k) < 0 or max(k) >= len(v):
                raise ValueError(f'{path}:{number} has an invalid face')
            for i in range(1, len(k)-1):
                faces.append([k[0], k[i], k[i+1]])
                names.append(current)
    if not faces:
        raise ValueError(f'{path} has no faces')
    v = np.array(v, float)
    if not np.isfinite(v).all():
        raise ValueError(f'{path} has invalid vertices')
    return v, np.array(faces), names


@lru_cache(None)
def load(name):
    """Triangles in meters, east-north-up with the origin on the ground, plus colors."""
    if not re.fullmatch('[a-z0-9][a-z0-9-]*', name):
        raise ValueError('Use the folder name of a model in library/models')
    folder = LIBRARY/name
    if not (folder/'model.json').exists():
        have = ' '.join(sorted(p.parent.name for p in LIBRARY.glob('*/model.json')))
        raise ValueError(f'No model called {name}. The library has: {have}')
    info = json.loads((folder/'model.json').read_text(encoding='utf-8'))
    v, f, names = read_obj(folder/info['mesh'])
    v = v*info.get('scale', 1)
    if info.get('up', 'z') == 'y':
        v = v[:, [0, 2, 1]]*[1, -1, 1]
    missing = set(names)-set(info['materials'])
    if missing:
        raise ValueError(f'{name}: materials without a color: {sorted(missing)}')
    paint = np.array([[*info['materials'][n]['color'], info['materials'][n].get('gloss', 0)] for n in names], float)
    sha = hashlib.sha256((folder/info['mesh']).read_bytes()).hexdigest()
    return v[f], paint, dict(info, sha256=sha)


def place(items):
    """Renderer rows for a list of {name, east, north, az, scale}. Floats: 9 corners, color, gloss, anchor."""
    rows, used = [], []
    for m in items:
        tri, paint, info = load(m['name'])
        a, k = radians(m.get('az', 0)), m.get('scale', 1)
        turn = np.array([[cos(a), sin(a), 0], [-sin(a), cos(a), 0], [0, 0, 1]])
        x, y = m.get('east', 0.), m.get('north', 0.)
        q = tri*k@turn.T+[x, y, m.get('up', 0.)]
        rows.append(np.concatenate((q.reshape(len(q), 9), paint, np.tile([x, y], (len(q), 1))), 1))
        size = (tri.max((0, 1))-tri.min((0, 1)))*k
        used.append(dict(name=m['name'], triangles=len(q), size_m=[round(float(s), 2) for s in size],
                         credit=info['credit'], license=info['license'], sha256=info['sha256']))
    return np.concatenate(rows).astype('f') if rows else np.zeros((0, 15), 'f'), used
