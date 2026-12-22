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
    if info['mesh'].endswith('.npz'):
        with np.load(folder/info['mesh'], allow_pickle=False) as p:
            v, f, names = p['low']+p['corner']/65535*p['size'], p['faces'], p['names'][p['material']]
    else:
        v, f, names = read_obj(folder/info['mesh'])
    v = v*info.get('scale', 1)
    if info.get('up', 'z') == 'y':
        v = v[:, [0, 2, 1]]*[1, -1, 1]
    missing = set(names)-set(info['materials'])
    if missing:
        raise ValueError(f'{name}: materials without a color: {sorted(missing)}')
    look = {k: [*np.array(m['color'])*(picture(name, m['image']).mean((0, 1)) if 'image' in m else 1), m.get('gloss', 0)] for k, m in info['materials'].items()}
    paint = np.array([look[n] for n in names], float)
    sha = hashlib.sha256((folder/info['mesh']).read_bytes()).hexdigest()
    return v[f], paint, dict(info, sha256=sha)


@lru_cache(64)
def picture(name, file):
    """Picture of a model in linear light."""
    a = pixels(name, file)/255
    return np.where(a <= .04045, a/12.92, ((a+.055)/1.055)**2.4)


def pixels(name, file):
    from PIL import Image
    with Image.open(LIBRARY/name/file) as im:
        return np.asarray(im.convert('RGB'))


def dress(items, rows):
    """Smooth normals and pictures for the rows of place. Returns rows, skin rows and images, or None.

    A skin row holds 9 floats of corner normals, 6 of texture coordinates and the image number, -1 for none.
    With a picture the color of the row becomes a factor on it.
    """
    rows, skins, images, start = rows.copy(), [], [], 0
    if not any(load(m['name'])[2]['mesh'].endswith('.npz') for m in items):
        return None
    for m in items:
        info = load(m['name'])[2]
        n = len(load(m['name'])[0])
        skin = np.zeros((n, 16), 'f')
        skin[:, 15] = -1
        if info['mesh'].endswith('.npz'):
            with np.load(LIBRARY/m['name']/info['mesh'], allow_pickle=False) as p:
                f, names = p['faces'], p['names']
                a = radians(m.get('az', 0))
                turn = np.array([[cos(a), sin(a), 0], [-sin(a), cos(a), 0], [0, 0, 1]])
                skin[:, :9] = (p['normal'][f]/127@turn.T).reshape(n, 9)
                skin[:, 9:15] = (p['uv'][f]/4096).reshape(n, 6)
                for i, k in enumerate(names):
                    q = info['materials'][str(k)]
                    if 'image' in q:
                        mine = p['material'] == i
                        skin[mine, 15] = len(images)
                        rows[start:start+n][mine, 9:12] = q['color']
                        images.append(pixels(m['name'], q['image']))
        skins.append(skin)
        start += n
    return rows, np.concatenate(skins), images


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
