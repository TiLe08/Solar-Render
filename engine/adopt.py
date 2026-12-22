"""Turn a downloaded 3D model into a library entry: glTF (.glb), Wavefront OBJ or STL.

    python solar.py adopt rover.glb perseverance --length 3.0

Triangles, smooth normals and pictures are kept. Pictures are reduced to 1024 pixels. The result is
library/models/NAME with mesh.npz, the pictures and a model.json whose TODO lines need the source.
Files compressed with Draco need `python -m pip install DracoPy`.
"""
import io
import json
from pathlib import Path
import struct

import numpy as np
from PIL import Image

from engine.bundle import ROOT

LARGEST = 1024
KINDS = {5120: 'i1', 5121: 'u1', 5122: '<i2', 5123: '<u2', 5125: '<u4', 5126: '<f4'}
WIDTH = dict(SCALAR=1, VEC2=2, VEC3=3, VEC4=4, MAT4=16)


def _matrix(node):
    if 'matrix' in node:
        return np.array(node['matrix'], float).reshape(4, 4).T
    m = np.eye(4)
    x, y, z, w = node.get('rotation', [0, 0, 0, 1])
    m[:3, :3] = np.array([[1-2*(y*y+z*z), 2*(x*y-z*w), 2*(x*z+y*w)], [2*(x*y+z*w), 1-2*(x*x+z*z), 2*(y*z-x*w)],
                          [2*(x*z-y*w), 2*(y*z+x*w), 1-2*(x*x+y*y)]])*np.array(node.get('scale', [1, 1, 1]))
    m[:3, 3] = node.get('translation', [0, 0, 0])
    return m


def gltf(path):
    """Parts of a binary glTF file: vertices, triangles, normals, texture coordinates, material name."""
    raw = path.read_bytes()
    if raw[:4] != b'glTF':
        raise ValueError('Not a binary glTF file')
    n = struct.unpack('<I', raw[12:16])[0]
    j, binary = json.loads(raw[20:20+n]), raw[28+n:]
    if j.get('buffers', [{}])[0].get('uri'):
        raise ValueError('The model keeps its data in a separate file. Export it as one .glb')

    def view(i):
        v = j['bufferViews'][i]
        at = v.get('byteOffset', 0)
        return binary[at:at+v['byteLength']], v.get('byteStride')

    def accessor(i):
        a = j['accessors'][i]
        kind, width = np.dtype(KINDS[a['componentType']]), WIDTH[a['type']]
        if 'bufferView' not in a or 'sparse' in a:
            raise ValueError('Sparse glTF data is not supported')
        data, stride = view(a['bufferView'])
        stride = stride or kind.itemsize*width
        out = np.ndarray((a['count'], width), kind, data, a.get('byteOffset', 0), (stride, kind.itemsize)).copy()
        if a.get('normalized'):
            out = out/np.iinfo(kind).max
        return out

    parts, materials, pictures = [], {}, {}
    for i, m in enumerate(j.get('materials', [])):
        q = m.get('pbrMetallicRoughness', {})
        if 'KHR_materials_pbrSpecularGlossiness' in m.get('extensions', {}):
            s = m['extensions']['KHR_materials_pbrSpecularGlossiness']
            q = dict(baseColorFactor=s.get('diffuseFactor', [1]*4), baseColorTexture=s.get('diffuseTexture'), metallicFactor=0)
            q = {k: v for k, v in q.items() if v}
        shine = q.get('metallicFactor', 1.)*(1-q.get('roughnessFactor', 1.))
        out = dict(color=[round(float(min(1, c)), 4) for c in q.get('baseColorFactor', [.8]*3)[:3]], gloss=round(min(.38, .05+.6*shine), 2))
        if 'baseColorTexture' in q:
            texture = j['textures'][q['baseColorTexture']['index']]
            pictures[str(i)] = texture.get('source', texture.get('extensions', {}).get('EXT_texture_webp', {}).get('source'))
        materials[str(i)] = out
    images = {}
    for name, k in pictures.items():
        if k is not None and 'bufferView' in j['images'][k]:
            images[name] = (k, Image.open(io.BytesIO(view(j['images'][k]['bufferView'])[0])))

    def walk(k, above):
        node = j['nodes'][k]
        m = above@_matrix(node)
        if 'mesh' in node:
            for q in j['meshes'][node['mesh']]['primitives']:
                if q.get('mode', 4) != 4:
                    continue
                at = q['attributes']
                packed = q.get('extensions', {}).get('KHR_draco_mesh_compression')
                if packed:
                    try:
                        import DracoPy
                    except ImportError:
                        raise ValueError('This file is compressed. Run: python -m pip install DracoPy') from None
                    d = DracoPy.decode(view(packed['bufferView'])[0])
                    v, f, normal, uv = np.array(d.points), np.array(d.faces), d.normals, d.tex_coord
                    normal = None if normal is None or not len(normal) else np.array(normal)
                    uv = None if uv is None or not len(uv) else np.array(uv)
                else:
                    v = accessor(at['POSITION'])
                    f = accessor(q['indices']).reshape(-1, 3) if 'indices' in q else np.arange(len(v)).reshape(-1, 3)
                    normal = accessor(at['NORMAL']) if 'NORMAL' in at else None
                    uv = accessor(at['TEXCOORD_0']) if 'TEXCOORD_0' in at else None
                v = v@m[:3, :3].T+m[:3, 3]
                if normal is not None:
                    normal = normal@np.linalg.inv(m[:3, :3])
                parts.append((v, f.astype(int), normal, uv, str(q.get('material', 'default'))))
        for c in node.get('children', []):
            walk(c, m)
    for k in j['scenes'][j.get('scene', 0)]['nodes']:
        walk(k, np.eye(4))
    materials.setdefault('default', dict(color=[.5]*3, gloss=.05))
    # The standard puts the front of a model at +z. Here it is +y.
    return [(v*[-1, 1, -1], f, None if n is None else n*[-1, 1, -1], uv, m) for v, f, n, uv, m in parts], materials, images, 'y'


def stl(path):
    raw = path.read_bytes()
    count = struct.unpack('<I', raw[80:84])[0] if len(raw) > 84 else 0
    if len(raw) != 84+50*count:
        raise ValueError('Only binary STL files are supported')
    a = np.frombuffer(raw, np.dtype([('n', '<f4', 3), ('v', '<f4', (3, 3)), ('x', '<u2')]), count, 84)
    return [(a['v'].reshape(-1, 3), np.arange(3*count).reshape(-1, 3), None, None, 'default')], dict(default=dict(color=[.5]*3, gloss=.05)), {}, 'z'


def obj(path):
    from engine import models
    v, f, names = models.read_obj(path)
    names = np.array(names)
    return ([(v, f[names == k], None, None, str(k)) for k in dict.fromkeys(names)],
            {str(k): dict(color=[.5]*3, gloss=.05) for k in dict.fromkeys(names)}, {}, 'y')


def smooth(v, f, limit=40.):
    """Corner normals that round off edges flatter than the limit and keep sharper ones."""
    a = np.cross(v[f[:, 1]]-v[f[:, 0]], v[f[:, 2]]-v[f[:, 0]])
    unit = a/np.maximum(np.linalg.norm(a, axis=1, keepdims=True), 1e-30)
    _, weld = np.unique(np.round(v/max(np.ptp(v, 0).max(), 1e-9)*1e5).astype(int), axis=0, return_inverse=True)
    corner = weld.reshape(-1)[f].reshape(-1)
    face = np.repeat(np.arange(len(f)), 3)
    order = np.argsort(corner, kind='stable')
    start = np.flatnonzero(np.r_[True, np.diff(corner[order]) > 0])
    size = np.diff(np.r_[start, len(order)])
    out = unit[face].copy()
    for n in np.unique(size):
        if 1 < n <= 64:
            idx = order[start[size == n][:, None]+np.arange(n)]
            u, w = unit[face[idx]], a[face[idx]]
            near = np.einsum('gik,gjk->gij', u, u) > np.cos(np.radians(limit))
            out[idx] = np.einsum('gij,gjk->gik', near.astype(float), w)
    return (out/np.maximum(np.linalg.norm(out, axis=1, keepdims=True), 1e-30)).reshape(-1, 3, 3)


def describe(info):
    """model.json with one line per entry, short enough to read."""
    rows = [f' {json.dumps(k)}: '+(json.dumps(v, ensure_ascii=False) if k != 'materials' else '{\n'+',\n'.join(f'  {json.dumps(a)}: {json.dumps(b)}' for a, b in v.items())+'\n }')
            for k, v in info.items()]
    return '{\n'+',\n'.join(rows)+'\n}\n'


def adopt(source, name, length=None, turn=0., up=None, most=400000):
    source = Path(source)
    reader = {'.glb': gltf, '.stl': stl, '.obj': obj}.get(source.suffix.lower())
    if not reader:
        raise ValueError('Use a .glb, .stl or .obj file')
    parts, materials, images, axis = reader(source)
    tri, normal, uv, which = [], [], [], []
    keys = list(dict.fromkeys(p[4] for p in parts))
    for v, f, n, t, m in parts:
        q = v[f]
        size = np.linalg.norm(np.cross(q[:, 1]-q[:, 0], q[:, 2]-q[:, 0]), axis=1)
        keep = size > 0
        f = f[keep]
        tri.append(v[f])
        normal.append(n[f] if n is not None else smooth(v, f))
        uv.append(t[f] if t is not None else np.zeros((len(f), 3, 2)))
        which.append(np.full(len(f), keys.index(m)))
    tri, normal, uv, which = (np.concatenate(x) for x in (tri, normal, uv, which))
    if len(tri) > most:
        raise ValueError(f'{len(tri)} triangles. Reduce the model to {most}')
    if (up or axis) == 'y':
        tri, normal = (x[..., [0, 2, 1]]*[1, -1, 1] for x in (tri, normal))
    c, s = np.cos(np.radians(turn)), np.sin(np.radians(turn))
    spin = np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]])
    tri, normal = tri@spin.T, normal@spin.T
    lo, hi = tri.min((0, 1)), tri.max((0, 1))
    scale = length/max(hi[:2]-lo[:2]) if length else 1.
    tri = (tri-[*(lo+hi)[:2]/2, lo[2]])*scale
    # Two bytes per coordinate: 0.05 mm steps on a rover.
    lo, size = tri.min((0, 1)), np.maximum(np.ptp(tri, axis=(0, 1)), 1e-9)
    rows = np.concatenate([np.round((tri-lo)/size*65535), np.round(np.clip(normal/np.maximum(np.linalg.norm(normal, axis=-1, keepdims=True), 1e-9), -1, 1)*127),
                           np.round((uv-np.floor(uv.min(1, keepdims=True)))*4096)], -1).astype(int)
    unique, index = np.unique(rows.reshape(-1, 8), axis=0, return_inverse=True)
    folder = ROOT/'library/models'/name
    if (folder/'model.json').exists():
        raise ValueError(f'library/models/{name} exists already')
    folder.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(folder/'mesh.npz', low=lo, size=size, corner=unique[:, :3].astype('u2'), normal=unique[:, 3:6].astype('i1'),
                        uv=unique[:, 6:].astype('i4'), faces=index.reshape(-1, 3).astype('u4'), material=which.astype('u1'), names=np.array(keys))
    done, used = {}, {}
    for k in keys:
        m = dict(materials[k])
        if k in images:
            number, im = images[k]
            if number not in done:
                im = im.convert('RGB')
                im.thumbnail((LARGEST, LARGEST), Image.Resampling.LANCZOS)
                done[number] = f'image{len(done)}.jpg'
                im.save(folder/done[number], quality=85)
            m['image'] = done[number]
        used[k] = m
    info = dict(title='TODO', mesh='mesh.npz', size_m=[round(float(x), 2) for x in size], materials=used, source='TODO address of the page', credit='TODO',
                license='TODO SPDX name or terms, must allow redistribution', accuracy='TODO what is exact and what is simplified')
    (folder/'model.json').write_text(describe(info), encoding='utf-8')
    total = sum(p.stat().st_size for p in folder.iterdir())
    return f'{len(tri)} triangles, {size[0]:.2f} x {size[1]:.2f} x {size[2]:.2f} m, {len(done)} pictures, {total/1e6:.1f} MB'
