"""Plate models of irregular bodies, read straight from SPICE DSK type 2 files."""
from math import floor
import struct

import numpy as np

from observations.remote import Remote


def _das(data):
    """Logical double and integer arrays of a DAS file."""
    end = {b'LTL-IEEE': '<', b'BIG-IEEE': '>'}.get(data[84:92])
    if data[:4] != b'DAS/' or end is None:
        raise ValueError('Not a DSK shape kernel')
    reserved, _, comments, _ = struct.unpack(end+'4i', data[68:84])
    record = reserved+comments+2
    parts = {1: [], 2: [], 3: []}
    count = {1: 1024, 2: 128, 3: 256}
    code = {2: 'f8', 3: 'i4'}
    while record:
        d = struct.unpack(end+'256i', data[1024*(record-1):1024*record])
        at, kind = record+1, d[8]
        for i, n in enumerate(d[9:]):
            if n == 0:
                break
            if i:
                kind = (kind % 3)+1 if n > 0 else (kind-2) % 3+1
            n = abs(n)
            if kind != 1:
                parts[kind].append(np.frombuffer(data, end+code[kind], n*count[kind], 1024*(at-1)))
            at += n
        record = d[1]
    return np.concatenate(parts[2]), np.concatenate(parts[3])


def plates(url, online=False):
    """Vertices in km and zero-based triangle indices, with provenance."""
    f = Remote(url, online)
    reals, ints = _das(f.read(0, f.size))
    link = ints[1]-1
    if link < 0 or ints[link+1] > 0:
        raise ValueError('Expected one shape segment in '+url)
    _, _, ibase, _, dbase, _, _, _ = ints[link:link+8]
    if reals[dbase+3] != 2:
        raise ValueError('Expected a type 2 plate model')
    nv, nt = ints[ibase:ibase+2]
    v = reals[dbase+34:dbase+34+3*nv].reshape(-1, 3).astype(float)
    t = ints[ibase+10:ibase+10+3*nt].reshape(-1, 3)-1
    if t.min() < 0 or t.max() >= nv:
        raise ValueError('Corrupt plate model')
    return v, t, f.provenance()


def surface_radius(v, t, direction):
    """Outermost radius of the shape along one direction from its center."""
    d = np.asarray(direction, float)/np.linalg.norm(direction)
    a = v[t[:, 0]]
    e, f = v[t[:, 1]]-a, v[t[:, 2]]-a
    h = np.cross(d, f)
    det = (e*h).sum(1)
    with np.errstate(divide='ignore', invalid='ignore'):
        inv = 1/det
        q = np.cross(-a, e)
        u, w = (-a*h).sum(1)*inv, (q@d)*inv
        r = (f*q).sum(1)*inv
    hit = (abs(det) > 1e-14) & (u >= -1e-9) & (w >= -1e-9) & (u+w <= 1+1e-9) & (r > 0)
    if not hit.any():
        raise ValueError('Direction misses the shape model')
    return float(r[hit].max())


def patch(v, t, origin, enu, n, spacing_km):
    """Height above the local tangent plane, in km, on an n by n east-north grid.

    Keeps the highest facet over each point, so an overhang appears as a cliff.
    """
    q = (v-origin)@enu.T/[spacing_km, spacing_km, 1]
    half = n//2
    q[:, :2] += half
    tri = q[t]
    normal = np.cross(tri[:, 1]-tri[:, 0], tri[:, 2]-tri[:, 0])
    keep = ((normal[:, 2] > 1e-12) & (tri[:, :, :2].max(1) >= 0).all(1) & (tri[:, :, :2].min(1) <= n-1).all(1))
    out = np.full((n, n), -np.inf)
    for p, m in zip(tri[keep], normal[keep]):
        x0, y0 = np.maximum(np.ceil(p[:, :2].min(0)-1e-9), 0).astype(int)
        x1, y1 = [min(n-1, floor(k+1e-9)) for k in p[:, :2].max(0)]
        if x1 < x0 or y1 < y0:
            continue
        x, y = np.meshgrid(np.arange(x0, x1+1), np.arange(y0, y1+1))
        inside = np.ones(x.shape, bool)
        for i in range(3):
            a, b = p[i], p[(i+1) % 3]
            inside &= (b[0]-a[0])*(y-a[1])-(b[1]-a[1])*(x-a[0]) >= -1e-9
        z = p[0, 2]-(m[0]*(x-p[0, 0])+m[1]*(y-p[0, 1]))/m[2]
        part = out[y0:y1+1, x0:x1+1]
        part[inside] = np.maximum(part, z)[inside]
    return out
