"""Plate models of irregular bodies, read straight from SPICE DSK type 2 files."""
from functools import lru_cache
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


def _corners(d, online):
    v, t, _ = _cached(d['shape']['url'], online)
    return v[t[:, 0]], v[t[:, 1]], v[t[:, 2]]


@lru_cache(2)
def _cached(url, online):
    return plates(url, online)


def _spin(d):
    rate = d['spin']['meridian']
    return np.radians(rate[1])/86400 if isinstance(rate, list) else 0.


def pull(v, t, at, gm):
    """Attraction of a uniform polyhedron at a point outside it, Werner and Scheeres 1997, summed plate by plate."""
    a, b, c = v[t[:, 0]], v[t[:, 1]], v[t[:, 2]]
    volume = np.einsum('ij,ij->i', a, np.cross(b, c)).sum()/6
    ra, rb, rc = a-at, b-at, c-at
    normal = np.cross(rb-ra, rc-ra)
    size = np.linalg.norm(normal, axis=1)
    keep = size > 0
    ra, rb, rc, normal = ra[keep], rb[keep], rc[keep], normal[keep]/size[keep, None]
    la, lb, lc = (np.linalg.norm(x, axis=1) for x in (ra, rb, rc))
    dot = lambda x, y: np.einsum('ij,ij->i', x, y)
    solid = 2*np.arctan2(dot(ra, np.cross(rb, rc)), la*lb*lc+la*dot(rb, rc)+lb*dot(rc, ra)+lc*dot(ra, rb))
    weight = -dot(normal, ra)*solid
    for x, y, lx, ly in ((ra, rb, la, lb), (rb, rc, lb, lc), (rc, ra, lc, la)):
        edge = y-x
        long = np.linalg.norm(edge, axis=1)
        out = np.cross(edge/long[:, None], normal)
        weight += dot(out, x)*np.log((lx+ly+long)/np.maximum(lx+ly-long, 1e-15))
    return -gm/volume*(weight[:, None]*normal).sum(0)


@lru_cache(8)
def _stand(key, url, gm, spin, lat, east, online):
    v, t, _ = _cached(url, online)
    p, q = np.radians(lat), np.radians(east)
    ray = np.array([np.cos(p)*np.cos(q), np.cos(p)*np.sin(q), np.sin(p)])
    pos = ray*surface_radius(v, t, ray)
    # The point sits a little above its plate, where the formula has no singular edge.
    g = pull(v, t, pos+ray*1e-3*np.linalg.norm(pos), gm)
    if g@ray > 0:
        raise ValueError('The shape model gives no attraction here. Check its units and orientation')
    up = -(g+spin**2*pos*[1, 1, 0])
    up /= np.linalg.norm(up)
    side = np.cross([0., 0., 1.], up)
    side /= max(np.linalg.norm(side), 1e-12)
    return pos, np.array([side, np.cross(up, side), up])


def stand(d, lat, east, online=False):
    """Point on the surface of a small body, in km, and its east, north, up against local gravity.

    Up is where a plumb line points. On a long body such as Eros it leans far from the line through
    the center. Gravity assumes uniform density and includes the centrifugal force.
    """
    return _stand(d['key'], d['shape']['url'], d['shape']['gm_km3s2'], _spin(d), float(lat), float(east), online)


def sites(d, lats, easts, online=False):
    """Positions and verticals for a whole grid, quickly, from 6000 equal masses inside the body."""
    if lats.size == 1:
        pos, enu = stand(d, lats.flat[0], easts.flat[0], online)
        return np.broadcast_to(pos, (*lats.shape, 3)), np.broadcast_to(enu[2], (*lats.shape, 3))
    a, b, c = _corners(d, online)
    part = np.einsum('ij,ij->i', a, np.cross(b, c))
    r = np.random.default_rng(1)
    pick = r.choice(len(a), 6000, p=abs(part)/abs(part).sum())
    w = -np.log(r.random((6000, 4)))
    w /= w.sum(1, keepdims=True)
    mass = (w[:, :1]*a[pick]+w[:, 1:2]*b[pick]+w[:, 2:3]*c[pick])
    sign = np.sign(part[pick])/np.sign(part[pick]).sum()
    p, q = np.radians(lats), np.radians(easts)
    ray = np.stack([np.cos(p)*np.cos(q), np.cos(p)*np.sin(q), np.sin(p)], -1)
    # The outermost corner near each ray is close enough for choosing a site.
    corner = a[::max(1, len(a)//20000)]
    far = np.linalg.norm(corner, axis=1)
    unit = corner/far[:, None]
    radius = np.array([[far[np.argmax(unit@x)] for x in row] for row in ray])
    pos = ray*radius[..., None]
    soft = (.1*far.mean())**2
    up = np.empty_like(pos)
    for i, row in enumerate(pos):
        gap = row[:, None]-mass
        pull = (gap*(sign/((gap**2).sum(-1)+soft)**1.5)[..., None]).sum(1)*d['shape']['gm_km3s2']
        up[i] = pull-_spin(d)**2*row*[1, 1, 0]
    return pos, up/np.linalg.norm(up, axis=-1, keepdims=True)
