"""Blocks strewn over the plate model of a small body, for the sizes its shape model leaves out.

Numbers and sizes follow counts from spacecraft pictures, given in body.json as `shape.blocks`:
`per_km2` blocks larger than `size_m`, with `slope` as the power of the size. Below the size that
the counts are complete to, a flatter power is used, because extrapolating the steep one would
bury the whole surface. Where each block lies and how it looks is random.
"""
from functools import lru_cache

import numpy as np

SHALLOW = 2.6


@lru_cache(None)
def ball(times):
    """Vertices and triangles of an even ball: an icosahedron split so many times."""
    g = (1+5**.5)/2
    v = [np.array(p, float) for p in ((-1, g, 0), (1, g, 0), (-1, -g, 0), (1, -g, 0), (0, -1, g), (0, 1, g), (0, -1, -g), (0, 1, -g), (g, 0, -1), (g, 0, 1), (-g, 0, -1), (-g, 0, 1))]
    f = [(0, 11, 5), (0, 5, 1), (0, 1, 7), (0, 7, 10), (0, 10, 11), (1, 5, 9), (5, 11, 4), (11, 10, 2), (10, 7, 6), (7, 1, 8),
         (3, 9, 4), (3, 4, 2), (3, 2, 6), (3, 6, 8), (3, 8, 9), (4, 9, 5), (2, 4, 11), (6, 2, 10), (8, 6, 7), (9, 8, 1)]
    for _ in range(times):
        middle, out = {}, []
        def half(a, b):
            k = min(a, b), max(a, b)
            if k not in middle:
                middle[k] = len(v)
                v.append(v[a]/np.linalg.norm(v[a])+v[b]/np.linalg.norm(v[b]))
            return middle[k]
        for a, b, c in f:
            x, y, z = half(a, b), half(b, c), half(c, a)
            out += [(a, x, z), (b, y, x), (c, z, y), (x, y, z)]
        f = out
    v = np.array(v)
    return v/np.linalg.norm(v, axis=1, keepdims=True), np.array(f)


def stones(count, times, rng):
    """Broken blocks of size one: balls cut by random planes, longer than high."""
    v, f = ball(times)
    planes = rng.normal(size=(count, 14, 3))
    planes /= np.linalg.norm(planes, axis=2, keepdims=True)
    depth = rng.uniform(.5, .97, (count, 14))
    out = np.repeat(v[None], count, 0)
    for k in range(14):  # Press everything beyond a plane onto it. That gives flat faces and edges.
        over = np.maximum(np.einsum('nvi,ni->nv', out, planes[:, k])-depth[:, k, None], 0)
        out -= over[..., None]*planes[:, k, None]
    # Chips and hollows, so that no face stays perfectly flat.
    bump = rng.normal(size=(count, 5, 3))*2.2
    phase = rng.uniform(0, 6.28, (count, 5))
    out *= 1+.045*np.sin(np.einsum('nvi,nki->nvk', out, bump)*1.6+phase[:, None]).sum(2, keepdims=True)
    out *= .5/np.abs(out).max((1, 2))[:, None, None]
    out *= np.stack([np.ones(count), rng.uniform(.65, .95, count), rng.uniform(.5, .85, count)], 1)[:, None]
    return out, f


def sizes(blocks, area_km2, smallest, rng):
    """Block sizes in meters, largest first."""
    d, n, a = blocks['size_m'], blocks['per_km2']*area_km2, blocks['slope']
    many = n*(d/smallest)**SHALLOW if smallest < d else n*(d/smallest)**a
    u = np.sort(rng.uniform(size=rng.poisson(many)))*many
    return np.minimum(np.where(u < n, d*(np.maximum(u, 1e-9)/n)**(-1/a), d*(np.maximum(u, 1e-9)/n)**(-1/SHALLOW)), blocks.get('largest_m', 1e9))


def strew(v, t, blocks, eye, pole, smallest, seed=1):
    """Corners, corner normals and brightness of the triangles of all blocks that a camera at `eye` can see. Meters."""
    rng = np.random.default_rng(seed)
    f = v[t]
    n = np.cross(f[:, 1]-f[:, 0], f[:, 2]-f[:, 0])
    area = np.linalg.norm(n, axis=1)/2
    n /= np.maximum(2*area[:, None], 1e-12)
    center = v.mean(0)
    out = f.mean(1)-center
    # Fine material has gathered in the low valleys around the equator. Blocks lie on the highlands.
    high = np.abs(out@pole)/np.linalg.norm(out, axis=1)
    share = area*(.35+1.3*high)
    share *= area.sum()/share.sum()
    d = sizes(blocks, area.sum()/1e6, smallest, rng)
    where = rng.choice(len(t), len(d), p=share/share.sum())
    a, b = rng.uniform(size=(2, len(d)))
    a, b = np.where(a+b > 1, 1-a, a), np.where(a+b > 1, 1-b, b)
    at = f[where, 0]+a[:, None]*(f[where, 1]-f[where, 0])+b[:, None]*(f[where, 2]-f[where, 0])
    seen = np.einsum('ij,ij->i', n[where], eye-at) > -.25*np.linalg.norm(eye-at, axis=1)
    corners, normals, tones = [], [], []
    for times, pick in ((2, seen & (d >= 5*smallest)), (1, seen & (d < 5*smallest))):
        m = int(pick.sum())
        if not m:
            continue
        shape, faces = stones(m, times, rng)
        up, turn = n[where[pick]], rng.uniform(0, 2*np.pi, m)
        side = np.cross(up, np.where(np.abs(up[:, :1]) < .8, [[1., 0, 0]], [[0, 1., 0]]))
        side /= np.linalg.norm(side, axis=1, keepdims=True)
        x = side*np.cos(turn)[:, None]+np.cross(up, side)*np.sin(turn)[:, None]
        z = up+.35*rng.normal(size=(m, 3))
        z -= x*np.einsum('ij,ij->i', x, z)[:, None]
        z /= np.linalg.norm(z, axis=1, keepdims=True)
        frame = np.stack([x, np.cross(z, x), z], 1)
        sunk = rng.uniform(.08, .42, m)
        p = np.einsum('nvi,nij->nvj', shape, frame)*d[pick][:, None, None]+(at[pick]+up*(.28-sunk)[:, None]*d[pick][:, None])[:, None]
        q = p[:, faces]
        w = np.cross(q[:, :, 1]-q[:, :, 0], q[:, :, 2]-q[:, :, 0])
        soft = np.zeros_like(p)
        for k in range(3):
            np.add.at(soft, (slice(None), faces[:, k]), w)
        # Half way between smooth and flat: worn edges, not round pebbles.
        flat = w/np.maximum(np.linalg.norm(w, axis=2, keepdims=True), 1e-12)
        soft /= np.maximum(np.linalg.norm(soft, axis=2, keepdims=True), 1e-12)
        corner = .45*soft[:, faces]+.55*flat[:, :, None]
        tones.append(np.repeat(rng.normal(1.04, .13, m), len(faces)))
        corners.append(q.reshape(-1, 3, 3))
        normals.append(corner.reshape(-1, 3, 3))
    if not corners:
        return np.zeros((0, 3, 3)), np.zeros((0, 3, 3)), np.zeros(0), 0
    return np.concatenate(corners), np.concatenate(normals), np.concatenate(tones), int(seen.sum())
