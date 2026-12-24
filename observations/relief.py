"""Fine surface for shape models that are coarser than the picture, and whole shapes for moons nobody has resolved.

A model made from telescope pictures or light curves has a few thousand facets, each several kilometers
wide. Drawn as it is, it looks like a cut gem, and smoothed it looks like soap. Here the facets are first
rounded without moving the measured corners, then craters and rough ground are added that are SMALLER than what
was measured. All of that small relief is invented. It follows crater counts, not pictures of this body, and it
is the same in every scene, from the ground and from far away.

`shape.relief` in body.json:
    craters     share of the crater density at which each new crater erases an old one (0 to 1)
    largest_km  diameter of the largest invented crater, at most the resolution of the shape model
    rough       height of the uneven ground between craters, 1 as on large asteroids
    seed        another number gives other craters

`shape.invented` replaces a model that does not exist: `radii_km` and `seed`.
"""
from functools import lru_cache
import json

import numpy as np
from scipy import sparse
from scipy.spatial import cKDTree

LIMIT = 3_000_000  # Triangles. More than this does not fit into the memory of a small computer.


def ball(times):
    from engine.rubble import ball as even
    return even(times)


def invented(radii_km, seed):
    """An irregular body with given half axes: a ball with swells and a few wide hollows, as large impacts leave them."""
    rng = np.random.default_rng(seed)
    v, t = ball(3)
    r = np.ones(len(v))
    for k in range(4):  # Broad swells.
        turn = rng.normal(size=(6, 3))*(1.1+.8*k)
        r += (.10/(1+k)*np.sin(v@turn.T+rng.uniform(0, 6.28, 6))).sum(1)
    for _ in range(4):  # Wide hollows where large impacts took a piece away.
        n = rng.normal(size=3)
        n /= np.linalg.norm(n)
        wide = rng.uniform(.45, .8)
        apart = np.arccos(np.clip(v@n, -1, 1))/wide
        r -= rng.uniform(.10, .22)*wide*np.exp(-(apart**4))
    v = v*r[:, None]
    v -= v.mean(0)
    size = (v.max(0)-v.min(0))/2
    return (v-(v.max(0)+v.min(0))/2)/size*np.asarray(radii_km, float), t


def split(v, t):
    """One step of Loop's subdivision of a closed mesh: four triangles for each one, on a smooth surface."""
    n = len(v)
    pair = np.sort(np.concatenate((t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]])), 1)
    keys, inverse, count = np.unique(pair[:, 0]*np.int64(n)+pair[:, 1], return_inverse=True, return_counts=True)
    a, b = keys//n, keys % n
    m = len(keys)
    # Opposite corners of the triangles on both sides of an edge.
    far = np.concatenate((t[:, 2], t[:, 0], t[:, 1]))
    if (count != 2).any():
        raise ValueError('The shape model is not a closed surface')
    other = np.zeros((m, v.shape[1]))
    np.add.at(other, inverse, v[far])
    middle = 3/8*(v[a]+v[b])+other/8
    link = sparse.coo_matrix((np.ones(2*m), (np.concatenate((a, b)), np.concatenate((b, a)))), (n, n)).tocsr()
    degree = np.asarray(link.sum(1)).ravel()
    beta = (5/8-(3/8+np.cos(2*np.pi/np.maximum(degree, 1))/4)**2)/np.maximum(degree, 1)
    old = v*(1-degree*beta)[:, None]+(link@v)*beta[:, None]
    e = inverse.reshape(3, -1).T+n
    return np.concatenate((old, middle)), np.concatenate((np.stack([t[:, 0], e[:, 0], e[:, 2]], 1), np.stack([t[:, 1], e[:, 1], e[:, 0]], 1),
                                                          np.stack([t[:, 2], e[:, 2], e[:, 1]], 1), e))


def limit(v, t):
    """Where the corners of a mesh end up after endless subdivision."""
    n = len(v)
    link = sparse.coo_matrix((np.ones(3*len(t)), (t.ravel(), t[:, [1, 2, 0]].ravel())), (n, n)).tocsr()
    link = ((link+link.T) > 0).astype(float)
    degree = np.asarray(link.sum(1)).ravel()
    beta = (5/8-(3/8+np.cos(2*np.pi/degree)/4)**2)/degree
    share = 1/(3/(8*beta)+degree)
    return v*(1-degree*share)[:, None]+(link@v)*share[:, None]


def rounded(v, t, times):
    """A smooth surface through the corners of a coarse model."""
    w = v.copy()
    for _ in range(4):  # Push the control points out until the smooth surface meets the measured corners.
        w += .8*(v-limit(w, t))
    for _ in range(times):
        w, t = split(w, t)
    return w, t


def normals(v, t):
    f = v[t]
    n = np.cross(f[:, 1]-f[:, 0], f[:, 2]-f[:, 0])
    out = np.stack([np.bincount(t.ravel(), np.repeat(n[:, k], 3), len(v)) for k in range(3)], 1)
    return out/np.maximum(np.linalg.norm(out, axis=1, keepdims=True), 1e-30)


def even(v, t, longest):
    """Halve every edge that is longer than this, again and again. Long thin facets become triangles of equal size."""
    n = normals(v, t)
    while True:
        pair = np.sort(np.stack((t, t[:, [1, 2, 0]]), 2), 2)
        cut = np.linalg.norm(v[pair[:, :, 0]]-v[pair[:, :, 1]], axis=2) > longest
        if not cut.any():
            return v, t
        keys, inverse = np.unique(pair[cut][:, 0]*np.int64(len(v))+pair[cut][:, 1], return_inverse=True)
        a, b = keys//len(v), keys % len(v)
        # The middle of an edge lies on the curve that meets both ends at a right angle to their normals.
        d = v[b]-v[a]
        middle = (v[a]+v[b])/2-((d*n[a]).sum(1)[:, None]*n[a]-(d*n[b]).sum(1)[:, None]*n[b])/8
        m = np.zeros(t.shape, np.int64)
        m[cut] = inverse+len(v)
        parts = [t[~cut.any(1)]]
        for k in range(3):  # Turn each triangle so that the pattern of its cut edges starts at the first.
            q, w = np.roll(t, -k, 1), np.roll(m, -k, 1)
            one = (w[:, 0] > 0) & (w[:, 1] == 0) & (w[:, 2] == 0)
            x, y, z, e = *q[one].T, w[one, 0]
            parts += [np.stack((x, e, z), 1), np.stack((e, y, z), 1)]
            two = (w[:, 0] > 0) & (w[:, 1] > 0) & (w[:, 2] == 0)
            x, y, z, e, f = *q[two].T, w[two, 0], w[two, 1]
            parts += [np.stack((e, y, f), 1), np.stack((x, e, f), 1), np.stack((x, f, z), 1)]
        full = cut.all(1)
        x, y, z, e, f, g = *t[full].T, *m[full].T
        parts += [np.stack(c, 1) for c in ((x, e, g), (e, y, f), (g, f, z), (e, f, g))]
        mean = n[a]+n[b]
        v, n = np.concatenate((v, middle)), np.concatenate((n, mean/np.linalg.norm(mean, axis=1, keepdims=True)))
        t = np.concatenate(parts)


def _lattice(i, j, k, seed):
    h = (i.astype(np.int64)*73856093 ^ j.astype(np.int64)*19349663 ^ k.astype(np.int64)*83492791 ^ seed*2654435761) & 0xffffffff
    h = ((h ^ (h >> 16))*0x45d9f3b) & 0xffffffff
    h = ((h ^ (h >> 16))*0x45d9f3b) & 0xffffffff
    return ((h ^ (h >> 16)) & 0xffffff)/8388608.-1


def noise(p, seed):
    """Smooth random values around 0 with one bump per unit of length."""
    i = np.floor(p).astype(int)
    f = p-i
    f = f*f*f*(f*(f*6-15)+10)
    out = np.zeros(len(p))
    for c in range(8):
        a, b, d = c & 1, c >> 1 & 1, c >> 2
        w = (f[:, 0] if a else 1-f[:, 0])*(f[:, 1] if b else 1-f[:, 1])*(f[:, 2] if d else 1-f[:, 2])
        out += w*_lattice(i[:, 0]+a, i[:, 1]+b, i[:, 2]+d, seed)
    return out


def craters(base, tri, p, spacing, share, largest, seed):
    """Height in km at the points p from impact craters down to three times their spacing."""
    f = base[tri]
    area = np.linalg.norm(np.cross(f[:, 1]-f[:, 0], f[:, 2]-f[:, 0]), axis=1)/2
    z, tree = np.zeros(len(p)), cKDTree(p)
    size, octave = largest, 0
    while size > 3*spacing:
        # Every class has its own dice, so that a finer mesh adds small craters and keeps the large ones.
        rng = np.random.default_rng([seed, octave])
        # Counts of surfaces in equilibrium: 0.1/D^2 larger than D per area, here between half and full size.
        # Two and a half times as many are laid down, because most of them are worn beyond recognition.
        many = rng.poisson(.25*share*area.sum()*3/size**2)
        where = rng.choice(len(tri), many, p=area/area.sum())
        a, b = rng.uniform(size=(2, many))
        a, b = np.where(a+b > 1, 1-a, a), np.where(a+b > 1, 1-b, b)
        center = f[where, 0]+a[:, None]*(f[where, 1]-f[where, 0])+b[:, None]*(f[where, 2]-f[where, 0])
        radius = .25*size/np.sqrt(1-.75*rng.uniform(size=many))
        age = np.sort(rng.uniform(size=many)**.42)[::-1]
        lean = rng.uniform(0, 6.28, (many, 3))
        center = p[tree.query(center)[1]]
        near = tree.query_ball_point(center, 2.4*radius, workers=-1)
        for c, r0, old, turn, pick in zip(center, radius, age, lean, near):
            pick = np.asarray(pick)
            q = (p[pick]-c)/r0
            r = np.sqrt((q*q).sum(1))
            # No outline is a perfect circle. Wear makes it less so.
            r = r*(1+(.03+.07*old)*(np.sin(1.7*q[:, 0]+turn[0])*np.sin(2.1*q[:, 1]+turn[1])+.6*np.sin(3.9*q[:, 2]+turn[2])))
            wear = np.clip((old-.12)/.88, 0, 1)**.8
            deep, rim = r0*(.31-.25*wear), r0*(.06-.053*wear)
            bowl = np.maximum(-deep+(deep+rim)*np.minimum(r, 1)**(2+wear), -.88*deep)
            apron = rim*np.maximum(r, 1)**-3.*np.clip((2.4-r)/1.1, 0, 1)
            soft = .03+.24*wear
            inside = np.clip((1+soft-r)/(2*soft), 0, 1)
            inside = inside*inside*(3-2*inside)
            fade = np.clip((1.5-r)/.55, 0, 1)
            # A crater wipes out what is smaller than itself, and lies on the slope of what is larger.
            old_z = z[pick]
            tilt = np.column_stack((np.ones(len(q)), q))
            slope = tilt@np.linalg.solve(tilt.T@tilt+1e-3*np.eye(4)*len(q), tilt.T@old_z)
            z[pick] = slope+(old_z-slope)*(1-(1-.7*wear)*fade*fade*(3-2*fade))+apron*(1-inside)+bowl*inside
        size /= 2
        octave += 1
    return z


def detailed(v, t, relief, edge_km):
    """The model with triangles of about edge_km, rounded and covered with invented small relief."""
    f = v[t]
    area = np.linalg.norm(np.cross(f[:, 1]-f[:, 0], f[:, 2]-f[:, 0]), axis=1).sum()/2
    edge_km = max(edge_km, float(np.sqrt(2.31*area/(.7*LIMIT))))
    times = 0
    while times < 3 and np.sqrt(2.31*area/(len(t)*4**times)) > 1.7*edge_km:
        times += 1
    p, fine = even(*rounded(v, t, times), 1.4*edge_km)
    out, spacing = normals(p, fine), float(np.sqrt(2.31*area/len(fine)))
    seed, largest = relief.get('seed', 1), relief['largest_km']
    z = craters(v, t, p, spacing, relief.get('craters', .6), largest, seed)
    wave, k = 1.6*largest, 0
    while wave > 2*spacing:
        # Each wave length has its own axes. Otherwise the ground shows a faint weave.
        turn = np.linalg.qr(np.random.default_rng([seed, 77, k]).normal(size=(3, 3)))[0]
        bump = noise(p@turn/wave+k*17.3, seed*31+k)
        # Long waves are gentle swells. Short ones are ridged, like ground churned by impacts.
        z += relief.get('rough', 1.)*wave*(.034*bump if k < 2 else .042*(.42-np.abs(bump)))
        wave /= 2.03
        k += 1
    return (p+z[:, None]*out), fine


def shade(v, t, relief):
    """Brightness of each triangle. Asteroids differ by a few percent from place to place. Where is invented."""
    p, size = v[t[:, 0]], relief['largest_km']
    return 1+.07*noise(p/(2.5*size), 901)+.06*noise(p/(.6*size), 902)+.05*noise(p/(.13*size), 903)


@lru_cache(2)
def _made(text, edge_km, online):
    from observations import shape
    d = json.loads(text)
    v, t, _ = shape.coarse(d, online)
    return detailed(v, t, d['shape']['relief'], edge_km)


def mesh(d, edge_km, online=False):
    """Detailed mesh of a body with `shape.relief`. The last two stay in memory."""
    return _made(json.dumps(dict(shape=d['shape']), sort_keys=True), round(float(edge_km), 4), online)
