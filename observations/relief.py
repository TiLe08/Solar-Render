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
    depth, rim, wear   with history: how much deeper, higher at the rim and more worn craters are than in rock (1)
    history     true lays every crater down in the order of its age (engine/history.cpp). Young ones erase old ones
                of any size, so some places are full of small craters and others nearly bare, as on real asteroids

A shape file may carry `albedo`, one measured relative brightness per facet. It is used where it exists.

`shape.invented` replaces a model that does not exist: `radii_km` and `seed`.
"""
from functools import lru_cache
import json

import numpy as np
from scipy import sparse
from scipy.spatial import cKDTree

LIMIT = 3_000_000  # Triangles. More than this does not fit into the memory of a small computer.
MOST = 7_000_000  # The same for a view from space, where only the ground in the picture is fine.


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
    """Halve every edge that is longer than this, again and again. Long thin facets become triangles of equal size.

    `longest` is a length, or a function that takes places and normals and answers with a length for each.
    """
    n = normals(v, t)
    while True:
        pair = np.sort(np.stack((t, t[:, [1, 2, 0]]), 2), 2)
        cut = np.linalg.norm(v[pair[:, :, 0]]-v[pair[:, :, 1]], axis=2)
        cut = cut > (longest((v[t]+v[t[:, [1, 2, 0]]]).reshape(-1, 3)/2, (n[t]+n[t[:, [1, 2, 0]]]).reshape(-1, 3)/2).reshape(cut.shape) if callable(longest) else longest)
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


def scars(base, tri, smallest, share, largest, seed, finest):
    """Places, radii, wear and numbers of all craters between two sizes, oldest first. `finest` is the spacing of the ground on each facet.

    New craters come as 1/D^3, and one of diameter D is worn away after a time that grows with D. What is left is
    the 1/D^2 of surfaces full of craters. Its age follows from its wear, and that is the order they are laid down in.
    """
    f = base[tri]
    area = np.linalg.norm(np.cross(f[:, 1]-f[:, 0], f[:, 2]-f[:, 0]), axis=1)/2
    out, size, octave = [], largest, 0
    while size > smallest:
        # Each facet has its own dice, so that a close view shows the craters of the distant one, and more.
        for k in np.flatnonzero(finest < size/2.6):
            rng = np.random.default_rng([seed, octave, int(k)])
            many = rng.poisson(.25*share*area[k]*3/size**2)
            a, b, c, d, e = rng.uniform(size=(5, many))
            a, b = np.where(a+b > 1, 1-a, a), np.where(a+b > 1, 1-b, b)
            r = .25*size/np.sqrt(1-.75*c)
            place = f[k, 0]+a[:, None]*(f[k, 1]-f[k, 0])+b[:, None]*(f[k, 2]-f[k, 0])
            # Wear is fast at first and slow later, so most craters are shallow.
            out.append(np.column_stack((place, r, d**.55, np.floor(e*2**23), d*r)))
        size /= 2
        octave += 1
    out = np.concatenate(out) if out else np.zeros((0, 7))
    return out[np.argsort(-out[:, 6], kind='stable'), :6]


def lived(v, t, relief, edge_km, view=None):
    """The rounded model with its whole impact history. The last result holds two numbers for each corner:
    how fresh the ground is, and how far it leans from the smooth body, in degrees.

    `view` holds eye, axes (ahead, right, up), wide, high (half sizes of the frame as tangents) and pixel, all in the
    frame of the body. Then only the ground in the picture is fine: one triangle per pixel, down to edge_km.
    """
    f = v[t]
    area = np.linalg.norm(np.cross(f[:, 1]-f[:, 0], f[:, 2]-f[:, 0]), axis=1).sum()/2
    largest = relief['largest_km']
    if view:
        eye, (ahead, right, up) = np.array(view['eye']), np.array(view['axes'])

        def spacing(p, n):
            q = p-eye
            far = np.linalg.norm(q, axis=1)
            z = np.maximum(q@ahead, 1e-9)
            slack = 1.5*largest/3  # Ground just outside the frame still throws shadows into it.
            inside = (q@ahead > 0) & (abs(q@right) < view['wide']*z+slack) & (abs(q@up) < view['high']*z+slack)
            hidden = np.einsum('ij,ij->i', n, q) > .22*far
            fine = np.maximum(edge_km, view['pixel']*far)
            return np.where(inside & ~hidden, fine, np.where(hidden, 14, 5)*np.maximum(fine, .0004*largest))
    else:
        edge_km = max(edge_km, float(np.sqrt(2.31*area/(.7*LIMIT))))

        def spacing(p, n):
            return np.full(len(p), edge_km)
    # A close view of a wide landscape can ask for more triangles than the memory holds. Then all of them grow.
    p, fine = even(*rounded(v, t, 2), .02*np.sqrt(area))
    corner = p[fine]
    size = np.linalg.norm(np.cross(corner[:, 1]-corner[:, 0], corner[:, 2]-corner[:, 0]), axis=1)/2
    many = (size/(.6*spacing(corner.mean(1), normals(p, fine)[fine[:, 0]])**2)).sum()
    grow = max(1., float(np.sqrt(many/MOST)))
    p, fine = even(p, fine, lambda p, n: 1.4*grow*spacing(p, n))
    out = normals(p, fine)
    step = grow*spacing(p, out)
    seed = relief.get('seed', 1)
    # Old uneven ground, which the craters then cut into.
    wave, k, z = 1.6*largest, 0, np.zeros(len(p))
    while wave > 2*step.min():
        turn = np.linalg.qr(np.random.default_rng([seed, 77, k]).normal(size=(3, 3)))[0]
        on = np.flatnonzero(wave > 2*step)
        bump = noise(p[on]@turn/wave+k*17.3, seed*31+k)
        z[on] += relief.get('rough', 1.)*wave*(.034*bump if k < 2 else .036*(.42-np.abs(bump)))
        wave /= 2.03
        k += 1

    # The finest spacing on a facet or next to it decides whether craters of a size show there.
    middle = f.mean(1)
    finest = np.full(len(f), step.max())
    for k in cKDTree(middle).query(p, 4, workers=-1)[1].T:
        np.minimum.at(finest, k, step)
    marks = scars(v, t, 2.6*float(step.min()), relief.get('craters', .6), largest, seed, finest)
    # Craters are dealt out on the flat facets. Move them to the rounded ground.
    if len(marks):
        marks[:, :3] = p[cKDTree(p).query(marks[:, :3], workers=-1)[1]]
    z, fresh = _dig(np.column_stack((p, out, step)), z, marks, [relief.get(k, 1.) for k in ('depth', 'rim', 'wear')])
    p = p+z[:, None]*out
    lean = np.degrees(np.arccos(np.clip((normals(p, fine)*out).sum(1), -1, 1)))
    return p, fine, np.column_stack((fresh, lean))


def bare(d, v, ground):
    """For a body with `shape.metal`: how much of the ground is bare metal at each corner, and how bright that metal is.

    Dust slides off steep walls and rims and is blown away around young craters. `regions` (LAT, EAST, radius in degrees,
    strength) are places with more metal. Inside young craters a crust of molten rock darkens it.
    """
    m = d['shape']['metal']
    fresh, lean = ground.T
    size = d['shape']['relief']['largest_km']
    unit = v/np.linalg.norm(v, axis=1)[:, None]
    score = np.full(len(v), float(m['base']))
    for lat, east, wide, much in m['regions']:
        a, b = np.radians([lat, east])
        apart = np.degrees(np.arccos(np.clip(unit@[np.cos(a)*np.cos(b), np.cos(a)*np.sin(b), np.sin(a)], -1, 1)))
        score += much*np.exp(-(apart/wide)**2)
    for k, much in enumerate((.62, .40, .20, .10)):
        score += much*noise(v/(size*.9/2.7**k)+31.7*k, 951+k)
    slide = np.clip((lean-20)/18, 0, 1)
    score += .62*slide*slide*(3-2*slide)+.30*fresh
    share = np.clip((score-.42)/m.get('soft', .26), 0, 1)
    return .96*share*share*(3-2*share), 1-m['crust']*fresh


def painted(d, p, ground):
    """For a body with `shape.compounds`: its colored dust at these points, compared with the plain dust of the body.

    Each entry covers up to `most` of the ground with a mineral of observations/minerals.py. `base` sets how much of the
    body it touches (.42 is about half), `scale_km` the size of its patches, `soft` how slowly they
    fade out. `steep`, `fresh` and `dark` pull it to
    steep walls, to young craters and to regions that a measured map shows darker.
    """
    from observations import minerals, shape
    fresh, lean = ground.T
    dust = np.array(d['disk']['color'])
    full = minerals.fullness(d['shape']['hapke']) if 'hapke' in d['shape'] else 1.
    slide = np.clip((lean-20)/18, 0, 1)
    slide = slide*slide*(3-2*slide)
    dark = np.zeros(len(p))
    if shape.tones(d) is not None:
        at, value = shape.tones(d)
        near, k = cKDTree(at).query(p, 12, workers=-1)
        w = np.exp(-(near/(.12*np.linalg.norm(at, axis=1).mean()))**2)+1e-12
        dark = 1-(w*value[k]).sum(1)/w.sum(1)
    out, shares = np.tile(dust, (len(p), 1)), {}
    for i, c in enumerate(d['shape']['compounds']):
        score = c['base']+c.get('steep', 0)*slide+c.get('fresh', 0)*fresh+c.get('dark', 0)*dark
        for k, much in enumerate((.5, .36, .24, .15)):
            score = score+much*noise(p/(c['scale_km']/2.7**k)+17.3*k+71.9*i, 1301+17*i+k)
        share = np.clip((score-.42)/c.get('soft', .3), 0, 1)
        share = (c['most']*share*share*(3-2*share))[:, None]
        out = out*(1-share)+share*np.maximum(minerals.powder(c['mineral']), 0)*full
        for x in shares:
            shares[x] = shares[x]*(1-share)
        shares[c['mineral']] = shares.get(c['mineral'], 0)+share
    return out/dust, {k: float(x.mean()) for k, x in shares.items()}


def tarnish(d, p, fresh):
    """Color of the bare metal at these points under its oxide film. `shape.metal.film` holds the oxide, the usual
    thickness `least` and the greatest `nm`, reached where a young crater was hottest. The film is uneven within each
    point too, by a sixth of its thickness, which mixes the colors."""
    from observations import minerals
    m = d['shape']['metal']['film']
    size = d['shape']['relief']['largest_km']
    thick = np.arange(0, 2*m['nm']+1, 1.)
    table = minerals.film(m['oxide'], thick)
    blur = np.exp(-.5*((thick[:, None]-thick)/np.maximum(2, thick[:, None]/6))**2)
    table = blur@table/blur.sum(1)[:, None]
    heat = .75*fresh
    for k, much in enumerate((.26, .24, .2, .16)):
        heat = heat+much*noise(p/(.6*size/2.9**k)+23.1*k, 1711+k)
    nm = m['least']+(m['nm']-m['least'])*np.clip(heat, 0, 1.5)
    return np.column_stack([np.interp(nm, thick, table[:, k]) for k in range(3)])


def _dig(corners, z, craters, look):
    import subprocess
    import tempfile
    from engine import hover
    exe = hover.build(hover.ROOT/'.build', 'history')
    with tempfile.TemporaryDirectory() as d:
        with open(d+'/corners', 'wb') as f:
            corners.astype('f').tofile(f)
            z.astype('f').tofile(f)
        craters.astype('f').tofile(d+'/craters')
        subprocess.run([str(exe), d+'/corners', d+'/craters', d+'/out', str(len(corners)), str(len(craters)), *map(str, look)], check=True)
        a = np.fromfile(d+'/out', 'f').astype(float)
    return a[:len(z)], a[len(z):]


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


def shade(v, t, relief, albedo=None, fresh=None):
    """Brightness of each triangle. Asteroids differ by a few percent from place to place. Where is invented,
    except for `albedo`: (centers, values) of the facets of a measured map."""
    p, size = v[t[:, 0]], relief['largest_km']
    tone = 1+.07*noise(p/(2.5*size), 901)+.06*noise(p/(.6*size), 902)+.05*noise(p/(.13*size), 903)
    if albedo is not None:
        at, value = albedo
        tree = cKDTree(at)
        near, k = tree.query(p, 12, workers=-1)
        # Facets are as wide as what the map resolves, so blend over about one of them.
        wide = np.median(tree.query(at, 2)[0][:, 1])
        w = np.exp(-(near/wide)**2)+1e-12
        tone *= (w*value[k]).sum(1)/w.sum(1)
    if fresh is not None:
        tone *= 1+.10*fresh[t[:, 0], 0]
    return tone


@lru_cache(2)
def _made(text, edge_km, online, view):
    from observations import shape
    d = json.loads(text)
    v, t, _ = shape.coarse(d, online)
    if d['shape']['relief'].get('history'):
        return lived(v, t, d['shape']['relief'], edge_km, view and json.loads(view))
    return *detailed(v, t, d['shape']['relief'], edge_km), None


def mesh(d, edge_km, online=False, view=None):
    """Detailed mesh of a body with `shape.relief`, and the freshness of its ground if known. The last two stay in memory."""
    return _made(json.dumps(dict(shape=d['shape']), sort_keys=True), round(float(edge_km), 4), online, json.dumps(view) if view and d['shape']['relief'].get('history') else None)


def skin(d, edge_km, online=False, view=None):
    """Brightness of each triangle of that mesh."""
    from observations import shape
    v, t, fresh = mesh(d, edge_km, online, view)
    return shade(v, t, d['shape']['relief'], shape.tones(d), fresh)
