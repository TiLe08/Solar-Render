"""What the toolkit knows about each body: color, maps, elevation and ground defaults.

One file per body, bodies/<name>/body.json, is the only place to edit. The functions here
turn it into arrays for the renderer. Reduced copies of the disk maps ship in data/disks,
so sky objects have their real markings without any network access.
"""
from functools import lru_cache
import hashlib
import io
import json
from math import ceil, cos, radians
from pathlib import Path
import re
import zipfile

import numpy as np
from PIL import Image, ImageFilter

from observations import shape
from observations.raster import Field, Tiff, cubic
from observations.remote import Offline, Remote, store

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT/'.build/atlas'
DISKS = ROOT/'data/disks'
SHIPPED = 1024  # Width in pixels of the maps in data/disks.


@lru_cache(None)
def bodies():
    out = {}
    for path in sorted((ROOT/'bodies').glob('*/body.json')):
        d = json.loads(path.read_text(encoding='utf-8'))
        d['key'] = path.parent.name
        if d['id'] in out:
            raise ValueError(f"Two folders describe body {d['id']}")
        out[d['id']] = d
    return out


def body(which):
    """Look a body up by folder name, display name or numeric ID."""
    text = str(which).strip().lower()
    for d in bodies().values():
        if text in (d['key'], d['name'].lower(), str(d['id']), *d.get('aliases', [])):
            return d
    raise ValueError(f'No body called {which}. Known: '+' '.join(d['key'] for d in bodies().values()))


def place(d, text):
    """Coordinates of a named place on a body."""
    places = d.get('places', {})
    if text.lower() not in places:
        raise ValueError(f"No place {text!r} on {d['name']}. Known: {' '.join(places) or 'none'}. Or give LAT EAST")
    return places[text.lower()]


class _File(io.RawIOBase):
    """Seekable view of a Remote for zipfile."""
    def __init__(self, remote):
        self.remote, self.at = remote, 0

    def seekable(self):
        return True

    def tell(self):
        return self.at

    def seek(self, n, whence=0):
        self.at = n+(0, self.at, self.remote.size)[whence]
        return self.at

    def read(self, n=-1):
        n = self.remote.size-self.at if n < 0 else min(n, self.remote.size-self.at)
        data = self.remote.read(self.at, n)
        self.at += n
        return data


def _open(m, width, online):
    """Source pixels, not smaller than needed where the archive has them, and provenance."""
    if re.search(r'\.(tif|tiff|ovr)$', m['url'], re.I):
        t = Tiff(m['url'], online, 1 << 16)
        span = m.get('span', 360)/360
        level = t.level_for(int(width*span))
        h, w, _ = t.shape(level)
        w = int(w/span)
        step = max(1, h//width)
        a = t.read(np.arange(step//2, h, step), (0, w), level)
        return a, t.file.provenance()
    f = Remote(m['url'], online)
    data = zipfile.ZipFile(_File(f)).read(m['member']) if 'member' in m else f.read(0, f.size)
    with Image.open(io.BytesIO(data)) as im:
        if im.mode not in ('L', 'RGB'):
            im = im.convert('RGB')
        im.draft(im.mode, (width, width//2))
        a = np.asarray(im)
    return a.reshape(*a.shape[:2], -1), f.provenance()


def build(d, width, online=False):
    """Linear albedo map, planetocentric, starting at 180 degrees west, as float RGB."""
    m = d['disk']['map']
    a, source = _open(m, width, online)
    blank = a.max(2) == 0
    a = a.astype('f')/255
    if m.get('encoding') == 'sRGB':
        a = np.where(a <= .04045, a/12.92, ((a+.055)/1.055)**2.4)
    if a.shape[2] == 1:
        a = np.repeat(a, 3, 2)
    weight = np.cos((np.arange(len(a))+.5)/len(a)*np.pi-np.pi/2)[:, None]*~blank
    mean = (a*weight[..., None]).sum((0, 1))/weight.sum()
    a[blank] = mean
    # The archive stretches contrast. The body file sets the true mean color.
    color = np.array(d['disk']['color'] or mean)
    if m.get('balance'):
        # Correct the overall hue of a stretched product, but keep its ice caps and frost neutral.
        light = (a@[.2126, .7152, .0722])/(mean@[.2126, .7152, .0722])
        wide = Image.fromarray(light.astype('f')).resize((90, 45), Image.Resampling.BOX).resize(light.shape[::-1], Image.Resampling.BILINEAR)
        frost = np.clip((np.asarray(wide)-1.6)/.7, 0, 1)[..., None]
        a, light = mean*(a/mean)**m['balance'], light**m['balance']
        a = a/mean*color*(1-frost)+frost*light[..., None]*(color@[.2126, .7152, .0722])*[1.04, 1., .95]
    elif m.get('encoding') == 'sRGB':
        a = a*(color@[.2126, .7152, .0722])/(mean@[.2126, .7152, .0722])
    else:
        a = (a/mean)**m.get('contrast', 1)*color
    a = np.roll(a, round(((m['west']+180) % 360)/360*a.shape[1]), 1)
    out = np.stack([np.asarray(Image.fromarray(a[:, :, k]).resize((width, width//2), Image.Resampling.BOX)) for k in range(3)], 2)
    return np.clip(out, 0, 1).astype('f'), dict(credit=m['credit'], **source)


def encode(a):
    return np.uint8(np.where(a < .0031308, 12.92*a, 1.055*np.power(a, 1/2.4)-.055)*255+.5)


def disk(d, width, online=False):
    """Map of a body for the sky. Returns pixels and a record of what was used, or None.

    Uses the shipped copy unless the disk is drawn larger than that and a sharper map is
    cached or may be downloaded.
    """
    if 'map' not in d['disk']:
        return None, None
    want = int(min(4096, max(256, 2**ceil(np.log2(max(1, width))))))
    if want > SHIPPED:
        tag = hashlib.sha256(json.dumps([d['disk'], want]).encode()).hexdigest()[:16]
        path = CACHE/f"{d['key']}-{want}-{tag}.npz"
        if not path.exists():
            try:
                a, source = build(d, want, online)
                f = io.BytesIO()
                np.savez(f, map=a, source=json.dumps(source))
                store(path, f.getvalue())
            except Offline:
                path = None
        if path:
            with np.load(path, allow_pickle=False) as p:
                return p['map'], dict(width=want, **json.loads(str(p['source'])))
    path = DISKS/(d['key']+'.jpg')
    if not path.exists():
        return None, None
    with Image.open(path) as im:
        a = np.asarray(im.convert('RGB').resize((min(want, SHIPPED), min(want, SHIPPED)//2), Image.Resampling.BOX), 'f')/255
    a = np.where(a <= .04045, a/12.92, ((a+.055)/1.055)**2.4).astype('f')
    return a, dict(width=a.shape[1], file='data/disks/'+path.name, sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                   credit=d['disk']['map']['credit'], enlarged=want > SHIPPED)


def ship(names=(), online=True):
    """Rebuild data/disks from the archives. Run after adding or changing a map."""
    from concurrent.futures import ThreadPoolExecutor
    DISKS.mkdir(parents=True, exist_ok=True)
    chosen = [d for d in bodies().values() if 'map' in d['disk'] and (not names or d['key'] in names)]

    def one(d):
        a, _ = build(d, SHIPPED, online)
        Image.fromarray(encode(a)).save(DISKS/(d['key']+'.jpg'), quality=88)
        print(d['key'], flush=True)
    with ThreadPoolExecutor(6) as pool:
        list(pool.map(one, chosen))


def _fields(d, lat, east, online):
    """Elevation products for a site, finest first."""
    out = []
    for e in d.get('elevation', []):
        if 'near' in e:
            a, b, size = e['near']
            if abs(lat-a) > size or abs((east-b+180) % 360-180)*cos(radians(lat)) > size:
                continue
        if 'inside' in e and not (e['inside'][0] <= lat <= e['inside'][2] and (east-e['inside'][1]) % 360 <= (e['inside'][3]-e['inside'][1]) % 360):
            continue
        if 'beyond' in e and (lat-e['beyond'])*(1 if e['beyond'] > 0 else -1) < 0:
            continue
        out.append((e, Field(e['url'], online, e.get('west'), e.get('scale', 1.), e.get('offset', 0.))))
    return out


def _grid(lat, east, radius, n, step):
    """Planetocentric coordinates and radial cosine for an orthographic tangent grid."""
    y, x = np.mgrid[-(n//2):n//2+1, -(n//2):n//2+1]*step/radius
    p = radians(lat)
    z = np.sqrt(np.maximum(0, 1-x*x-y*y))
    return (np.degrees(np.arcsin(np.clip(z*np.sin(p)+y*np.cos(p), -1, 1))),
            east+np.degrees(np.arctan2(x, z*np.cos(p)-y*np.sin(p))), z, (x*x+y*y)*radius/2)


def terrain(d, lat, east, radius, axes=None, online=False, n=513):
    """Nested tangent-plane terrain around a planetocentric site, finest level first.

    Each level is (step in m, n*n*4 floats). Channel 0 is the height in m above the tangent
    plane at the reference radius plus r*r/2R, because the renderer subtracts that parabola.
    The other channels are the relative surface color from the global map.
    """
    if 'elevation' not in d and 'shape' not in d:
        return None
    key = hashlib.sha256(json.dumps([d.get('elevation'), d.get('shape'), d['disk'], lat, east, radius, n, 8]).encode()).hexdigest()[:20]
    path = CACHE/f"terrain-{d['key']}-{key}.npz"
    if path.exists():
        with np.load(path, allow_pickle=False) as p:
            return [(float(s), p[f'level{i}']) for i, s in enumerate(p['steps'])], json.loads(str(p['meta']))
    if 'shape' in d:
        steps, heights, meta = _irregular(d, lat, east, radius, axes, online, n)
    else:
        steps, heights, meta = _mapped(d, lat, east, radius, online, n)
    try:
        color, source = build(d, 2048, online) if 'map' in d['disk'] else (None, None)
    except Offline:
        color, source = disk(d, SHIPPED)
    if source:
        meta['sources'].append(source)
    levels = []
    for step, z in zip(steps, heights):
        tile = np.ones((n, n, 4), 'f')
        tile[:, :, 0] = z
        if color is not None:
            a, b, _, _ = _grid(lat, east, radius, n, step)
            h, w, _ = color.shape
            wide = np.concatenate((color[:, -2:], color, color[:, :2]), 1)
            mean = (color*np.cos((np.arange(h)+.5)/h*np.pi-np.pi/2)[:, None, None]).sum((0, 1))/(w*np.sin((np.arange(h)+.5)/h*np.pi).sum())
            for k in range(3):
                q = cubic(wide[:, :, k], (90-a)/180*h-.5, (b+180) % 360/360*w+1.5)
                tile[:, :, k+1] = np.clip(q/mean[k], .12, 3)
        levels.append((step, tile))
    f = io.BytesIO()
    np.savez_compressed(f, steps=steps, meta=json.dumps(meta), **{f'level{i}': t for i, (_, t) in enumerate(levels)})
    store(path, f.getvalue())
    return levels, meta


def skyline(d, lat, east, online=False):
    """Elevation in degrees of the terrain horizon for every fifth azimuth, for eyes at 1.6 m, and its distance."""
    from observations import ephemeris
    axes = ephemeris.reference(d['id'], ephemeris.shared(online).radii(d['id']))
    radius = 1000*float(np.mean(axes))
    center = np.degrees(np.arctan((axes[2]/axes[0])**2*np.tan(radians(max(-89.99, min(89.99, lat))))))
    levels = terrain(d, float(center), east, radius, None, online)[0]
    az = np.radians(np.arange(0, 360, 5.))[:, None]
    up, far = np.full(72, -90.), np.zeros(72)
    base = levels[0][1][len(levels[0][1])//2, len(levels[0][1])//2, 0]
    inner = 0
    for step, cells in levels:
        half = len(cells)//2
        r = np.arange(max(8*step if not inner else inner, 1.), step*(half-2), step)
        inner = step*(half-2)
        if not len(r):
            continue
        x, y = np.round(r*np.sin(az)/step).astype(int)+half, np.round(r*np.cos(az)/step).astype(int)+half
        e = np.degrees(np.arctan2(cells[y, x, 0]-r*r/(2*radius)-base-1.6, r))
        best = e.argmax(1)
        higher = e[np.arange(72), best] > up
        far = np.where(higher, r[best], far)
        up = np.maximum(up, e.max(1))
    return up, far


def _offset(e, f, fields, sampled, lat, east, radius):
    """Height to add to a local map so that it agrees with the global one below it. They count from slightly different levels."""
    last, g = fields[-1]
    if e is last or e.get('level') == 'global':
        return 0.
    step = max(4*f.spacing(radius), 1.2*g.spacing(radius))
    a, b, _, _ = _grid(lat, east, radius, 17, min(step, 1500.))
    d = sampled(last, g, a, b, step)-sampled(e, f, a, b, f.spacing(radius)*2)
    return float(np.nanmedian(d)) if np.isfinite(d).sum() > 8 else 0.


def _onward(h, gap):
    """Fill gaps with a smooth continuation of what surrounds them."""
    if gap.all():
        return np.zeros_like(h)
    middle = np.median(h[~gap])
    # Halve the grid until no gap is left, then fill each one from the next coarser grid.
    stack = [(np.where(gap, 0, h-middle), (~gap).astype(float))]
    while len(stack[-1][0]) > 2:
        v, w = (np.pad(q, ((0, len(q) % 2), (0, len(q) % 2)), 'edge') for q in stack[-1])
        total, value = (sum(q[i::2, j::2] for i in (0, 1) for j in (0, 1)) for q in (w, v*w))
        stack.append((value/np.maximum(total, 1e-9), np.minimum(total, 1)))
    fill = stack[-1][0]
    for v, w in stack[-2::-1]:
        at = (np.arange(len(v))-.5)/2
        y, x = np.meshgrid(at, at, indexing='ij')
        fill = v*w+cubic(np.pad(fill, 3, 'edge'), y+3, x+3)*(1-w)
    return fill+middle


def _mapped(d, lat, east, radius, online, n):
    fields = _fields(d, lat, east, online)
    if not fields:
        raise ValueError('There is no data on heights at this site')
    best = fields[0][1].spacing(radius)
    reach = min(.42*radius, 500000.)
    # Four samples per measured pixel close by, then coarser rings out past the horizon.
    top = 2*reach/(n-1)
    steps = [min(max(best/4, .4), top)]
    while steps[-1] < top/1.01:
        steps.append(min(steps[-1]*5, top))
    heights, used, detail, shift = [], {}, [], {}

    def sampled(e, f, a, b, step):
        v = f.sample(a, b, step, radius)
        if 'spheroid_km' in e:
            # Some products count from a sphere. The toolkit counts from the flattened body.
            p, (wide, pole) = np.radians(a), e['spheroid_km']
            v = v+1000*(e['above_sphere_km']-wide*pole/np.sqrt((pole*np.cos(p))**2+(wide*np.sin(p))**2))
        return v

    for step in steps:
        a, b, z, sag = _grid(lat, east, radius, n, step)
        h, weight = np.zeros(a.shape), np.zeros(a.shape)
        fineness = 0.
        for e, f in fields:
            if weight.min() > .999:
                break
            v = sampled(e, f, a, b, step)
            there = ~np.isnan(v)
            if there.any():
                if e['url'] not in shift:
                    shift[e['url']] = _offset(e, f, fields, sampled, lat, east, radius)
                # The finer map fades into the coarser one toward its edge, so that no step shows.
                edge = there.astype(float)
                if not there.all() and e is not fields[-1][0]:
                    soft = np.asarray(Image.fromarray(np.uint8(there*255)).filter(ImageFilter.BoxBlur(9)), float)/255
                    edge = np.clip(2*soft-1, 0, 1)*there
                w = edge*(1-weight)
                h += np.where(there, v+shift[e['url']], 0)*w
                weight += w
                fineness += float(w.mean())*np.log(max(step, e.get('detail_m', f.spacing(radius))))
                used[e['url']] = dict(credit=e['credit'], spacing_m=round(f.spacing(radius), 2), **f.tiff.file.provenance())
        gap = weight < .5
        h = h/np.maximum(weight, .5)
        detail.append(float(np.exp(fineness/max(weight.mean(), 1e-9))))
        if fields[-1][0].get('island'):
            # A small map in unknown country. Smooth ground carries on from its edge, and the renderer adds the rest.
            if step == steps[0] and gap[n//2, n//2]:
                raise ValueError('The elevation map has no data at this site. Choose a mapped place, or leave out measured terrain')
            h = _onward(h, gap)
        elif gap[n//4:-(n//4), n//4:-(n//4)].mean() > .02:
            raise ValueError('The elevation map has no data at this site. Choose a mapped place, or leave out measured terrain')
        if gap.any() and not fields[-1][0].get('island'):
            h[gap] = np.median(h[~gap])
        heights.append((radius+h)*z-radius+sag)
    meta = dict(kind='elevation map', spacing_m=round(fields[0][0].get('detail_m', best), 2), grid_m=[round(x, 2) for x in detail], sources=list(used.values()))
    if fields[-1][0].get('island'):
        south, west, north, east1 = fields[-1][0]['inside']
        half = 1.1*radius*radians(max(north-south, ((east1-west) % 360)*cos(radians(lat))))
        a, b, _, _ = _grid(lat, east, radius, 65, half/32)
        there = np.mean([~np.isnan(f.sample(a, b, f.spacing(radius), radius)) for _, f in fields], 0) > 0
        soft = np.asarray(Image.fromarray(np.uint8(there*255)).filter(ImageFilter.BoxBlur(2)), float)/255
        meta['cover'] = dict(n=65, half_m=round(half), tenths=''.join(str(int(round(9*x))) for x in (np.clip(2*soft-1, 0, 1)*there).flat))
        meta['note'] = 'Measured heights cover only an area around the site. Everything beyond it is invented.'
    return steps, heights, meta


def _irregular(d, lat, east, radius, axes, online, n):
    """Terrain of a small body from its plate model. Smoothing removes the flat facets."""
    v, t, source = shape.ground(d, online)
    p, q = radians(lat), radians(east)
    edge = np.linalg.norm(v[t[:, 0]]-v[t[:, 1]], axis=1).mean()*1000
    whole, deep = 2.2*radius/(n-1), 1.4*radius
    if 'orbit' in d:
        origin, enu = shape.stand(d, lat, east, online)
        far = np.linalg.norm(v, axis=1).max()*1000
        whole, deep = 4.1*far/(n-1), 2*far
    else:
        up = np.array([cos(p)*cos(q), cos(p)*np.sin(q), np.sin(p)])
        right = np.array([-np.sin(q), cos(q), 0.])
        enu = np.array([right, np.cross(up, right), up])
        origin = up*radius/1000
    steps = [min(edge/12, whole/4), whole]
    heights = []
    for step in steps:
        # One height per half facet, then a smooth curve through them.
        coarse = max(step, edge/2)
        m = 2*ceil((n//2)*step/coarse)+9
        z = shape.patch(v, t, origin, enu, m, coarse/1000)*1000
        if 'orbit' in d and z[m//2, m//2] > 3*edge:
            raise ValueError('This spot lies under an overhang of the shape model. Move a few degrees')
        z[~np.isfinite(z)] = -deep
        y, x = np.mgrid[-(n//2):n//2+1, -(n//2):n//2+1]*step
        fine = cubic(z, y/coarse+m//2, x/coarse+m//2)
        heights.append(np.minimum(fine, z.max())+(x*x+y*y)/(2*radius))
    meta = dict(kind='shape model', spacing_m=round(float(edge), 1), grid_m=[round(float(max(edge, s)), 1) for s in steps],
                sources=[dict(credit=d['shape']['credit'], **source)])
    if 'relief' in d['shape']:
        # The numbers above steer the renderer. What was measured is coarser, or nothing at all.
        a, b, _ = shape.coarse(d, online)
        wide = float(np.linalg.norm(a[b[:, 0]]-a[b[:, 1]], axis=1).mean())
        invented = 'invented' in d['shape']
        meta.update(kind='invented shape' if invented else 'shape model with invented small relief', note='Nobody has seen the shape of this body. Only its size is estimated, from its brightness.' if invented else
                    f"The shape model has facets of about {wide:.0f} km. All craters and hills smaller than {max(wide, d['shape']['relief']['largest_km']):.0f} km are invented.")
    return steps, heights, meta


if __name__ == '__main__':
    import sys
    ship(sys.argv[1:])
