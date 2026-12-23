"""Present-day Earth at any spot: measured height, color, land cover and single trees.

Everything comes from open archives that need no account. Results are cached per site, so other
times, weather and lenses at the same place cost no further download.
"""
from concurrent.futures import ThreadPoolExecutor
import hashlib
import io
import json
from math import asinh, atan, ceil, cos, degrees, floor, log2, pi, radians, sin, sinh, tan
from pathlib import Path

import numpy as np
from PIL import Image

from observations import atlas, satellite
from observations.raster import Field, Tiff
from observations.remote import CACHE as BLOCKS, Offline, Remote, store

A, B = 6378137., 6356752.314245  # WGS84 axes in m.
STEPS = (2., 10., 40., 160., 1000.)  # Grid spacing of the nested levels in m.
SIZE = 1025
REVISION = 7
DEM = 'https://copernicus-dem-30m.s3.amazonaws.com/'
USGS = 'https://prd-tnm.s3.amazonaws.com/StagedProducts/Elevation/13/TIFF/current/'
COVER = 'https://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map/'
COLOR = 'https://esa-worldcover-s2.s3.eu-central-1.amazonaws.com/rgbnir/2021/'
TREES = 'https://dataforgood-fb-data.s3.amazonaws.com/forests/v1/alsgedi_global_v6_float/chm/'
GLOBE = 'https://elevation-tiles-prod.s3.amazonaws.com/terrarium/'
CREDITS = {
    DEM: 'Copernicus DEM GLO-30, 30 m, produced using Copernicus WorldDEM-30 (c) DLR e.V. 2010-2014 and (c) Airbus Defence and Space GmbH 2014-2018, provided under COPERNICUS by the European Union and ESA',
    USGS: 'USGS 3DEP 1/3 arc-second, 10 m, bare earth, public domain',
    COVER: 'ESA WorldCover 10 m 2021 v200, contains modified Copernicus Sentinel data (2021), CC BY 4.0',
    COLOR: 'ESA WorldCover Sentinel-2 cloud-free annual composite 2021, 10 m, contains modified Copernicus Sentinel data (2021), CC BY 4.0',
    TREES: 'High Resolution Canopy Height Maps, WRI and Meta (Tolan et al. 2024), 1 m, CC BY 4.0',
    GLOBE: 'Mapzen Terrain Tiles on AWS (SRTM, GMTED2010, ETOPO1 and others)'}
WATER, FOREST, BUILT = 80, 10, 50


def corner(lat, east, step=1, wide=2):
    a, b = floor(lat/step)*step, floor(((east+180) % 360-180)/step)*step
    return f"{'N' if a >= 0 else 'S'}{abs(a):0{wide}d}", f"{'E' if b >= 0 else 'W'}{abs(b):03d}"


def dem_url(lat, east):
    a, b = corner(lat, east)
    name = f'Copernicus_DSM_COG_10_{a}_00_{b}_00_DEM'
    return f'{DEM}{name}/{name}.tif'


def usgs_url(lat, east):
    # Named after the north-west corner.
    name = f'n{floor(lat)+1:02d}w{-floor(east):03d}'
    return f'{USGS}{name}/USGS_13_{name}.tif'


def cover_url(lat, east):
    return COVER+'ESA_WorldCover_10m_2021_v200_%s%s_Map.tif' % corner(lat, east, 3)


def color_url(lat, east):
    a, b = corner(lat, east)
    return f'{COLOR}{a}/ESA_WorldCover_10m_2021_v200_{a}{b}_S2RGBNIR.tif'


def available(url, online):
    """False if the archive has no such tile, as over open ocean. The answer is remembered."""
    mark = BLOCKS/('absent-'+hashlib.sha256(url.encode()).hexdigest()[:20])
    if mark.exists():
        return False
    try:
        Remote(url, online, 1 << 16)
        return True
    except Offline:
        raise
    except ValueError as why:
        if 'HTTP 404' not in str(why) and 'HTTP 403' not in str(why):
            raise
        store(mark, url.encode())
        return False


def geodetic(lat, east, x, y):
    """Latitude and longitude of ground points x m east and y m north on the tangent plane."""
    p = radians(lat)
    e2 = 1-B*B/A/A
    n = A/np.sqrt(1-e2*sin(p)**2)
    up = np.array([cos(p), sin(p)])
    m = A*(1-e2)/(1-e2*sin(p)**2)**1.5
    drop = -(x*x/n+y*y/m)/2
    # Meridian plane coordinates: u away from the axis, w along it, x stays east.
    u = n*cos(p)-y*up[1]+drop*up[0]
    w = n*(1-e2)*sin(p)+y*up[0]+drop*up[1]
    r = np.hypot(u, x)
    t = np.arctan2(w, r*(1-e2))
    for _ in range(3):
        v = A/np.sqrt(1-e2*np.sin(t)**2)
        t = np.arctan2(w+e2*v*np.sin(t), r)
    return np.degrees(t), (east+np.degrees(np.arctan2(x, u))+180) % 360-180


def radius(lat, az=None):
    """Radius of curvature in m, averaged over directions."""
    e2 = 1-B*B/A/A
    s = 1-e2*sin(radians(lat))**2
    return float(np.sqrt(A/np.sqrt(s)*A*(1-e2)/s**1.5))


def nearest(url, lat, east, step, online):
    """Class codes without averaging."""
    t = Tiff(url, online, 1 << 16)
    h, w, _ = t.shape()
    p = t.projection()
    want = max(1., step/(p['scale']*111320))
    level = max(i for i in range(len(t.levels)) if w/t.shape(i)[1] <= want*1.01)
    hh, ww, _ = t.shape(level)
    k = w/ww*p['scale']
    i = np.clip(np.floor((east-p['x0'])/k).astype(int), 0, ww-1)
    j = np.clip(np.floor((p['y0']-lat)/k).astype(int), 0, hh-1)
    a = t.read(np.arange(j.min(), j.max()+1), (int(i.min()), int(i.max())+1), level)[..., 0]
    return a[j-j.min(), i-i.min()], t.file.provenance()


def mosaic(name, lat, east, step, online, fill, bands=1, size=1, classes=False):
    """Sample a product that is cut into tiles of whole degrees."""
    out = np.full((*lat.shape, bands), fill, 'f')
    a, b = np.floor(lat/size).astype(int), np.floor(east/size).astype(int)
    code = a*1000+b
    used = []

    def one(k):
        pick = code == k
        where = lat[pick], east[pick]
        url = name(float(where[0][0]), float(where[1][0]))
        if not available(url, online):
            return None
        if classes:
            v, source = nearest(url, *where, step, online)
            return pick, v[:, None], source
        fields = [Field(url, online, band=q) for q in range(bands)]
        # Neighbors overlap by nothing, so the outermost half pixel repeats the edge value.
        f = fields[0]
        w, h = f.tiff.shape()[1], f.tiff.shape()[0]
        shrink = max(1., step/111320*f.ppd)*.51
        x, y = f.pixels(*where)
        x, y = np.clip(x, shrink, w-1-shrink), np.clip(y, shrink, h-1-shrink)
        la, ea = f.north-(y+.5)/f.ppd, f.west+(x+.5)/f.ppd
        v = np.stack([q.sample(la, ea, step, A) for q in fields], -1)
        return pick, v, f.tiff.file.provenance()
    with ThreadPoolExecutor(6) as pool:
        for got in pool.map(one, np.unique(code)):
            if got:
                pick, v, source = got
                bad = ~np.isfinite(v)
                v = np.where(bad, fill, v)
                out[pick] = v
                used.append(source)
    return (out[..., 0] if bands == 1 else out), used


def mercator(lat, east):
    s = np.radians(np.clip(lat, -85.05, 85.05))
    return (np.asarray(east)+180)/360, (1-np.arcsinh(np.tan(s))/pi)/2


def globe(lat, east, step, online):
    """Height above or depth below sea level from the global tile pyramid."""
    z = int(np.clip(round(log2(2*pi*A*cos(radians(float(lat.flat[lat.size//2])))/256/step)), 2, 12))
    x, y = (q*2**z*256-.5 for q in mercator(lat, east))
    n = 2**z
    x0, y0 = int(np.floor(x.min()/256)), int(np.floor(y.min()/256))
    x1, y1 = int(np.floor((x.max()+1)/256)), int(np.floor((y.max()+1)/256))
    if x1-x0 > n//2:  # Across the date line.
        x = np.where(x < 128*n, x+256*n, x)
        x0, x1 = int(np.floor(x.min()/256)), int(np.floor((x.max()+1)/256))
    canvas = np.zeros(((y1-y0+1)*256, (x1-x0+1)*256), 'f')
    jobs = [(i, j) for j in range(y0, y1+1) for i in range(x0, x1+1) if 0 <= j < n]

    def one(job):
        i, j = job
        f = Remote(f'{GLOBE}{z}/{i % n}/{j}.png', online, 1 << 18)
        with Image.open(io.BytesIO(f.read(0, f.size))) as im:
            a = np.asarray(im.convert('RGB'), 'f')
        canvas[(j-y0)*256:(j-y0+1)*256, (i-x0)*256:(i-x0+1)*256] = a@np.array([256, 1, 1/256], 'f')-32768
    with ThreadPoolExecutor(12) as pool:
        list(pool.map(one, jobs))
    return bilinear(canvas, y-y0*256, x-x0*256), dict(url=f'{GLOBE}{z}/', tiles=len(jobs))


def bilinear(a, y, x):
    h, w = a.shape[:2]
    y, x = np.clip(y, 0, h-1.001), np.clip(x, 0, w-1.001)
    j, i = y.astype(int), x.astype(int)
    f, g = y-j, x-i
    if a.ndim == 3:
        f, g = f[..., None], g[..., None]
    return (a[j, i]*(1-g)+a[j, i+1]*g)*(1-f)+(a[j+1, i]*(1-g)+a[j+1, i+1]*g)*f


def quadkey(x, y, z):
    return ''.join(str((x >> i & 1)+2*(y >> i & 1)) for i in range(z-1, -1, -1))


def canopy(lat, east, reach, online):
    """Tree heights in m from the 1 m map, on its own grid: array, meters per pixel, offsets."""
    n = 512
    size = 65536
    cx, cy = (float(q)*n*size for q in mercator(lat, east))
    m = 2*pi*A/(n*size)*cos(radians(lat))
    k = int(reach/m)
    x0, y0 = int(cx)-k, int(cy)-k
    out = np.zeros((2*k, 2*k), 'u1')
    used = []
    for j in range(y0//size, (y0+2*k-1)//size+1):
        for i in range(x0//size, (x0+2*k-1)//size+1):
            url = TREES+quadkey(i % n, j, 9)+'.tif'
            if not available(url, online):
                continue
            t = Tiff(url, online, 1 << 16)
            a, b = max(x0, i*size), min(x0+2*k, (i+1)*size)
            c, d = max(y0, j*size), min(y0+2*k, (j+1)*size)
            v = t.read(np.arange(c-j*size, d-j*size), (a-i*size, b-i*size))[..., 0]
            out[c-y0:d-y0, a-x0:b-x0] = np.where(v == 255, 0, v)
            used.append(t.file.provenance())
    return out, m, cx-x0, cy-y0, used


def box(a, r):
    """Mean over a square of 2r+1 pixels."""
    if r < 1:
        return a.astype('f')
    for axis in (0, 1):
        b = np.concatenate([np.repeat(np.take(a, [0], axis), r+1, axis), a, np.repeat(np.take(a, [-1], axis), r, axis)], axis)
        c = np.cumsum(b, axis, dtype='d')
        m = c.shape[axis]
        a = ((np.take(c, range(2*r+1, m), axis)-np.take(c, range(m-2*r-1), axis))/(2*r+1)).astype('f')
    return a


def peak(a, r):
    """Maximum over a square of 2r+1 pixels."""
    for axis in (0, 1):
        out = a.copy()
        for s in range(1, r+1):
            hi, lo = [slice(None)]*2, [slice(None)]*2
            hi[axis], lo[axis] = slice(s, None), slice(None, -s)
            np.maximum(out[tuple(lo)], a[tuple(hi)], out=out[tuple(lo)])
            np.maximum(out[tuple(hi)], a[tuple(lo)], out=out[tuple(hi)])
        a = out
    return a


def single_trees(chm, m, ox, oy):
    """Treetops as local maxima. Rows of east, north, height, crown radius, all in m.

    The search window follows the crown width to height relation of Popescu and Wynne 2004.
    """
    smooth = .6*box(chm, 1)+.4*chm
    # Break ties of the integer heights, so that a flat crown gives one top.
    jitter = np.random.default_rng(1).random(chm.shape, 'f')*.02
    s = smooth+jitter
    out = []
    crown = np.maximum(1.2, (2.51503+.00901*smooth**2)/2)
    want = np.clip(np.round(crown/m), 1, 6).astype(int)
    for r in range(1, 7):
        top = (want == r) & (chm >= 2)
        if top.any():
            j, i = np.nonzero(top & (s >= peak(s, r)))
            out.append(np.stack([(i+.5-ox)*m, -(j+.5-oy)*m, chm[j, i], crown[j, i]], -1))
    return np.concatenate(out).astype('f') if out else np.zeros((0, 4), 'f')


def fill_color(rgb):
    """Reflectance of the red, green and blue bands as linear sRGB."""
    m = np.array([[1.06, -.03, -.03], [.02, .94, .04], [-.02, .02, 1.0]], 'f')
    return np.clip(rgb@m.T, .002, 1.)


def land(lat, east, online=False):
    """Nested grids around a site, finest first, single trees and a record of the sources.

    Each level is a dict of n*n arrays: height in m above sea level, linear rgb reflectance,
    WorldCover class and tree height. Row 0 is the southern edge.
    """
    if not -80 <= lat <= 84:
        raise ValueError('The satellite color and land cover used here reach from 80 south to 84 north')
    east = (east+180) % 360-180
    key = hashlib.sha256(json.dumps([lat, east, STEPS, SIZE, REVISION]).encode()).hexdigest()[:20]
    path = atlas.CACHE/f'land-{key}.npz'
    if path.exists():
        with np.load(path, allow_pickle=False) as f:
            return unpack(f)
    levels, used, notes = [], {}, []

    def note(group, sources):
        used.setdefault(group, {}).update({s['url']: s for s in sources})
    y, x = np.mgrid[-(SIZE//2):SIZE//2+1, -(SIZE//2):SIZE//2+1].astype('d')
    chm, m, ox, oy, sources = canopy(lat, east, 1000, online)
    note(TREES, sources)
    trees = single_trees(chm, m, ox, oy)
    bare = False
    for k, step in enumerate(STEPS):
        a, b = geodetic(lat, east, x*step, y*step)
        blank = np.zeros(a.shape, 'f')
        if step < 200:
            z, sources = mosaic(dem_url, a, b, step, online, 0.)
            note(DEM, sources)
            c, sources = mosaic(cover_url, a, b, step, online, WATER, size=3, classes=True)
            note(COVER, sources)
            rgb, sources = mosaic(color_url, a, b, step, online, 0., 4)
            note(COLOR, sources)
            hole = rgb[..., :3].max(-1) <= 0
            rgb = fill_color(rgb[..., :3]/10000)
            rgb[hole] = [.004, .016, .028]
            c = np.where(c == 0, WATER, c).astype('u1')
            hole &= c != WATER
            rgb[hole] = [.80, .84, .88]  # The composite leaves out saturated pixels, which are snow.
            if k < 2 and -180 < east < -65 and 18 < lat < 72:
                fine, sources = mosaic(usgs_url, a, b, step, online, np.nan)
                if sources and np.isfinite(fine).mean() > .5:
                    note(USGS, sources)
                    z = np.where(np.isfinite(fine), fine, z)
                    bare = True
        else:
            z, source = globe(a, b, step, online)
            used.setdefault(GLOBE, {})[source['url']] = source
            try:
                whole, source = atlas.build(atlas.body('earth'), 4096, online)
            except Offline:
                whole, source = atlas.disk(atlas.body('earth'), 1024)
            h, w, _ = whole.shape
            rgb = bilinear(np.concatenate([whole, whole[:, :1]], 1), (90-a)/180*h-.5, (b+180)/360*w-.5)
            notes.append(source['credit'])
            c = np.where((z <= 0) & (rgb[..., 2] > rgb[..., 0]), WATER, 60).astype('u1')
            z = np.maximum(z, 0)
        if step < 200:
            # Water lies flat. The land cover map confuses it with the shadows of cliffs.
            q = max(1, round(10/step))
            steep = np.hypot(*(np.roll(z, -q, i)-np.roll(z, q, i) for i in (0, 1)))/(2*q*step)
            c = np.where((c == WATER) & (box(steep, q) > .16), 60, c).astype('u1')
        levels.append(dict(step=step, z=z.astype('f'), rgb=rgb.astype('f2'), cover=c, trees=blank.astype('u1')))
    # Tree heights where the 1 m map reaches, on the two finest grids.
    for lv in levels[:2]:
        i, j = x*lv['step']/m+ox-.5, -y*lv['step']/m+oy-.5
        inside = (i > 0) & (j > 0) & (i < chm.shape[1]-1) & (j < chm.shape[0]-1)
        grown = box(chm, max(0, round(lv['step']/m/2)))
        lv['trees'] = np.where(inside, bilinear(grown, j, i), 0).astype('u1')
        if not bare:
            # The radar height map includes part of the canopy. Take the average canopy off again.
            wide = box(chm, round(20/m))
            lv['z'] -= np.where(inside & (lv['cover'] != WATER), .8*bilinear(wide, j, i), 0).astype('f')
            # That must not dig the shore deeper than the lake.
            wet, q = (lv['cover'] == WATER).astype('f'), round(50/lv['step'])
            share, base = box(wet, q), float(lv['z'].mean())
            level = base+box(wet*(lv['z']-base), q)/np.maximum(share, 1e-3)
            calm = np.where(np.abs(lv['z']-level) < 2, level, lv['z'])
            lv['z'] = np.where(share < .02, lv['z'], np.where(wet > 0, calm, np.maximum(lv['z'], level+.3))).astype('f')
    meta = dict(lat=lat, east=east, radius_m=radius(lat), spacing_m=10 if bare else 30, bare_earth_product=bare, trees_found=len(trees),
                sources=[dict(credit=CREDITS[g], products=list(p.values())) for g, p in used.items() if p]
                + [dict(credit=c) for c in dict.fromkeys(notes)])
    f = io.BytesIO()
    np.savez(f, meta=json.dumps(meta), singles=trees, steps=np.array(STEPS),
             **{f'{k}{i}': lv[k] for i, lv in enumerate(levels) for k in ('z', 'rgb', 'cover', 'trees')})
    store(path, f.getvalue())
    with np.load(path, allow_pickle=False) as f:
        return unpack(f)


def shaded(c, level, ok=True):
    """Land that lay in the shadow of a mountain at the time of the pass looks dark blue. No soil or leaf does."""
    y = c@np.array([.2126, .7152, .0722], 'f')
    return ok & (level['cover'] != WATER) & (y < .05) & (c[..., 2] > 1.1*c[..., 0]) & (c[..., 2] > .95*c[..., 1])


def snowy(c):
    return (c@np.array([.2126, .7152, .0722], 'f') > .4) & (c.min(-1) > .7*c.max(-1))


def blend(c, fresh, dark, step):
    """Replace the dark part without a hard line along its edge."""
    soft = np.maximum(dark, box(dark.astype('f'), max(1, round(20/step))))[..., None]
    return c*(1-soft)+fresh*soft


def mean_color(level):
    """The yearly mean, where slopes that never see the Sun take the color of the lit land around them."""
    c = level['rgb'].astype('f')
    dark = shaded(c, level)
    if not dark.any():
        return c
    good = (~dark & (level['cover'] != WATER) & ~snowy(c)).astype('f')
    r = max(3, round(500/level['step']))
    n = box(good, r)[..., None]
    near = np.stack([box(good*c[..., k], r) for k in range(3)], -1)
    fresh = (near+.02*np.array([.085, .095, .06], 'f'))/(n+.02)  # Tundra where nothing is lit.
    return blend(c, fresh, dark, level['step'])


def lit_color(c, level, ok):
    """Colors of a pass. Shaded land gets the yearly mean, or snow in the share that lit land around it had."""
    dark = shaded(c, level, ok)
    if not dark.any():
        return c
    r = max(3, round(800/level['step']))
    share = box(snowy(c).astype('f'), r)/np.maximum(box((ok & ~dark).astype('f'), r), .02)
    share = np.clip(box(share, r//2), 0, 1)[..., None]
    return blend(c, level['rgb'].astype('f')*(1-share)+np.array([.72, .74, .77], 'f')*share, dark, level['step'])


def winter(c, level, ok):
    """Snow on the ground in winter: repair what clouds, mountain shadow and thin haze did to the colors of a pass.

    A pixel that no pass saw would otherwise show summer ground between snowy neighbors. It takes the share of snow that
    the seen ground of the same kind around it has. Returns the colors and the share of land under snow.
    """
    weigh = np.array([.2126, .7152, .0722], 'f')
    y = c@weigh
    # In shadow only the blue sky lights the snow, so it looks blue. Water and rock are darker.
    snow = (y > .30) & (c.min(-1) > np.where(c[..., 2] > c[..., 0], .35, .55)*c.max(-1)) & (c[..., 2] > .85*c[..., 0])
    # The cover map takes some haze over the sea for land.
    sea = (level['z'] <= .3) & (y < .4) & ok & ~snow
    land = (level['cover'] != WATER) & ~sea
    seen = ok & land
    share = float((snow & seen).sum()/max(1, seen.sum()))
    if share < .35 or seen.mean() < .02:
        return c, share if seen.mean() >= .02 else 0.
    white = np.array([.83, .84, .86], 'f')
    blue = np.clip((c[..., 2]/np.maximum(c[..., 0], 1e-3)-1.06)/.22, 0, 1)*(snow & ok)
    even = np.clip(y/np.maximum(box(y, max(2, round(60/level['step']))), .02), .7, 1.15)[..., None]
    c = c*(1-blue[..., None])+white*even*blue[..., None]
    # The same for ground that no pass saw, apart for woods and open land.
    hidden = land & ~ok
    if hidden.any():
        gy, gx = np.gradient(box(level['z'].astype('f'), max(1, round(10/level['step']))), level['step'])
        lies = np.clip((1.1-np.hypot(gx, gy))/.45, 0, 1)
        guess = np.full(y.shape, share, 'f')
        for r in (3000, 700):
            r = max(3, round(r/level['step']))
            for kind in (level['cover'] == FOREST, level['cover'] != FOREST):
                n = box((seen & kind).astype('f'), r)
                near = box((seen & kind & snow).astype('f'), r)/np.maximum(n, 1e-4)
                w = np.clip(n/.03, 0, 1)
                guess = np.where(kind, guess*(1-w)+near*w, guess)
        part = (guess*lies)[..., None]
        c = blend(c, level['rgb'].astype('f')*(1-part)*.8+white*part, hidden, level['step'])
    # Haze over open water passes for land. Frozen lakes are white and stay.
    murky = ~land & (y > .07) & ~(snow & (y > .45))
    level['cover'] = np.where(sea, WATER, level['cover']).astype('u1')
    c = np.where(murky[..., None], np.array([.022, .036, .045], 'f'), c)
    return c, share


def season(levels, lat, east, utc, online=False):
    """Replace the yearly mean color by satellite passes near the date. Returns what was used.

    The four finest grids change, out to 80 km. Ground that stayed under cloud keeps the mean.
    """
    east = (east+180) % 360-180
    key = hashlib.sha256(json.dumps([lat, east, utc[:10], STEPS, SIZE, REVISION, 4]).encode()).hexdigest()[:20]
    path = atlas.CACHE/f'season-{key}.npz'
    if not path.exists():
        y, x = np.mgrid[-(SIZE//2):SIZE//2+1, -(SIZE//2):SIZE//2+1].astype('d')
        # The finest grid is much finer than a pixel, so it reuses the second one.
        grids = [(*geodetic(lat, east, x*s, y*s), s) for s in STEPS[1:4]]
        seen, record = satellite.color(grids, utc, online)
        f = io.BytesIO()
        np.savez(f, record=json.dumps(record), **{f'c{i}': c.astype('f2') for i, c in enumerate(seen, 1)})
        store(path, f.getvalue())
    with np.load(path, allow_pickle=False) as f:
        record = json.loads(str(f['record']))
        for i in (1, 2, 3):
            c = f[f'c{i}'].astype('f')
            ok = np.isfinite(c[..., 0])
            c = np.where(ok[..., None], lit_color(fill_color(np.nan_to_num(c)), levels[i], ok), levels[i]['rgb'])
            c, share = winter(c, levels[i], ok)
            record.setdefault('snow', []).append(round(share, 3))
            levels[i]['rgb'] = c.astype('f2')
    n = SIZE//2
    q = (np.mgrid[-n:n+1, -n:n+1]*STEPS[0]/STEPS[1])+n
    levels[0]['rgb'] = bilinear(levels[1]['rgb'].astype('f'), q[0], q[1]).astype('f2')
    return record


def unpack(f):
    levels = [dict(step=float(s), **{k: f[f'{k}{i}'] for k in ('z', 'rgb', 'cover', 'trees')}) for i, s in enumerate(f['steps'])]
    for lv in levels[:4]:
        lv['rgb'] = mean_color(lv).astype('f2')
    return levels, f['singles'], json.loads(str(f['meta']))
