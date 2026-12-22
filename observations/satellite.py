"""Ground color from the Sentinel-2 passes nearest to a date, 10 m per pixel, since 2017.

The yearly composite in earth.py has no season. This module finds the clearest passes within a
few weeks, masks their clouds and lays them over it: real snow lines, dry grass, autumn leaves.
"""
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta, timezone
import json
import re
import urllib.request

import numpy as np

from observations.raster import Tiff
from observations.remote import CACHE, Offline, store

BUCKET = 'https://sentinel-cogs.s3.us-west-2.amazonaws.com/'
ROOT = 'sentinel-s2-l2a-cogs/'
CREDIT = 'Copernicus Sentinel-2 L2A surface reflectance (ESA), as cloud-optimized files by Element 84 on AWS'
FIRST = 2017
CLEAR = (2, 4, 5, 6, 7, 11)  # Scene classes: dark, plants, soil, water, unclassified, snow.
A, F = 6378137., 1/298.257223563


def zone(lat, east):
    if 56 <= lat < 64 and 3 <= east < 12:
        return 32
    if 72 <= lat < 84 and 0 <= east < 42:
        return 31 if east < 9 else 33 if east < 21 else 35 if east < 33 else 37
    return int((east+180)//6) % 60+1


def utm(lat, east, z):
    """Easting and northing in m. Krueger series to third order, better than 1 cm in a zone."""
    n = F/(2-F)
    scale = A/(1+n)*(1+n*n/4+n**4/64)*.9996
    p, l = np.radians(lat), np.radians((np.asarray(east)-(6*z-183)+180) % 360-180)
    s = 2*np.sqrt(n)/(1+n)
    t = np.sinh(np.arctanh(np.sin(p))-s*np.arctanh(s*np.sin(p)))
    xi, eta = np.arctan2(t, np.cos(l)), np.arctanh(np.sin(l)/np.sqrt(1+t*t))
    a = (n/2-2*n*n/3+5*n**3/16, 13*n*n/48-3*n**3/5, 61*n**3/240)
    x = eta+sum(q*np.cos(2*k*xi)*np.sinh(2*k*eta) for k, q in enumerate(a, 1))
    y = xi+sum(q*np.sin(2*k*xi)*np.cosh(2*k*eta) for k, q in enumerate(a, 1))
    return 500000+scale*x, scale*y+np.where(np.asarray(lat) < 0, 1e7, 0)


def tile(lat, east):
    """Zone, latitude band and 100 km square of the MGRS grid."""
    z = zone(lat, east)
    band = 'CDEFGHJKLMNPQRSTUVWX'[min(19, int((lat+80)//8))]
    x, y = utm(lat, east, z)
    column = ('ABCDEFGH', 'JKLMNPQR', 'STUVWXYZ')[(z-1) % 3][int(x//1e5)-1]
    row = 'ABCDEFGHJKLMNPQRSTUV'[(int(y//1e5)+(5 if z % 2 == 0 else 0)) % 20]
    return z, band, column+row


def fetch(url, name, online):
    """A small file, cached under a readable name."""
    path = CACHE.parent/'satellite'/name
    if not path.exists():
        if not online:
            raise Offline('Satellite scenes for this place and date are not cached. Use --online once.')
        for attempt in range(3):
            try:
                with urllib.request.urlopen(url, timeout=40) as r:
                    store(path, r.read())
                break
            except OSError as why:
                if getattr(why, 'code', 0) == 404:
                    store(path, b'')
                elif attempt == 2:
                    raise ValueError(f'Cannot reach {url}: {why}') from why
    return path.read_bytes()


def passes(square, day, online, days=40):
    """Scenes of one square around a date, best first. Fewer clouds and closer in time win."""
    z, band, letters = square
    months = sorted({((day+timedelta(days=d)).year, (day+timedelta(days=d)).month) for d in (-days, 0, days)})
    names = []
    for year, month in months:
        folder = f'{ROOT}{z}/{band}/{letters}/{year}/{month}/'
        today = datetime.now(timezone.utc)
        stamp = f'-{today:%Y%m%d}' if (today-datetime(year, month, 1, tzinfo=timezone.utc)).days < 45 else ''
        text = fetch(f'{BUCKET}?list-type=2&prefix={folder}&delimiter=/', f'list-{z}{band}{letters}-{year}-{month}{stamp}.xml', online).decode()
        names += [(folder, s) for s in re.findall(r'<Prefix>[^<]*/(S2[^/<]+)/</Prefix>', text)]
    near = [(f, s) for f, s in names if abs((datetime.strptime(s.split('_')[2], '%Y%m%d')-day).days) <= days]

    def one(item):
        folder, s = item
        raw = fetch(f'{BUCKET}{folder}{s}/{s}.json', s+'.json', online)
        if not raw:
            return None
        q = json.loads(raw)['properties']
        away = abs((datetime.strptime(s.split('_')[2], '%Y%m%d')-day).days)
        poor = q.get('eo:cloud_cover', 100)+.5*q.get('s2:nodata_pixel_percentage', 0)+1.*away
        return poor, s, f'{BUCKET}{folder}{s}/', q['datetime'], 0 if q.get('earthsearch:boa_offset_applied', True) or float(q.get('s2:processing_baseline', 0)) < 4 else 1000
    with ThreadPoolExecutor(16) as pool:
        return sorted(filter(None, pool.map(one, near)))


def window(url, x, y, step, online, classes=False):
    """Pixels of a UTM raster at the given coordinates. NaN outside."""
    t = Tiff(url, online, 1 << 16)
    p = t.projection()
    h, w, _ = t.shape()
    want = max(1., step/p['scale'])
    level = max(i for i in range(len(t.levels)) if w/t.shape(i)[1] <= want*1.05)
    hh, ww, _ = t.shape(level)
    k = p['scale']*w/ww
    u, v = (x-p['x0'])/k-.5, (p['y0']-y)/k-.5
    ok = (u >= 0) & (v >= 0) & (u <= ww-1) & (v <= hh-1)
    out = np.full(x.shape, np.nan, 'f')
    if not ok.any():
        return out, t.file.provenance()
    u, v = u[ok], v[ok]
    c, r = int(u.min()), int(v.min())
    a = t.read(np.arange(r, min(hh, int(v.max())+2)), (c, min(ww, int(u.max())+2)), level)[..., 0].astype('f')
    u, v = np.minimum(u-c, a.shape[1]-1.001), np.minimum(v-r, a.shape[0]-1.001)
    if classes:
        out[ok] = a[np.round(v).astype(int), np.round(u).astype(int)]
        return out, t.file.provenance()
    i, j = u.astype(int), v.astype(int)
    f, g = u-i, v-j
    out[ok] = (a[j, i]*(1-f)+a[j, i+1]*f)*(1-g)+(a[j+1, i]*(1-f)+a[j+1, i+1]*f)*g
    return out, t.file.provenance()


def grow(mask, r):
    """Widen a mask, because clouds have soft edges."""
    for axis in (0, 1):
        for s in range(1, r+1):
            mask = mask | np.roll(mask, s, axis) | np.roll(mask, -s, axis)
    return mask


def true_offset(base, claimed, grid, square, online):
    """The scene record sometimes says that 1000 must be subtracted when it already was. Look at the pixels.

    Blue light from land and water stays far below 1000 (10 percent) in most pixels, so an offset shows.
    """
    if not claimed:
        return 0
    lat, east, step = (g[::4, ::4] if i < 2 else g*4 for i, g in enumerate(grid))
    v, _ = window(base+'B02.tif', *utm(lat, east, square[0]), step, online)
    v = v[np.isfinite(v) & (v > 0)]
    return claimed if len(v) and np.percentile(v, 2) >= claimed else 0


def color(grids, utc, online=False, most=4):
    """Reflectance over (lat, east, step) grids. Unseen ground stays NaN. Also the passes used."""
    day = datetime.strptime(utc[:10], '%Y-%m-%d')
    shifted = day.year < FIRST+1
    now = datetime.now(timezone.utc).replace(tzinfo=None)
    if shifted or day > now-timedelta(days=10):
        # No pass exists for this date. The same season of a covered year is the closest thing.
        year = 2021 if shifted else now.year-1
        day = day.replace(year=year, day=min(day.day, 28))
        shifted = True
    out = [np.full((*g[0].shape, 3), np.nan, 'f') for g in grids]
    a, b, _ = grids[-1]
    pick = np.linspace(0, a.shape[0]-1, 5).astype(int)
    squares = {tile(float(a[j, i]), float(b[j, i])): None for j in pick for i in pick if -80 < a[j, i] < 84}
    used = {}

    def one(square):
        found = []
        mine = [np.full(o.shape, np.nan, 'f') for o in out]
        for _, name, base, when, offset in passes(square, day, online)[:most]:
            fresh = False
            offset = true_offset(base, offset, grids[-1], square, online)
            for (lat, east, step), m in zip(grids, mine):
                x, y = utm(lat, east, square[0])
                hole = np.isnan(m[..., 0])
                if hole.mean() < .005:
                    continue
                kind, _ = window(base+'SCL.tif', x, y, max(step, 20), online, True)
                bad = grow(np.isin(kind, (3, 8, 9, 10)), max(1, round(60/step)))
                good = hole & np.isin(kind, CLEAR) & ~bad
                if good.mean() < .002:
                    continue
                for q, layer in enumerate(('B04', 'B03', 'B02')):
                    v, _ = window(f'{base}{layer}.tif', x, y, step, online)
                    m[..., q] = np.where(good & (v > 0), np.maximum(1, v-offset)/10000, m[..., q])
                fresh = True
            if fresh:
                found.append(dict(scene=name, taken=when))
            seen = [np.isfinite(m[..., 0]).mean() for m in mine]
            if min(seen) > .985:
                break
        return mine, found
    with ThreadPoolExecutor(3) as pool:
        for square, (mine, found) in zip(squares, pool.map(one, squares)):
            for o, m in zip(out, mine):
                hole = np.isnan(o[..., 0]) & np.isfinite(m).all(-1)
                o[hole] = m[hole]
            if found:
                used[f'{square[0]}{square[1]}{square[2]}'] = found
    return out, dict(credit=CREDIT, passes=used, other_year=shifted, wanted=utc[:10], covered=[round(float(np.isfinite(o[..., 0]).mean()), 3) for o in out])
