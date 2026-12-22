"""Windowed reads from global TIFF mosaics that stay on the archive's server.

Handles the layouts the planetary archives use: uncompressed strips, and tiled files with
overviews (uncompressed, JPEG, LZW, PackBits or Deflate). Only the requested rows or tiles are
downloaded. Field samples a product at given coordinates in its own map projection.
"""
import io
import struct
import zlib

import numpy as np
from PIL import Image

from observations.remote import Remote

SIZES = {1: 1, 2: 1, 3: 2, 4: 4, 5: 8, 6: 1, 7: 1, 8: 2, 9: 4, 10: 8, 11: 4, 12: 8, 13: 4, 16: 8, 17: 8, 18: 8}
CODES = {1: 'B', 3: 'H', 4: 'I', 8: 'h', 9: 'i', 11: 'f', 12: 'd', 13: 'I', 16: 'Q', 17: 'q', 18: 'Q'}


def expand(raw, method, width, height):
    """Unpack one LZW or PackBits block through libtiff by wrapping it in a minimal TIFF file."""
    tags = [(256, 4, width), (257, 4, height), (258, 3, 8), (259, 3, method), (262, 3, 1), (273, 4, 122),
            (277, 3, 1), (278, 4, height), (279, 4, len(raw))]
    head = b'II*\0'+struct.pack('<IH', 8, len(tags))
    body = b''.join(struct.pack('<HHI', t, k, 1)+(struct.pack('<HH', v, 0) if k == 3 else struct.pack('<I', v)) for t, k, v in tags)
    with Image.open(io.BytesIO((head+body+bytes(4)).ljust(122, b'\0')+raw)) as im:
        return im.tobytes()


def unfilter(raw, method, predictor, dtype, height, width, bands):
    """Decompress one TIFF block and undo its predictor."""
    if method == 1:
        data = raw
    elif method in (8, 32946):
        data = zlib.decompress(raw)
    elif method in (5, 32773):
        # Unpack as bytes, so that sample type and byte order stay out of libtiff's hands.
        data = expand(raw, method, width*bands*dtype.itemsize, height)
    else:
        raise ValueError(f'TIFF compression {method} is not supported')
    if predictor == 1:
        return np.frombuffer(data, dtype).reshape(height, width, bands)
    if predictor == 2:
        whole = np.dtype(f'u{dtype.itemsize}')
        a = np.frombuffer(data, whole.newbyteorder(dtype.byteorder)).reshape(height, width, bands)
        return np.cumsum(a, 1, dtype=whole).view(dtype.newbyteorder('='))
    if predictor == 3:
        n = dtype.itemsize
        a = np.frombuffer(data, 'u1').reshape(height, width*bands*n)
        a = a.reshape(height, -1, bands)
        a = np.cumsum(a, 1, dtype='u1').reshape(height, n, width*bands)
        return a.transpose(0, 2, 1).copy().view(f'>f{n}').reshape(height, width, bands)
    raise ValueError(f'TIFF predictor {predictor} is not supported')


class Tiff:
    def __init__(self, url, online=False, block=4096):
        self.file = f = Remote(url, online, block)
        head = f.read(0, 16)
        if head[:2] not in (b'II', b'MM'):
            raise ValueError('Not a TIFF: '+url)
        self.end = '<' if head[:2] == b'II' else '>'
        self.big = struct.unpack(self.end+'H', head[2:4])[0] == 43
        at = struct.unpack(self.end+'Q', head[8:16])[0] if self.big else struct.unpack(self.end+'I', head[4:8])[0]
        self.levels = []
        while at:
            tags, at = self._directory(at)
            if self._value(tags, 254, 0) in (0, 1):
                self.levels.append(tags)
        self.levels.sort(key=lambda t: -self._value(t, 256))

    def _directory(self, at):
        n, entry, word = (8, 20, 'Q') if self.big else (2, 12, 'I')
        count = struct.unpack(self.end+('Q' if self.big else 'H'), self.file.read(at, n))[0]
        raw = self.file.read(at+n, count*entry+struct.calcsize(word))
        inline = 8 if self.big else 4
        tags = {}
        for i in range(count):
            e = raw[i*entry:(i+1)*entry]
            tag, kind, k = struct.unpack(self.end+'HH'+word, e[:entry-inline])
            size = SIZES.get(kind, 1)*k
            where = None if size <= inline else struct.unpack(self.end+word, e[entry-inline:])[0]
            tags[tag] = (kind, k, where, e[entry-inline:][:size])
        return tags, struct.unpack(self.end+word, raw[count*entry:])[0]

    def _values(self, tags, tag, start=0, count=None):
        kind, k, where, raw = tags[tag]
        count = k-start if count is None else count
        size = SIZES[kind]
        if where is not None:
            raw = self.file.read(where+start*size, count*size)
        else:
            raw = raw[start*size:(start+count)*size]
        if kind in (2, 7):
            return raw
        return np.frombuffer(raw, self.end+CODES[kind])

    def _value(self, tags, tag, default=None):
        return default if tag not in tags else self._values(tags, tag, 0, 1)[0].item()

    def shape(self, level=0):
        t = self.levels[level]
        return self._value(t, 257), self._value(t, 256), self._value(t, 277, 1)

    def dtype(self, level=0):
        t = self.levels[level]
        code = {1: 'u', 2: 'i', 3: 'f'}[self._value(t, 339, 1)]
        return np.dtype(f'{self.end}{code}{self._value(t, 258, 1)//8}')

    def nodata(self):
        tag = self.levels[0].get(42113)
        try:
            return float(self._values(self.levels[0], 42113).split(b'\0')[0]) if tag else None
        except ValueError:
            return None

    def grid(self):
        """Western edge (degrees east), northern edge and pixels per degree from the GeoTIFF tags."""
        t = self.levels[0]
        h, w, _ = self.shape()
        if 33922 not in t or 33550 not in t:
            raise ValueError('No georeferencing in '+self.file.url)
        tie, size = self._values(t, 33922), self._values(t, 33550)
        keys = self._values(t, 34735).reshape(-1, 4)
        real = self._values(t, 34736) if 34736 in t else []
        def key(code):
            for k, place, _, v in keys[1:]:
                if k == code:
                    return float(real[v]) if place == 34736 else int(v)
        x, y = tie[3]-tie[0]*size[0], tie[4]+tie[1]*size[1]
        if key(1024) == 1:
            ref = key(2057) or 0
            center = next((c for c in map(key, (3088, 3080, 3084)) if c is not None), 0.)
            if not ref:
                raise ValueError('Projection radius missing in '+self.file.url)
            k = 180/np.pi/ref
        else:
            center, k = 0., 1.
        ppd = 1/(size[0]*k)
        # Archives round the pixel scale. A global product must span exactly one turn.
        if abs(w/ppd-360) < 360*2/w+.05:
            ppd = w/360
            west = (center+x*k) if abs(x*k+180) > .1 else center-180
            north = 90. if abs(y*k-90) < .1 else float(y*k)
        else:
            west, north = center+x*k, float(y*k)
        return float((west+180) % 360-180), north, float(ppd)

    def projection(self):
        """Pixel mapping of a map-projected product: kind, center and scales."""
        t = self.levels[0]
        if 34735 not in t:
            return None
        tie, size = self._values(t, 33922), self._values(t, 33550)
        keys = {int(k): (float(self._values(t, 34736)[v]) if place == 34736 else int(v))
                for k, place, _, v in self._values(t, 34735).reshape(-1, 4)[1:] if place in (0, 34736)}
        x0, y0 = float(tie[3]-tie[0]*size[0]), float(tie[4]+tie[1]*size[1])
        kind = {15: 'polar', 17: 'plate'}.get(keys.get(3075), 'other')
        if keys.get(1024) == 2:
            kind = 'degrees'
        return dict(kind=kind, x0=x0, y0=y0, scale=float(size[0]), radius=keys.get(2057, 0.),
                    lat=next((keys[c] for c in (3081, 3089, 3085, 3078) if c in keys), 0.),
                    east=next((keys[c] for c in (3095, 3088, 3080, 3084) if c in keys), 0.),
                    parallel=keys.get(3078, 0.))

    def level_for(self, width):
        """Smallest overview at least this wide."""
        return max((i for i in range(len(self.levels)) if self.shape(i)[1] >= width), default=0)

    def read(self, rows, cols, level=0):
        """Read the given row indices and a contiguous column range (start, stop).

        Columns may run past either edge and wrap around the planet. Rows are clamped.
        """
        h, w, bands = self.shape(level)
        rows = np.clip(np.asarray(rows, int), 0, h-1)
        start, stop = cols
        if stop-start > w:
            raise ValueError('Column window wider than the planet')
        out = np.empty((len(rows), stop-start, bands), self.dtype(level).newbyteorder('='))
        at = start
        while at < stop:
            x = at % w
            n = min(stop-at, w-x)
            part = self._tiles if 322 in self.levels[level] else self._strips
            out[:, at-start:at-start+n] = part(rows, x, n, level)
            at += n
        return out

    def _strips(self, rows, x, n, level):
        t = self.levels[level]
        _, w, bands = self.shape(level)
        if self._value(t, 259, 1) != 1:
            return self._packed_strips(rows, x, n, level)
        if self._value(t, 317, 1) != 1 or (bands > 1 and self._value(t, 284, 1) != 1 and self._value(t, 278) != 1):
            raise ValueError('Compressed strips are not supported: '+self.file.url)
        per, planar = self._value(t, 278, self.shape(level)[0]), bands > 1 and self._value(t, 284, 1) == 2
        dt = self.dtype(level)
        strips = rows//per
        lo, hi = int(strips.min()), int(strips.max())+1
        h = self.shape(level)[0]
        planes = range(bands) if planar else [0]
        step = dt.itemsize*(1 if planar else bands)
        spans, offsets = [], []
        for b in planes:
            base = -(-h//per)*b
            where = self._values(t, 273, base+lo, hi-lo)
            offsets.append([int(where[s-lo])+(int(r) % per)*w*step+x*step for s, r in zip(strips, rows)])
            spans += [(o, n*step) for o in offsets[-1]]
        self.file.prefetch(spans)
        data = [np.stack([np.frombuffer(self.file.read(o, n*step), dt) for o in column]) for column in offsets]
        return np.stack(data, 2) if planar else data[0].reshape(len(rows), n, bands)

    def _packed_strips(self, rows, x, n, level):
        """Compressed strips hold whole rows, so every strip that is touched is unpacked in full."""
        t = self.levels[level]
        h, w, bands = self.shape(level)
        if bands > 1 and self._value(t, 284, 1) == 2:
            raise ValueError('Compressed planar strips are not supported: '+self.file.url)
        per = self._value(t, 278, h)
        lo, hi = int(rows.min())//per, int(rows.max())//per+1
        offs, sizes = self._values(t, 273, lo, hi-lo), self._values(t, 279, lo, hi-lo)
        need = sorted({int(r)//per for r in rows})
        self.file.prefetch([(int(offs[k-lo]), int(sizes[k-lo])) for k in need])
        out = np.empty((len(rows), n, bands), self.dtype(level).newbyteorder('='))
        for k in need:
            raw = self.file.read(int(offs[k-lo]), int(sizes[k-lo]))
            strip = unfilter(raw, self._value(t, 259), self._value(t, 317, 1), self.dtype(level), min(per, h-k*per), w, bands)
            pick = rows//per == k
            out[pick] = strip[rows[pick]-k*per, x:x+n]
        return out

    def _tiles(self, rows, x, n, level, plane=None):
        t = self.levels[level]
        h, w, bands = self.shape(level)
        if bands > 1 and self._value(t, 284, 1) == 2:
            if plane is None:
                return np.concatenate([self._tiles(rows, x, n, level, k) for k in range(bands)], 2)
            bands = 1
        tw, th = self._value(t, 322), self._value(t, 323)
        method = self._value(t, 259, 1)
        predictor = self._value(t, 317, 1)
        across = -(-w//tw)
        need = sorted({int(r)//th*across+c for r in rows for c in range(x//tw, (x+n-1)//tw+1)})
        skip = (plane or 0)*across*-(-h//th)
        first = need[0]
        offs = self._values(t, 324, skip+first, need[-1]-first+1)
        sizes = self._values(t, 325, skip+first, need[-1]-first+1)
        self.file.prefetch([(int(offs[k-first]), int(sizes[k-first])) for k in need])
        tables = self._values(t, 347)[:-2] if 347 in t else b''
        out = np.empty((len(rows), n, bands), self.dtype(level).newbyteorder('='))
        band = {}
        for k in need:
            band.setdefault(k//across, []).append(k)
        for row, keys in band.items():
            pick = np.nonzero(rows//th == row)[0]
            for k in keys:
                raw = self.file.read(int(offs[k-first]), int(sizes[k-first]))
                if not raw:
                    tile = np.full((th, tw, bands), self.nodata() or 0, self.dtype(level))
                elif method == 7:
                    with Image.open(io.BytesIO(tables+raw[2:] if tables else raw)) as im:
                        tile = np.asarray(im).reshape(th, tw, bands)
                else:
                    tile = unfilter(raw, method, predictor, self.dtype(level), th, tw, bands)
                left = k % across*tw
                a, b = max(left, x), min(left+tw, x+n)
                out[pick, a-x:b-x] = tile[rows[pick]-row*th, a-left:b-left]
        return out


class Field:
    """One raster product sampled at planetocentric latitudes and east longitudes."""
    def __init__(self, url, online=False, west=None, scale=1., offset=0., band=0, block=1 << 16):
        self.tiff, self.scale, self.offset, self.band = Tiff(url, online, block), scale, offset, band
        h, w, _ = self.tiff.shape()
        p = self.tiff.projection() if west is None else None
        self.polar = p if p and p['kind'] == 'polar' else None
        self.local = p if p and p['kind'] == 'plate' and w*p['scale'] < p['radius'] else None
        if self.polar or self.local:
            self.pixel_m = p['scale']
        else:
            self.west, self.north, self.ppd = (west, 90., w/360) if west is not None else self.tiff.grid()
            self.pixel_m = None

    def spacing(self, radius):
        """Meters per pixel north to south."""
        return self.pixel_m or np.pi*radius/180/self.ppd

    def pixels(self, lat, east):
        """Fractional column and row of pixel centers in the full-size image."""
        lat, east = np.asarray(lat, float), np.asarray(east, float)
        if self.polar:
            p = self.polar
            south = -1 if p['lat'] < 0 else 1
            a = np.radians(east-p['east'])
            rho = 2*p['radius']*np.tan(np.pi/4-south*np.radians(lat)/2)
            return (rho*np.sin(a)-p['x0'])/p['scale']-.5, (p['y0']+south*rho*np.cos(a))/p['scale']-.5
        if self.local:
            p = self.local
            k = np.radians((east-p['east']+180) % 360-180)*np.cos(np.radians(p['parallel']))
            return (k*p['radius']-p['x0'])/p['scale']-.5, (p['y0']-np.radians(lat)*p['radius'])/p['scale']-.5
        w = self.tiff.shape()[1]
        mid = float(east.flat[east.size//2])
        turn = (east-mid+180) % 360-180+(mid-self.west) % 360
        return turn*self.ppd-.5, (self.north-lat)*self.ppd-.5

    def sample(self, lat, east, spacing=None, radius=None):
        """Smooth interpolation. Points outside the product or without data are NaN."""
        t = self.tiff
        h, w, _ = t.shape()
        x, y = self.pixels(lat, east)
        want = max(1., spacing/self.spacing(radius)) if spacing else 1.
        level = max(i for i in range(len(t.levels)) if w/t.shape(i)[1] <= want*1.01)
        hh, ww, _ = t.shape(level)
        x, y = (x+.5)*ww/w-.5, (y+.5)*hh/h-.5
        globe = not (self.polar or self.local) and abs(w/self.ppd-360) < .02
        # Without overviews, coarse grids read every k-th row only.
        skip = max(1, int(want*ww/w))
        valid = (y >= -.5) & (y <= hh-.5)
        if not globe:
            valid &= (x >= 0) & (x <= ww-1)
        out = np.full(x.shape, np.nan)
        if not valid.any():
            return out
        x, y = x[valid], np.clip(y[valid], 0, hh-1)
        r0, r1 = int(y.min())//skip-1, int(y.max())//skip+3
        c0, c1 = int(np.floor(x.min()))//skip*skip-skip, int(np.ceil(x.max()))+3*skip
        if globe and c1-c0 > ww:
            c0, c1 = 0, ww
        if not globe:
            c0, c1 = max(0, c0), min(ww, c1)
        rows = np.arange(r0, r1)*skip
        cells = len(rows)*(c1-c0)
        if cells > 1.5e8:
            raise ValueError('This elevation window is too large. Use a polar product for this site')
        data = t.read(rows, (c0, c1), level)[..., self.band]
        # NaN marks missing data in the archive files. A plain comparison cannot find it.
        blank = t.nodata()
        data = data.astype(float)
        if blank is not None:
            data[(data == blank) | (data < -1e30)] = np.nan
        data = data*self.scale+self.offset
        if skip > 1:
            n = data.shape[1]//skip
            data = data[:, :n*skip].reshape(len(rows), n, skip).mean(2)
            u = (x-c0-(skip-1)/2)/skip
        else:
            u = x-c0
        if globe and c1-c0 == ww:
            u %= data.shape[1]
            data = np.concatenate((data[:, -2:], data, data[:, :3]), 1)
            u += 2
        out[valid] = cubic(data, y/skip-r0, u)
        return out


def cubic(a, y, x):
    """Catmull-Rom interpolation with clamped edges. No facets, and exact at the samples."""
    h, w = a.shape
    i, j = np.floor(y).astype(int), np.floor(x).astype(int)
    f, g = y-i, x-j
    def weights(t):
        return ((-t+2)*t-1)*t/2, ((3*t-5)*t*t+2)/2, ((-3*t+4)*t+1)*t/2, (t-1)*t*t/2
    out = 0.
    wx = weights(g)
    for k, wy in enumerate(weights(f)):
        row = np.clip(i+k-1, 0, h-1)
        out = out+wy*sum(q*a[row, np.clip(j+m-1, 0, w-1)] for m, q in enumerate(wx))
    return out
