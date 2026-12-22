"""Windowed reads from global TIFF mosaics that stay on the archive's server.

Handles the two layouts the planetary archives use: uncompressed single-row strips, and
tiled cloud-optimized files with overviews (uncompressed or JPEG). Only the requested
rows or tiles are downloaded.
"""
import io
import struct

import numpy as np
from PIL import Image

from observations.remote import Remote

SIZES = {1: 1, 2: 1, 3: 2, 4: 4, 5: 8, 6: 1, 7: 1, 8: 2, 9: 4, 10: 8, 11: 4, 12: 8, 13: 4, 16: 8, 17: 8, 18: 8}
CODES = {1: 'B', 3: 'H', 4: 'I', 8: 'h', 9: 'i', 11: 'f', 12: 'd', 13: 'I', 16: 'Q', 17: 'q', 18: 'Q'}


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
        if self._value(t, 259, 1) != 1 or self._value(t, 317, 1) != 1 or (bands > 1 and self._value(t, 284, 1) != 1 and self._value(t, 278) != 1):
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

    def _tiles(self, rows, x, n, level):
        t = self.levels[level]
        h, w, bands = self.shape(level)
        tw, th = self._value(t, 322), self._value(t, 323)
        method = self._value(t, 259, 1)
        if method not in (1, 7) or (bands > 1 and self._value(t, 284, 1) != 1):
            raise ValueError('Unsupported tile compression in '+self.file.url)
        across = -(-w//tw)
        need = sorted({int(r)//th*across+c for r in rows for c in range(x//tw, (x+n-1)//tw+1)})
        first = need[0]
        offs = self._values(t, 324, first, need[-1]-first+1)
        sizes = self._values(t, 325, first, need[-1]-first+1)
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
                    raise ValueError('Empty tile in '+self.file.url)
                if method == 7:
                    with Image.open(io.BytesIO(tables+raw[2:] if tables else raw)) as im:
                        tile = np.asarray(im).reshape(th, tw, bands)
                else:
                    tile = np.frombuffer(raw, self.dtype(level)).reshape(th, tw, bands)
                left = k % across*tw
                a, b = max(left, x), min(left+tw, x+n)
                out[pick, a-x:b-x] = tile[rows[pick]-row*th, a-left:b-left]
        return out
