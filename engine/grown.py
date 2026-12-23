"""Library of clouds grown by a small weather model, engine/weather/grow.cpp.

Growing takes minutes to an hour. Scenes only place the finished clouds, turned, mirrored and scaled, which costs
nothing. Each file in library/clouds/grown holds one cloud: the distance to its surface and its water, one byte each.

    python3 -m engine.grown grow fair 256 256 128 16 24 6 11 OUT     run the model, see grow.cpp for the arguments
    python3 -m engine.grown pack OUT-018.f32 256 256 128 16 fair NAME   cut out the clouds and store them
"""
import json
import lzma
import subprocess
import sys
from pathlib import Path

import numpy as np

from engine.bundle import ROOT

GROWN = ROOT/'library/clouds/grown'
KINDS = ('fair', 'congestus', 'storm')
EDGE = .02  # g/kg of water that counts as cloud
FILTER = [dict(id=lzma.FILTER_LZMA2, preset=9)]


def cut(water, dx, kind, rain=None, least=320):
    """Single clouds out of a snapshot with periodic sides: (distance in m, water in g/m3, rain below, base in cells)."""
    from scipy import ndimage as nd
    nz, ny, nx = water.shape
    z = (np.arange(nz)+.5)*dx
    area = (water > EDGE).sum((1, 2))
    start = next(k for k in range(nz) if z[k] > 400 and area[k] > .35*area[k:k+max(4, int(500/dx))].max() > 0)
    water = np.where(np.arange(nz)[:, None, None] < start, 0, water)
    # Turn the box so that its sides run where there is least cloud.
    for axis in (1, 2):
        s = nd.uniform_filter1d((water > EDGE).sum(tuple({0, 1, 2}-{axis})).astype(float), 9, mode='wrap')
        water = np.roll(water, -int(s.argmin()), axis)
        rain = None if rain is None else np.roll(rain, -int(s.argmin()), axis)
    mask, count = nd.label(water > EDGE, np.ones((3, 3, 3)))
    size = np.bincount(mask.ravel())
    size[0] = 0
    order = [i for i in np.argsort(-size)[:12] if size[i]*dx**3 > (least**3 if kind != 'storm' else 1e11)]
    for i in order[:1] if kind != 'fair' else order:
        box = nd.find_objects((mask == i).astype(int))[0]
        if any(b.start < 2 or b.stop > n-2 for b, n in zip(box[1:], (ny, nx))):
            print('left out a cloud that touches the side')
            continue
        pad = 9
        y0, y1, x0, x1 = max(0, box[1].start-pad), min(ny, box[1].stop+pad), max(0, box[2].start-pad), min(nx, box[2].stop+pad)
        top = min(nz, box[0].stop+pad)
        part = (slice(start, top), slice(y0, y1), slice(x0, x1))
        others = np.isin(mask[part], [j for j in order if j != i])  # Small shreds nearby stay.
        q = np.where(others, 0, water[part])
        # Distance to the surface where the water passes EDGE, finer than a cell. The base is open, or it would count as a surface.
        wide = np.concatenate([q[:1]]*12+[q])
        inside = wide > EDGE
        d = np.where(inside, nd.distance_transform_edt(inside)-.5, .5-nd.distance_transform_edt(~inside))
        d = nd.gaussian_filter(d, .7)[12:]
        for axis, n in ((1, y1-y0), (2, x1-x0)):  # Loose shreds that reach the side end there, but not flat.
            i = np.arange(n)
            d = np.minimum(d, np.minimum(i, n-1-i).reshape([-1 if k == axis else 1 for k in range(3)])-1.)
        if kind != 'fair':  # Boiling towers are as dense at their edge as inside, and the renderer lets lobes grow out of it.
            q = nd.gaussian_filter(nd.grey_dilation(q, size=(5, 7, 7)), 1.)
        yield d*dx, q*1.15*np.exp(-z[start:top]/9500)[:, None, None], None if rain is None else fallen(rain, start, kind, dx)[y0:y1, x0:x1], start


def fallen(rain, start, kind, dx):
    """Rain at the base. A young tower still holds it, so there it is the rain about to fall."""
    if kind == 'storm':
        return rain[max(0, start-2):start+1].mean(0)
    from scipy import ndimage as nd
    return nd.gaussian_filter(rain[:start+int(2500/dx)].max(0), 250/dx, mode='wrap')


def pack(name, kind, d, q, rain, dx, about=''):
    GROWN.mkdir(exist_ok=True)
    nz, ny, nx = d.shape
    head = dict(kind=kind, nx=nx, ny=ny, nz=nz, cell_m=dx, about=about)
    a = np.clip(np.rint(d/dx*8+128), 0, 255).astype('u1')
    b = np.clip(np.rint(255*np.sqrt(q/8)), 0, 255).astype('u1')
    b = np.where(d < -(2 if kind == 'fair' else 5)*dx, 0, b)
    c = np.zeros((ny, nx), 'u1') if rain is None else np.clip(np.rint(255*rain/max(1e-6, np.percentile(rain, 99.5))), 0, 255).astype('u1')
    data = np.concatenate([np.diff(v, axis=-1, prepend=np.uint8(0)).ravel() for v in (a, b, c)]).tobytes()
    f = GROWN/(name+'.cloud')
    f.write_bytes(json.dumps(head).encode()+b'\n'+lzma.compress(data, format=lzma.FORMAT_RAW, filters=FILTER))
    print(f'{f.relative_to(ROOT)}  {nx} x {ny} x {nz} cells of {dx:g} m, {f.stat().st_size/1e6:.2f} MB')


def read(path):
    raw = Path(path).read_bytes()
    line, data = raw.split(b'\n', 1)
    h = json.loads(line)
    n = h['nx']*h['ny']
    v = np.frombuffer(lzma.decompress(data, format=lzma.FORMAT_RAW, filters=FILTER), 'u1')
    if len(v) != n*(2*h['nz']+1):
        raise ValueError(f'{path} is damaged')
    return h, np.cumsum(v.reshape(-1, h['nx']), axis=1, dtype='u1')


def shapes(kind):
    """Names of the grown clouds of one kind, in the order in which write() stores them."""
    out = []
    for f in sorted(GROWN.glob('*.cloud')):
        with open(f, 'rb') as g:
            if json.loads(g.readline())['kind'] == kind:
                out.append(f.stem)
    return out


def write(folder, forms):
    """Put the clouds that these layers need into folder/grown for engine/weather/clouds.hpp."""
    want = {k for f, ks in (('heaps', ('fair', 'congestus')), ('storm', ('storm',))) if f in forms for k in ks}
    with open(Path(folder)/'grown', 'wb') as out:
        for f in sorted(GROWN.glob('*.cloud')) if want else []:
            with open(f, 'rb') as g:
                if json.loads(g.readline())['kind'] not in want:
                    continue
            h, v = read(f)
            np.array([KINDS.index(h['kind']), h['nx'], h['ny'], h['nz']], 'i4').tofile(out)
            np.array([h['cell_m']], 'f4').tofile(out)
            v.tofile(out)


def main(a):
    if a[:1] == ['grow'] and len(a) == 10:
        exe = ROOT/'.build/grow'
        exe.parent.mkdir(exist_ok=True)
        subprocess.run(['g++', '-O3', '-march=native', '-ffast-math', '-fopenmp', '-std=c++20', str(ROOT/'engine/weather/grow.cpp'), '-o', str(exe)], check=True)
        return subprocess.run([str(exe), *a[1:]]).returncode
    if a[:1] == ['pack'] and len(a) == 8:
        nx, ny, nz, dx = int(a[2]), int(a[3]), int(a[4]), float(a[5])
        q = np.fromfile(a[1], 'f4').reshape(nz, ny, nx)
        r = Path(a[1][:-4]+'-rain.f32')
        r = np.fromfile(r, 'f4').reshape(nz, ny, nx) if a[6] != 'fair' and r.exists() else None
        for i, (d, w, rain, start) in enumerate(cut(q, dx, a[6], r)):
            pack(a[7]+('' if a[6] != 'fair' else f'-{i+1}'), a[6], d, w, rain, dx, Path(a[1]).stem)
        return 0
    print(__doc__)
    return 2


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
