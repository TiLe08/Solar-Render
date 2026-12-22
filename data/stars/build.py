"""Rebuild catalog.npz and glow.npz from the star catalogs that NAIF distributes.

Only needed to change the magnitude limit or the maps. It takes about 20 minutes, 2.5 GB of
disk and `pip install spiceypy scipy healpy pyarrow`. First run `python data/stars/gaia.py FOLDER`. Download hipparcos.xdb.Z and tycho2.xdb.Z from
https://naif.jpl.nasa.gov/pub/naif/generic_kernels/stars/ and the program tobin from
https://naif.jpl.nasa.gov/naif/utilities.html, unpack with gzip -d, convert with
`tobin tycho2.xdb tycho2.bdb`, then run `python data/stars/build.py FOLDER`. For glowing gas, save
https://lambda.gsfc.nasa.gov/data/foregrounds/halpha/lambda_halpha_fwhm06_0512.fits as halpha.fits.
"""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LIMIT = 9.  # Fainter stars go into the glow map.
FIELDS = ('RA', 'DEC', 'RA_EPOCH', 'DEC_EPOCH', 'RA_PM', 'DEC_PM', 'VISUAL_MAGNITUDE', 'PARLAX')
# Galactic axes in ICRF (Hipparcos catalog, vol. 1, eq. 1.5.11).
GALACTIC = np.array([[-.0548755604, -.8734370902, -.4838350155],
                     [.4941094279, -.4448296300, .7469822445],
                     [-.8676661490, -.1980763734, .4559837762]])
# Typical B-V by spectral class, from this Hipparcos and Tycho-2 match.
CLASSES = dict(O=-.25, B=-.05, A=.12, F=.4, G=.75, K=1.2, M=1.6)


def read(job):
    import spiceypy as spice
    path, segment, part, parts = job
    h = spice.ekopr(str(path))
    n = spice.ekssum(h, segment).nrows
    rows = range(n*part//parts, n*(part+1)//parts)
    values = np.array([[spice.ekrced(h, segment, r, c)[1][0] for c in FIELDS] for r in rows])
    kinds = [spice.ekrcec(h, segment, r, 'SPECTRAL_TYPE', 8) for r in rows]
    return values, np.array(['' if null else v[0].strip() for _, v, null in kinds])


def table(path):
    with ProcessPoolExecutor() as pool:
        parts = list(pool.map(read, [(path, s, p, 4) for s in (0, 1) for p in range(4)]))
    return np.vstack([p[0] for p in parts]), np.concatenate([p[1] for p in parts])


def vectors(ra, dec):
    r, d = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(d)*np.cos(r), np.cos(d)*np.sin(r), np.sin(d)], -1)


def to_v(g, c):
    """Gaia G to Johnson V, and BP-RP to B-V (Gaia DR3 documentation, table 5.9, and matched stars)."""
    c = np.clip(np.where(np.isfinite(c), c, 1.), -.4, 4)
    return (g+.02704-.01424*c+.2156*c**2-.01426*c**3,
            np.interp(c, [-.4, -.2, 0, .4, .82, 1.1, 1.5, 2., 3., 4.], [-.3, -.17, .01, .34, .65, .92, 1.27, 1.5, 1.75, 2.2]))


def gaia(folder):
    cells, single = np.zeros((3, 3, 786432)), []
    for path in sorted(folder.glob('*.npz')):
        with np.load(path) as f:
            for k in range(3):
                np.add.at(cells[k], (f['s'], f['u']), f['f'][k])
            single.append(f['b'])
    return cells, np.vstack(single)


def build(hip, spectral, tycho, codes, cells, single, gas=None):
    import healpy
    from scipy.ndimage import gaussian_filter
    from scipy.spatial import cKDTree
    # In this edition of Tycho-2 the spectral type holds B-V in hundredths.
    color = np.array([float(c[:3])/100 if c[:3].lstrip('-').isdigit() else np.nan for c in codes])
    h, t = vectors(hip[:, 0], hip[:, 1]), vectors(tycho[:, 0], tycho[:, 1])
    gap, near = cKDTree(t).query(h)
    # Where the detector saturated, the spectral class is the better color.
    kind = np.array([CLASSES.get(s[:1], np.nan) for s in spectral])
    sub = np.array([float(s[1]) if s[1:2].isdigit() else 5. for s in spectral])
    order = 'OBAFGKM'
    for i, s in enumerate(spectral):
        k = order.find(s[:1]) if s else -1
        if 0 <= k < 6:
            nxt = CLASSES[order[k+1]]
            kind[i] += (nxt-kind[i])*(sub[i]-5)/10 if sub[i] >= 5 else (kind[i]-CLASSES[order[max(k-1, 0)]])*(sub[i]-5)/10
    seen = np.where(gap < 3/206265, color[near], np.nan)
    use = np.where((hip[:, 6] < 3) & np.isfinite(kind) | ~np.isfinite(seen), kind, seen)
    # Tycho-2 adds what Hipparcos lacks between magnitudes 7 and 9. Keep out second entries of close pairs.
    lone = (cKDTree(h).query(t)[0] > 10/206265) & (tycho[:, 6] < LIMIT) & (tycho[:, 6] > 6)
    bright = hip[:, 6] < LIMIT
    rows = np.vstack([hip[bright], tycho[lone]])
    bv = np.concatenate([use[bright], color[lone]])
    # Move every star from its own epoch to J2000. RA motion is per year of the coordinate itself.
    ra = (rows[:, 0]+(50-rows[:, 2])*rows[:, 4]) % 360
    dec = rows[:, 1]+(50-rows[:, 3])*rows[:, 5]
    motion = np.c_[rows[:, 4]*np.cos(np.radians(dec)), rows[:, 5]]*3.6e6
    v, parallax = rows[:, 6], rows[:, 7]*3.6e6

    # Better distances from Gaia, whose positions are for 2016.
    size = 2**29
    where = np.stack(healpy.pix2vec(size, single[:, 0].astype(np.int64), nest=True), -1)
    gv, gbv = to_v(single[:, 1], single[:, 2])
    later = vectors(ra+16*rows[:, 4], dec+16*rows[:, 5])
    gap, near = cKDTree(where).query(later)
    match = (gap < 4/206265) & (np.abs(gv[near]-v) < 1.2) & (single[near, 3] > .05)
    parallax = np.where(match, single[near, 3], parallax)
    # The rest gets a typical distance for its color: main sequence if blue, giant if red.
    lost = ~(parallax > .05)
    guess = 10**((np.interp(np.nan_to_num(bv, nan=.6), [-.3, 0, .5, 1, 1.6], [-3, .5, 3, .8, -.5])-v-5)/5)*1000
    parallax = np.where(lost, guess, parallax)
    print(f'{match.mean():.1%} distances from Gaia, {lost.mean():.1%} estimated')
    # Faint neighbors, which become bright from other stars nearby.
    add = (single[:, 3] > 20) & (gv >= LIMIT) & (gv < 15.5) & (cKDTree(later).query(where)[0] > 4/206265)
    a = np.degrees(np.arctan2(where[add, 1], where[add, 0])) % 360
    ra, dec = np.r_[ra, a], np.r_[dec, np.degrees(np.arcsin(where[add, 2]))]
    motion = np.vstack([motion, np.zeros((add.sum(), 2))])
    v, bv, parallax = np.r_[v, gv[add]], np.r_[bv, gbv[add]], np.r_[parallax, single[add, 3]]

    bv = np.clip(np.where(np.isfinite(bv), bv, .6), -.35, 2.2)
    motion[np.hypot(*motion.T) < 30] = 0  # Below 0.05 arcminutes in a century.
    o = np.argsort(v, kind='stable')
    np.savez_compressed(HERE/'catalog.npz', ra=np.uint32(np.round(ra[o]*36000)), dec=np.int32(np.round(dec[o]*36000)),
                        motion=np.int16(np.round(motion[o])), magnitude=np.int16(np.round(v[o]*100)),
                        color=np.int16(np.round(bv[o]*100)), parallax=np.uint32(np.maximum(1, np.round(parallax[o]*100))))
    print((v < LIMIT).sum(), 'stars and', add.sum(), 'faint neighbors within 50 pc')

    # Light of everything else, from Gaia, on a galactic grid of a quarter degree.
    h, w = 720, 1440
    p, q = np.meshgrid((np.arange(w)+.5)/w*2*np.pi, np.radians((np.arange(h)+.5)/h*180-90))
    sky = np.stack([np.cos(q)*np.cos(p), np.cos(q)*np.sin(p), np.sin(q)], -1)@GALACTIC
    area = 41252.96/786432
    flux, weighted, known = cells[:, 1]+cells[:, 2]
    c = np.where(known > 0, weighted/np.maximum(known, 1e-12), .9)
    # Between G 10 and the drawing limit in V.
    rest = (gv >= LIMIT) & (single[:, 1] < 10)
    cell = healpy.vec2pix(256, *where[rest].T, nest=True)
    vf = flux*10**(-.4*(to_v(0, c)[0]))+np.bincount(cell, 10**(-.4*(gv[rest]-10)), len(flux))
    bvc = to_v(0, c)[1]
    # Smooth over a cell and its neighbors, so that single stars leave no squares.
    fine = healpy.reorder(np.stack([vf, vf*bvc]), n2r=True)
    fine = np.stack([healpy.smoothing(m, sigma=np.radians(.2)) for m in fine])
    pix = healpy.vec2ang(sky.reshape(-1, 3))
    light, tone = (healpy.get_interp_val(m, *pix).reshape(h, w) for m in fine)
    light = np.maximum(light, 1e-3)/area
    tone = np.clip(tone/area/light, 0, 2.2)
    out = dict(light=np.uint8(np.clip(np.round(np.log2(light+1)*16), 0, 255)), color=np.uint8(np.round(tone*50)*2))
    if gas is not None:
        # H alpha in Rayleigh (Finkbeiner 2003), ring-ordered HEALPix in galactic coordinates. Twice as fine.
        p, z = np.meshgrid((np.arange(2*w)+.5)/w*np.pi, np.radians((np.arange(2*h)+.5)/h*90-90))
        g = healpy.get_interp_val(np.maximum(gas, 0), np.pi/2-z, p)
        out['gas'] = np.uint8(np.clip(np.round(np.log2(g+1)*18), 0, 255))
    np.savez_compressed(HERE/'glow.npz', **out)
    a = np.cos(q)
    print('light of the map', (light*a).sum()/a.sum(), 'and of drawn stars', (10**(-.4*(v[v < LIMIT]-10))).sum()/41252.96, 'S10')


if __name__ == '__main__':
    folder = Path(sys.argv[1])
    gas = None
    if (folder/'halpha.fits').exists():
        import healpy
        gas = healpy.read_map(folder/'halpha.fits')
    build(*table(folder/'hipparcos.bdb'), *table(folder/'tycho2.bdb'), *gaia(folder/'gaia'), gas)
