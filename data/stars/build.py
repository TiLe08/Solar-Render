"""Rebuild catalog.npz and glow.npz from the star catalogs that NAIF distributes.

Only needed to change the magnitude limit or the map. It takes about five minutes, 1.5 GB of
disk and `pip install spiceypy scipy`. Download hipparcos.xdb.Z and tycho2.xdb.Z from
https://naif.jpl.nasa.gov/pub/naif/generic_kernels/stars/ and the program tobin from
https://naif.jpl.nasa.gov/naif/utilities.html, unpack with gzip -d, convert with
`tobin tycho2.xdb tycho2.bdb`, then run `python data/stars/build.py FOLDER`.
"""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LIMIT = 9.  # Fainter stars go into the glow map.
FIELDS = ('RA', 'DEC', 'RA_EPOCH', 'DEC_EPOCH', 'RA_PM', 'DEC_PM', 'VISUAL_MAGNITUDE')
# Galactic axes in ICRF (Hipparcos catalog, vol. 1, eq. 1.5.11).
GALACTIC = np.array([[-.0548755604, -.8734370902, -.4838350155],
                     [.4941094279, -.4448296300, .7469822445],
                     [-.8676661490, -.1980763734, .4559837762]])
# Typical B-V by spectral class, from this Hipparcos and Tycho-2 match.
CLASSES = dict(O=-.25, B=-.05, A=.12, F=.4, G=.75, K=1.2, M=1.6)
# Light beyond the reach of Tycho-2. Integrated starlight at 0.55 micrometers is 577 nW/m2/sr over
# the whole sky and 250 at the galactic pole (Leinert et al. 1998, table 24), or 89 and 38 stars of
# magnitude 10 per square degree. The catalog holds 66 and 30. Scaling its stars fainter than
# magnitude 10 by 2.35 closes both gaps (the pole alone would ask for 2.27).
UNSEEN = 2.35
# Nearby galaxies: RA, Dec, V magnitude, full length and width in degrees, position angle (RC3).
GALAXIES = [(80.89, -69.76, .9, 10.7, 9.2, 170), (13.19, -72.83, 2.7, 5.3, 3.1, 45), (10.68, 41.27, 3.44, 3.2, 1.0, 35)]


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


def build(hip, spectral, tycho, codes):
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
    bv = np.clip(np.where(np.isfinite(bv), bv, .6), -.35, 2.2)
    rows, bv = (a[np.argsort(rows[:, 6], kind='stable')] for a in (rows, bv))
    # Move every star from its own epoch to J2000. RA motion is per year of the coordinate itself.
    ra = (rows[:, 0]+(50-rows[:, 2])*rows[:, 4]) % 360
    dec = rows[:, 1]+(50-rows[:, 3])*rows[:, 5]
    motion = np.c_[rows[:, 4]*np.cos(np.radians(dec)), rows[:, 5]]*3.6e6
    motion[np.hypot(*motion.T) < 30] = 0  # Below 0.05 arcminutes in a century.
    np.savez_compressed(HERE/'catalog.npz', ra=np.uint32(np.round(ra*36000)), dec=np.int32(np.round(dec*36000)),
                        motion=np.int16(np.round(motion)), magnitude=np.int16(np.round(rows[:, 6]*100)),
                        color=np.int16(np.round(bv*100)))
    print(len(rows), 'stars,', lone.sum(), 'only in Tycho-2')

    # Unresolved light in galactic coordinates, stars of magnitude 10 per square degree.
    h, w = 360, 720
    g = t@GALACTIC.T
    lat = np.degrees(np.arcsin(np.clip(g[:, 2], -1, 1)))
    lon = np.degrees(np.arctan2(g[:, 1], g[:, 0])) % 360
    power = 10**(-.4*(tycho[:, 6]-10))*np.where(tycho[:, 6] >= 10, UNSEEN, 1)*(tycho[:, 6] >= LIMIT)
    total = np.histogram2d(lat, lon, (np.linspace(-90, 90, h+1), np.linspace(0, 360, w+1)), weights=power)[0]
    b = np.radians(np.linspace(-90, 90, h+1))
    area = np.diff(np.sin(b))[:, None]*180/np.pi*360/w
    middle = (b[1:]+b[:-1])/2
    glow = np.zeros((h, w))
    # Average over the same angle at every latitude. Sparse regions need a wider one.
    for i in range(h):
        s = .55+1.6*min(1, abs(np.degrees(middle[i]))/40)
        near = np.abs(np.arange(h)-i)*.5 < 4*s
        k = np.exp(-.5*((np.arange(h)-i)*.5/s)**2)*near
        wide = min(w/3, s*2/max(.004, np.cos(middle[i])))
        glow[i] = gaussian_filter((total*k[:, None]).sum(0), wide, mode='wrap')/(area[:, 0]*k).sum()
    p, q = np.meshgrid((np.arange(w)+.5)/w*2*np.pi, middle)
    sky = np.stack([np.cos(q)*np.cos(p), np.cos(q)*np.sin(p), np.sin(q)], -1)@GALACTIC
    for ra, dec, v, length, width, pa in GALAXIES:
        u = vectors(ra, dec)
        east = np.array([-np.sin(np.radians(ra)), np.cos(np.radians(ra)), 0])
        north = np.cross(u, east)
        x, y = np.degrees(sky@east), np.degrees(sky@north)
        c, s = np.cos(np.radians(pa)), np.sin(np.radians(pa))
        # Exponential disk. Its outline at 25 mag per square arcsecond is about 3.2 scale lengths out.
        r = np.hypot((x*s+y*c)/(length/6.4), (x*c-y*s)/(width/6.4))
        spot = np.exp(-r)*(sky@u > .8)
        glow += spot*10**(-.4*(v-10))/(spot*area).sum()
    np.savez_compressed(HERE/'glow.npz', log=np.uint8(np.clip(np.round(np.log2(glow)*20), 0, 255)))
    print('unresolved light', (glow*area).sum()/41252.96, 'S10 on average')


if __name__ == '__main__':
    folder = Path(sys.argv[1])
    build(*table(folder/'hipparcos.bdb'), *table(folder/'tycho2.bdb'))
