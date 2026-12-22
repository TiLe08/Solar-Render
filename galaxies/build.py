"""Turn calibrated telescope images of a galaxy into light and dust in its disk.

    python galaxies/build.py m51 [FOLDER]

The entry `images` in galaxies/NAME/galaxy.json says where the pixels come from. Hubble mosaics give the
sharp part, the Pan-STARRS survey (any place north of declination -30) the rest. FOLDER keeps the downloads.
Writes light.jpg and dust.jpg beside galaxy.json. Needs `pip install astropy scipy healpy pyarrow`.

What happens to the pixels, all in light per area relative to the Sun:
1. Foreground stars, found by their motion in Gaia DR3, are filled from the same radius of the disk.
2. The size of the bulge is measured. The renderer gives that light depth, because it is a ball and not a disk.
3. The disk is turned face-on with the published inclination and position angle.
4. Reddening against the surroundings gives the column of dust. The light it swallows is added back.
"""
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, ThreadPoolExecutor
import io
import json
from pathlib import Path
import re
import sys
import time
import urllib.error
import urllib.request

import numpy as np
from PIL import Image
from scipy.ndimage import gaussian_filter, map_coordinates, median_filter
from scipy.optimize import nnls

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE.parent/'data/stars')]
BUCKET = 'https://stpubdata.s3.amazonaws.com/'
SKYCELLS = 'panstarrs/ps1/public/rings.v3.skycell/'
# Zero point (AB), solar absolute AB magnitude (Willmer 2018) and wavelength in nm.
BANDS = {'ps1-g': (25., 5.03, 481), 'ps1-r': (25., 4.64, 617), 'ps1-i': (25., 4.52, 752),
         'acs-f435w': (25.673, 5.35, 433), 'acs-f555w': (25.735, 4.82, 536), 'acs-f814w': (25.943, 4.52, 806),
         'uvis-f438w': (24.84, 5.35, 433), 'uvis-f555w': (25.79, 4.82, 531), 'uvis-f547m': (24.74, 4.80, 545), 'uvis-f814w': (25.10, 4.52, 804)}
SIZE = 2560


def blur(a, sigma, mode='reflect'):
    """Gaussian blur. A wide one works on a reduced image, which looks the same and is far faster."""
    k = int(sigma/5)
    if k < 2:
        return gaussian_filter(a, sigma, mode=mode)
    h, w = a.shape
    padded = np.pad(a, ((0, -h % k), (0, -w % k)), 'edge')
    small = padded.reshape(padded.shape[0]//k, k, -1, k).mean((1, 3))
    small = gaussian_filter(small, sigma/k, mode=mode).astype('f4')
    big = Image.fromarray(small).resize((padded.shape[1], padded.shape[0]), Image.BILINEAR)
    return np.asarray(big)[:h, :w]


def get(url, last=None):
    for attempt in range(6):
        try:
            headers = {'Range': f'bytes=0-{last-1}'} if last else {}
            with urllib.request.urlopen(urllib.request.Request(url, headers=headers), timeout=120) as f:
                return f.read()
        except urllib.error.HTTPError as e:
            if e.code in (403, 404):
                return None
        except OSError:
            pass
        time.sleep(1+attempt)
    raise OSError('Cannot read '+url)


def tangent(ra, dec, ra0, dec0):
    """Offsets east and north in degrees on the tangent plane."""
    ra, dec, ra0, dec0 = map(np.radians, (ra, dec, ra0, dec0))
    c = np.sin(dec0)*np.sin(dec)+np.cos(dec0)*np.cos(dec)*np.cos(ra-ra0)
    return (np.degrees(np.cos(dec)*np.sin(ra-ra0)/c),
            np.degrees((np.cos(dec0)*np.sin(dec)-np.sin(dec0)*np.cos(dec)*np.cos(ra-ra0))/c))


def untangent(x, y, ra0, dec0):
    x, y, d = np.radians(x), np.radians(y), np.radians(dec0)
    p = np.cos(d)-y*np.sin(d)
    return ra0+np.degrees(np.arctan2(x, p)), np.degrees(np.arctan2(np.sin(d)+y*np.cos(d), np.hypot(x, p)))


# Pan-STARRS -------------------------------------------------------------------------------------

def projections(folder):
    """Centers of the 4 degree fields of the survey: number, right ascension, declination."""
    path = folder/'ps1-fields.npy'
    if path.exists():
        return np.load(path)
    from astropy.io import fits

    def one(c):
        for k in (44, 55, 33, 66, 0, 99, 45, 54):
            d = get(BUCKET+cell_name(c, k, 'r'), 46080)
            if d:
                i = d.find(b'XTENSION')
                h = fits.Header.fromstring(d[i:i+(len(d)-i)//2880*2880].decode('latin1'))
                return c, h['CRVAL1'], h['CRVAL2']
    with ThreadPoolExecutor(48) as pool:
        out = np.array([x for x in pool.map(one, range(635, 2644)) if x])
    np.save(path, out)
    return out


def cell_name(c, k, band):
    return f'{SKYCELLS}{c:04d}/{k:03d}/rings.v3.skycell.{c:04d}.{k:03d}.stk.{band}.unconv.fits'


def skycell(job):
    from astropy.io import fits
    c, k, band, ra, dec, half, px = job
    d = get(BUCKET+cell_name(c, k, band))
    if d is None:
        return None
    f = fits.open(io.BytesIO(d))
    f = f[1] if len(f) > 1 else f[0]
    h = f.header
    a = np.array(f.data, 'f4')
    a = (h['BOFFSET']+h['BSOFTEN']*2*np.sinh(a/1.0857362))/h['EXPTIME']
    m = max(1, min(8, int(px/.25+.1)))
    a = a[:a.shape[0]//m*m, :a.shape[1]//m*m]
    bad = ~np.isfinite(a)
    a[bad] = 0
    fold = lambda q, how: getattr(q.reshape(len(q)//m, m, -1, m), how)((1, 3))
    w = fold(~bad, 'mean')
    a = np.where(w > .5, fold(a, 'mean')/np.maximum(w, .01), np.nan)/.25**2  # Per square arcsecond.
    n = int(2*half*3600/px)
    q = (np.arange(n)+.5-n/2)*px/3600
    x, y = tangent(*untangent(*np.meshgrid(-q, q), ra, dec), h['CRVAL1'], h['CRVAL2'])
    i = (x*h['PC001001']/h['CDELT1']+h['CRPIX1']-1-(m-1)/2)/m
    j = (y*h['PC002002']/h['CDELT2']+h['CRPIX2']-1-(m-1)/2)/m
    ok = (i > 0) & (j > 0) & (i < a.shape[1]-1) & (j < a.shape[0]-1)
    if not ok.any():
        return None
    r, s = np.where(ok)
    box = slice(r.min(), r.max()+1), slice(s.min(), s.max()+1)
    out = np.full(ok.shape, np.nan, 'f4')
    out[ok] = map_coordinates(a, [j[ok], i[ok]], order=1)
    return band, box, out[box]


def survey(ra, dec, half, px, folder):
    """Images in g, r and i, north up, east left, row 0 in the south."""
    n = int(2*half*3600/px)
    grid = projections(folder)
    near = grid[(np.abs((grid[:, 1]-ra+180) % 360-180)*np.cos(np.radians(dec)) < 5+half) & (np.abs(grid[:, 2]-dec) < 4+half)]
    t = np.linspace(-half, half, max(5, int(half*24) | 1))
    need = set()
    for r, d in zip(*(q.ravel() for q in untangent(*np.meshgrid(t, t), ra, dec))):
        c = min(near, key=lambda g: (round(abs(g[2]-d)/2.01), abs((g[1]-r+180) % 360-180)))
        x, y = tangent(r, d, c[1], c[2])
        i, j = int(np.floor(5-x*14400/5760)), int(np.floor(5+y*14400/5760))
        if 0 <= i < 10 and 0 <= j < 10:
            need.add((int(c[0]), j*10+i))
    out = {b: np.full((n, n), np.nan, 'f4') for b in 'gri'}
    with ProcessPoolExecutor(4) as pool:
        for r in pool.map(skycell, [(c, k, b, ra, dec, half, px) for c, k in sorted(need) for b in 'gri']):
            if r:
                o = out[r[0]][r[1]]
                hole = np.isnan(o)
                o[hole] = r[2][hole]
    return {'ps1-'+b: v for b, v in out.items()}


def without_trail(a):
    """Satellites and planes leave a straight line across a plate. Find it as the one brightest line and cover it."""
    k = max(3, len(a)//500)
    b = a[:len(a)//k*k, :a.shape[1]//k*k].reshape(len(a)//k, k, -1, k).mean((1, 3))
    rest = np.clip(b-median_filter(b, 7), -.02*b, .02*b)
    y, x = np.mgrid[:b.shape[0], :b.shape[1]].astype('f4')
    n = b.shape[0]+b.shape[1]

    def lines(angles):
        out = []
        for t in angles:
            d = np.round(x*np.cos(t)+y*np.sin(t)).astype(int)+n
            count = np.bincount(d.ravel(), minlength=2*n+1)
            q = np.where(count > .5*b.shape[0], np.bincount(d.ravel(), rest.ravel(), 2*n+1)/np.maximum(count, 1), 0)
            out.append((q.max(), t, q.argmax()-n))
        return out
    angles = np.arange(0, 180, .25)
    all_ = lines(np.radians(angles[np.abs((angles+45) % 90-45) > 1.5]))  # Rows and columns are seams of the scan.
    peak, t, _ = max(all_)
    if peak < 4*np.median([q[0] for q in all_]):
        return a
    peak, t, at = max(lines(t+np.radians(np.arange(-.3, .31, .05))))
    y, x = np.mgrid[:a.shape[0], :a.shape[1]].astype('f4')
    off = (x-(k-1)/2)*np.cos(t)+(y-(k-1)/2)*np.sin(t)-at*k
    j, i = np.where(np.abs(off) < 3+k)
    side = np.where(off[j, i] > 0, 1, -1)*(4+k)
    read = lambda s: map_coordinates(a, [j+s*np.sin(t), i+s*np.cos(t)], order=1, mode='nearest')
    a = a.copy()
    a[j, i] = np.minimum(read(side), read(-side))
    print(f'  satellite trail removed at {np.degrees(t):.1f} degrees', flush=True)
    return a


def plate(job):
    """One photographic plate of the Digitized Sky Survey on our pixels. Wide fields come in several pieces."""
    from astropy.io import fits
    from astropy.wcs import WCS
    color, series, ra, dec, half, px, folder, name = job
    n = int(2*half*3600/px)
    q = (np.arange(n)+.5-n/2)*px/3600
    pieces = max(1, int(np.ceil(half*2.1)))
    size = min(60, half*2.1/pieces*60+3)
    total, weight = np.zeros((n, n), 'f4'), np.zeros((n, n), 'f4')
    for i in range(pieces):
        for j in range(pieces):
            r, d = untangent(*((k-(pieces-1)/2)*half*2.1/pieces for k in (i, j)), ra, dec)
            path = folder/f'{name}-{series}-{color}-{i}{j}.fits'
            if not path.exists():
                path.write_bytes(get(f'https://archive.stsci.edu/cgi-bin/dss_search?v={series}_{color}'
                                     f'&r={r:.6f}&d={d:.6f}&e=J2000&h={size:.1f}&w={size:.1f}&f=fits&c=none'))
            with fits.open(path) as f:
                a, w = without_trail(f[0].data.astype('f4')), WCS(f[0].header)
            for k in range(0, n, 512):
                r, d = untangent(*np.meshgrid(-q, q[k:k+512]), ra, dec)
                x, y = w.all_world2pix(r, d, 0)
                edge = np.clip(np.minimum.reduce([x, y, a.shape[1]-1-x, a.shape[0]-1-y])/40, 0, 1).astype('f4')
                total[k:k+512] += map_coordinates(a, [y, x], order=1, mode='nearest')*edge
                weight[k:k+512] += edge
    return color, total/np.maximum(weight, 1e-6)


def photographs(m, sharp, model, radius, ra, dec, half, px, folder, name):
    """Digitized Sky Survey. It keeps the wide light that digital surveys subtract as sky, but its scale is not linear.
    A Hubble mosaic, or else the published profile of the galaxy in rings, teaches which brightness each density means."""
    series = m.get('plates', 'poss2ukstu')
    jobs = [(c, series, ra, dec, half, px, folder, name) for c in ('blue', 'red')]
    with ThreadPoolExecutor(2) as pool:
        plates = dict(pool.map(plate, jobs))
    out = np.empty((*radius.shape, 3), 'f4')
    if sharp is not None:
        known = np.isfinite(sharp).all(-1)
        cover = blur(known.astype('f4'), 1.6/px)
        use = cover > .99
    for k, mix in enumerate((0, .5, 1)):
        a = blur(plates['blue']*mix+plates['red']*(1-mix), .5/px)
        sky = np.percentile(a[radius > .97*m['radius_kpc']], 30) if sharp is None else np.percentile(a, 1.)
        if sharp is not None:
            soft = blur(np.where(known, sharp[..., k], 0), 1.6/px)/np.maximum(cover, 1e-3)
            edges = np.unique(np.percentile(a[use], np.linspace(0, 100, 61)))
            ring = np.digitize(a[use], edges[1:-1])
            at = np.array([np.median(a[use][ring == j]) for j in range(len(edges)-1)])
            light = np.maximum.accumulate([np.median(soft[use][ring == j]) for j in range(len(edges)-1)])
            # The mosaic holds no empty sky, so its zero is a guess. On plates of Andromeda and M101 the faint end has the
            # power 1.2. Light that is missing makes it steeper.
            faint = slice(0, len(at)//3)
            steep = lambda c: np.polyfit(np.log(at[faint]-sky), np.log(np.maximum(light[faint]+c, 1e-12)), 1)[0]
            missing, high = 0., float(light[len(at)//2])
            if steep(0) > 1.2:
                for _ in range(30):
                    middle = (missing+high)/2
                    missing, high = (middle, high) if steep(middle) > 1.2 else (missing, middle)
            light = light+missing
            sharp[..., k] += missing
        else:
            edges = np.unique(np.percentile(model[..., k][::3, ::3], np.r_[np.linspace(30, 99, 50), 99.5, 99.8, 99.95, 100]))
            ring = np.digitize(model[::3, ::3, k], edges[1:-1])
            at = np.maximum.accumulate([np.median(a[::3, ::3][ring == j]) for j in range(len(edges)-1)])
            light = np.array([np.median(model[::3, ::3, k][ring == j]) for j in range(len(edges)-1)])
            good = at > sky+.06*(at.max()-sky)
            at, light = at[good], light[good]
        at, first = np.unique(at, return_index=True)
        light = light[first]
        # Fainter than anything known: the power law of the faint end, down to the sky.
        few = max(5, len(at)//3)
        power = np.clip(np.polyfit(np.log(at[:few]-sky), np.log(light[:few]), 1)[0], .8, 1.6)
        start = np.median(np.log(light[:few])-power*np.log(at[:few]-sky))
        low = np.exp(start+power*np.log(np.maximum(a-sky, 1e-3*(at[0]-sky))))
        turn = at[few//2]
        out[..., k] = np.where(a < turn, low, np.interp(a, at, light))
        if model is not None:
            # Where the plate is black, only the profile knows more.
            full = np.clip((blur(a, 6/px)-sky)/(np.percentile(a[radius < .02*m['radius_kpc']], 50)-sky)*8-6.6, 0, 1)
            out[..., k] = out[..., k]*(1-full)+model[..., k]*full
        print(f'  photograph, color {k}: light grows as density to the power {power:.2f}'
              +(f', mosaic raised by {missing/np.median(soft[use]):.0%} of its median' if sharp is not None else ''), flush=True)
    # Grain has no color. Real color changes more slowly than brightness.
    light = np.maximum(out.mean(-1), 1e-12)
    for k in range(3):
        out[..., k] = light*blur(out[..., k], 3.5/px)/np.maximum(blur(light, 3.5/px), 1e-12)
    return out


def published(q, radius, sky_radius, unit):
    """Exponential disk and round bulge from the literature, as image flux."""
    from observations.stars import tint
    disk = q['disk_Lsun']/(2*np.pi*(q['length_kpc']*1000)**2)*np.exp(-radius/q['length_kpc'])/unit
    out = disk[..., None]*np.array(tint(q['disk_BV']), 'f4')
    if q.get('bulge_Lsun'):
        # Sersic index 2.
        size = q['bulge_half_light_kpc']
        round_ = q['bulge_Lsun']/(2*np.pi*(size*1000)**2*.0662)*np.exp(-3.67*np.sqrt(np.hypot(sky_radius, .01)/size))
        out = out+round_[..., None]*np.array(tint(q['bulge_BV']), 'f4')/unit*q.get('cos', 1)
    return out.astype('f4')


# Hubble -----------------------------------------------------------------------------------------

def mosaic(url, band, ra, dec, half, px, folder, per=None):
    from astropy.io import fits
    from astropy.wcs import WCS
    path = folder/url.split('/')[-1]
    if not path.exists():
        part = path.with_suffix('.part')
        with urllib.request.urlopen(url, timeout=120) as f, part.open('wb') as g:
            while block := f.read(1 << 22):
                g.write(block)
        part.replace(path)
    with fits.open(path, memmap=True) as f:
        h = next(q for q in f if q.data is not None and q.data.ndim == 2)
        header = h.header.copy()
        for k in [k for k in header if re.fullmatch('(A|B|AP|BP)_(ORDER|[0-9]_[0-9])', k)]:
            del header[k]  # Leftovers. The mosaic itself has no distortion.
        w = WCS(header)
        own = np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix)))*3600
        m = max(1, int(px/own+.2))
        rows, columns = (s//m*m for s in h.data.shape)
        a = np.empty((rows//m, columns//m), 'f4')
        for j in range(0, rows//m, 256):
            q = np.nan_to_num(np.array(h.data[j*m:min(rows, (j+256)*m), :columns], 'f4'))
            a[j:j+256] = q.reshape(-1, m, columns//m, m).mean((1, 3))
    n = int(2*half*3600/px)
    q = (np.arange(n)+.5-n/2)*px/3600
    out = np.empty((n, n), 'f4')
    for j in range(0, n, 256):
        r, d = untangent(*np.meshgrid(-q, q[j:j+256]), ra, dec)
        x, y = w.all_world2pix(r, d, 0)
        out[j:j+256] = map_coordinates(a, [(y-(m-1)/2)/m, (x-(m-1)/2)/m], order=1, cval=0)
    seen = blur((out == 0).astype('f4'), 2) < .02
    return {band: np.where(seen, out/(per or own)**2, np.nan)}


# Foreground stars -------------------------------------------------------------------------------

def moving_stars(ra, dec, half, folder, name):
    """Position and G of the Gaia sources that move, so belong to our Galaxy."""
    path = folder/(name+'-gaia.npy')
    if path.exists():
        return np.load(path)
    import gaia
    import healpy
    tiles = {}
    for k, size in gaia.catalog_files():
        o, p = map(int, re.search(r'Norder=(\d+).*Npix=(\d+)', k).groups())
        tiles[o, p] = k, size
    center = healpy.ang2vec(ra, dec, lonlat=True)
    columns = ['ra', 'dec', 'phot_g_mean_mag', 'parallax', 'parallax_error', 'pmra', 'pmra_error', 'pmdec', 'pmdec_error']
    out = []
    for o in {o for o, _ in tiles}:
        for p in healpy.query_disc(2**o, center, np.radians(half*1.5), inclusive=True, nest=True):
            if (o, p) in tiles:
                c = np.stack(gaia.read(*tiles[o, p], columns), 1).astype(float)
                x, y = tangent(c[:, 0], c[:, 1], ra, dec)
                near = (np.abs(x) < half) & (np.abs(y) < half)
                moves = (c[:, 3] > 4*c[:, 4]) | (np.hypot(c[:, 5]/c[:, 6], c[:, 7]/c[:, 8]) > 6)
                out.append(np.c_[x, y, c[:, 2]][near & (moves | (c[:, 2] < 13))])
    out = np.vstack(out)
    np.save(path, out)
    return out


def dropouts(a, px):
    """Dead patches of the detector: far darker than everything around them."""
    k = max(1, round(1/px))
    n = len(a)//k
    small = np.nan_to_num(a[:n*k, :n*k]).reshape(n, k, n, k).mean((1, 3))
    around = np.maximum(median_filter(small, 25), 0)
    noise = 1.48*np.median(np.abs(small-around))
    bad = (small < .3*around) & (around > 8*noise)
    grown = blur(bad.astype('f4'), 1.2) > .08
    out = np.zeros(a.shape, bool)
    out[:n*k, :n*k] = grown.repeat(k, 0).repeat(k, 1)
    return out


def without_stars(images, stars, px, disk, sharp, wider=1., erase=()):
    """Fill every foreground star, and every other thing to erase, from places at the same distance from the center of the disk."""
    n = len(next(iter(images.values())))
    mask = np.zeros((n, n), bool)
    circles = []
    for x, y, g in stars:
        if np.hypot(x, y)*3600 < 6:
            continue  # The nucleus itself.
        r = (.7+.5*max(0, 20.5-g)**1.15 if sharp else wider*(1.6+.55*max(0, 20.5-g)**1.25)+4*max(0, 10.5-g)**1.5)/px
        circles.append((n/2-x*3600/px, n/2+y*3600/px, r))
    circles += [(n/2-x*3600/px, n/2+y*3600/px, size/px) for x, y, size in erase]
    for i, j, r in circles:
        a, b = np.ogrid[max(0, int(j-r)):int(j+r)+2, max(0, int(i-r)):int(i+r)+2]
        a, b = a[a[:, 0] < n], b[:, b[0] < n]
        if a.size and b.size:
            mask[a[0, 0]:a[-1, 0]+1, b[0, 0]:b[0, -1]+1] |= (a+.5-j)**2+(b+.5-i)**2 < r*r
    for a in images.values():
        mask |= dropouts(a, px)
    from scipy.ndimage import distance_transform_edt, label, maximum
    labels, count = label(mask)
    if not count:
        return images
    j, i = np.where(mask)
    size = np.bincount(labels[j, i], minlength=count+1)
    pa, squeeze = disk
    c, d = np.cos(pa), np.sin(pa)
    along, across = (n/2-i)*d+(j-n/2)*c, ((n/2-i)*c-(j-n/2)*d)/squeeze
    width = np.sqrt(size[labels[j, i]]/np.pi)
    turn = np.minimum(1.4, 3.2*width/squeeze/(np.hypot(along, across)+1))
    inner = distance_transform_edt(mask)
    thick = np.r_[0, maximum(inner, labels, np.arange(1, count+1))][labels[j, i]]
    edge = np.clip(inner[j, i]/np.clip(.45*thick, 1, None), 0, 1)
    out = {}
    for k, a in images.items():
        a = a.copy()
        good = np.where(mask | np.isnan(a), 0, 1.).astype('f4')
        fill = np.zeros(len(j))
        weight = np.zeros(len(j))
        for s in (1, -1, 1.7, -1.7):
            u, v = along*np.cos(turn*s)-across*np.sin(turn*s), (along*np.sin(turn*s)+across*np.cos(turn*s))*squeeze
            q = [n/2+u*c-v*d, n/2-u*d-v*c]
            v = map_coordinates(np.nan_to_num(a), q, order=1)
            w = (map_coordinates(good, q, order=1) > .99)*(weight == 0)
            fill += v*w
            weight += w
        old = np.nan_to_num(a[j, i], nan=0)
        for x0, y0, size0 in erase:
            # A companion shines beyond its rim. Match the filling to what surrounds it.
            u, v = i-(n/2-x0*3600/px), j-(n/2+y0*3600/px)
            own = u*u+v*v < (size0/px)**2
            rim = own & (inner[j, i] < 4) & (weight > 0)
            if rim.sum() > 50:
                fill[own] *= np.clip(np.median(old[rim])/max(np.median(fill[rim]), 1e-12), .5, 2.5)
        v = np.where(weight > 0, fill, np.nan)
        a[j, i] = np.where(weight > 0, old*(1-edge)+np.nan_to_num(v)*edge, np.nan)
        out[k] = a
    return out


# From images to a disk --------------------------------------------------------------------------

def colors(images):
    """Linear RGB at 610, 550 and 465 nm, white for sunlight, as if the Sun filled the same area."""
    bands = sorted(images, key=lambda b: BANDS[b][2])
    light, waves = [], []
    for b in bands:
        zero, solar, wave = BANDS[b]
        light.append(images[b]*10**(-.4*(zero-solar)))
        waves.append(np.log(wave))
    floor = 1e-4*np.nanpercentile(light[1], 99.9)
    out = []
    for w in np.log([610, 550, 465]):
        k = min(len(bands)-2, max(0, int(np.searchsorted(waves, w))-1))
        t = np.clip((w-waves[k])/(waves[k+1]-waves[k]), -.3, 1)
        a, b = (np.maximum(q, floor) for q in light[k:k+2])
        out.append(np.where(np.minimum(light[k], light[k+1]) > floor, a**(1-t)*b**t, np.maximum(0, light[k]*(1-t)+light[k+1]*t)))
    return np.stack(out, -1).astype('f4')


def true_colors(a, px):
    """Pixels with a color that no star has: bad columns, ghosts and cosmic rays in one filter only."""
    k = max(1, round(2/px))
    n = len(a)//k
    tone = a/np.maximum(a.mean(-1, keepdims=True), 1e-12)
    out = a.copy()
    around = []
    for c in range(3):
        small = np.nanmedian(tone[:n*k:, :n*k, c].reshape(n, k, n, k).swapaxes(1, 2).reshape(n, n, -1)[..., ::3], 2)
        around.append(np.nan_to_num(median_filter(np.nan_to_num(small, nan=1.), 9), nan=1.))
    at = np.minimum(np.arange(len(a))//k, n-1)
    wide = np.maximum(np.stack(around, -1)[at][:, at], .05)
    odd = np.abs(np.log(np.maximum(tone, 1e-3)/wide)).max(-1) > np.log(2.2)
    odd = blur(odd.astype('f4'), .5/px) > .1
    out[odd] = ((a/wide).min(-1, keepdims=True)*wide)[odd]
    return out


def sky_level(a, far):
    v = a[far & np.isfinite(a)]
    return np.median(v[v < np.percentile(v, 80)]) if len(v) > 1000 else 0.


def denoise(a, sigma):
    """Keep detail only where it stands above the noise."""
    out = a
    for s in (1.2, 2.5, 5., 10., 20.):
        soft = np.stack([blur(out[..., c], s, mode='nearest') for c in range(3)], -1)
        level = sigma/(2*s*1.77)*5
        w = np.clip(soft.max(-1, keepdims=True)/max(level, 1e-12)/6, 0, 1)
        out = out*w+soft*(1-w)
    return out


def bulge_fit(a, radius, sky_radius, m):
    """Light that is round on the sky, apart from light that lies in the tilted disk."""
    k = max(1, len(a)//160)
    n = len(a)//k
    cut = lambda q: np.median(q[:n*k, :n*k].reshape(n, k, n, k).swapaxes(1, 2).reshape(n, n, -1), 2)
    r, s, light = cut(radius), cut(sky_radius), np.stack([cut(a[..., c]) for c in range(3)], -1)
    end = m['bulge_kpc']
    use = (s < 3*end) & (r < .8*m['radius_kpc'])
    widths, lengths = np.geomspace(.1*end, 1.2*end, 6), m['radius_kpc']*np.array([.12, .2, .35, 5])
    basis = np.stack([np.exp(-.5*(s/w)**2) for w in widths]+[np.exp(-r/h) for h in lengths], -1)[use]
    out = []
    for c in range(3):
        v = light[..., c][use]
        w = 1/(np.abs(v)+.02*v.max())
        out.append(nnls(basis*w[:, None], np.maximum(v, 0)*w)[0][:len(widths)])
    print('  bulge found, central light', np.round(np.sum(out, 1)/max(1e-30, light.max()), 2), flush=True)
    return lambda q: np.stack([sum(a*np.exp(-.5*(q/w)**2) for a, w in zip(one, widths)) for one in out], -1).astype('f4')


def save(where, face, tau, m, balls):
    """The two images that the renderer reads, and their units."""
    top = float(np.percentile(face, 99.995))
    soft = top/3000
    code = np.arcsinh(np.clip(face/soft, 0, top/soft))/np.arcsinh(top/soft)
    Image.fromarray(np.uint8(np.round(code*255))).save(where.parent/'light.jpg', quality=90, subsampling=0)
    Image.fromarray(np.uint8(np.round(tau/3.5*255))).save(where.parent/'dust.jpg', quality=88)
    return dict(radius_kpc=m['radius_kpc'], top_Lsun_pc2=round(top, 3), soft_Lsun_pc2=round(soft, 6), dust_top=3.5, balls=balls)


def read_maps(name):
    q = json.loads((HERE/name/'galaxy.json').read_text(encoding='utf-8'))['maps']
    code = np.asarray(Image.open(HERE/name/'light.jpg').convert('RGB')).astype('f4')/255
    top, soft = q['top_Lsun_pc2'], q['soft_Lsun_pc2']
    dust = np.asarray(Image.open(HERE/name/'dust.jpg').convert('L')).astype('f4')/255*q['dust_top']
    return soft*np.sinh(code*np.arcsinh(top/soft)), dust, q['radius_kpc']


def twin(name):
    """Nobody has seen the Milky Way from outside. Its measured profile, bar and arm positions carry the clouds,
    clusters and spurs of a galaxy much like it."""
    from observations.stars import tint
    where = HERE/name/'galaxy.json'
    g = json.loads(where.read_text(encoding='utf-8'))
    m, disk, color = g['images'], g['disk'], g['color_BV']
    light, dust, reach = read_maps(m['twin'])
    size = SIZE
    q = ((np.arange(size)+.5)/size*2-1)*m['radius_kpc']
    x, y = np.meshgrid(q, q)
    radius, angle = np.hypot(x, y), np.arctan2(y, x)+np.radians(m['turn_deg'])
    r = radius/m['scale']
    at = [((r*np.sin(angle))/reach+1)*len(dust)/2-.5, ((r*np.cos(angle))/reach+1)*len(dust)/2-.5]
    pick = lambda a: map_coordinates(a, at, order=1)
    seen = np.stack([pick(light[..., k]) for k in range(3)], -1)
    bins = np.minimum((radius/m['radius_kpc']*300).astype(int), 299)
    count = np.maximum(np.bincount(bins.ravel(), minlength=300), 1)
    level = np.stack([gaussian_filter(np.bincount(bins.ravel(), seen[..., k].ravel(), 300)/count, 5) for k in range(3)], -1)
    around = np.stack([np.interp(radius/m['radius_kpc']*300-.5, np.arange(300), level[:, k]) for k in range(3)], -1)
    ratio = .22+.78*np.clip(seen/np.maximum(around, 1e-3), 0, 60)
    length = disk['length_kpc']
    disk_length = lambda k: .8*length if k == 'thick' else length
    face = 0
    for k, h in (('old', length), ('young', 1.3*length), ('thick', .8*length)):
        # The young disk is the wider one. All of them keep their measured column at the Sun.
        face = face+(disk[k+'_Lsun_pc2']*np.exp(-8.18/disk_length(k)+(8.18-radius)/h))[..., None]*np.array(tint(color[k]), 'f4')
    edge = np.clip((1-radius/m['radius_kpc'])/.2, 0, 1)
    face = face*ratio*(edge*edge*(3-2*edge))[..., None]
    # B-V fixes the balance of blue and red. How much green lies between them is taken from the twin.
    face[..., 1] *= np.clip(around[..., 1]/np.sqrt(np.maximum(around[..., 0]*around[..., 2], 1e-9)), .9, 1.05)**.5
    # The bar of galaxy.cpp, seen from above.
    u, v = .891*x-.454*y, .454*x+.891*y
    bar = 0
    z = np.linspace(0, 2, 41)
    flat = ((u/1.58)**2+(v/.62)**2)**2
    for h in z:
        bar = bar+np.exp(-.5*np.sqrt(flat+(h/.43)**4))*(z[1]-z[0])*2000*g['bulge_Lsun']/8.6e9
    calm = np.clip(ratio, .5, 1.3)
    face = face+bar[..., None]*np.array(tint(color['bulge']), 'f4')*calm
    tau = np.clip(pick(dust), 0, 3.5)*edge
    g['maps'] = save(where, face, tau, m, [dict(at_kpc=[0, 0], radius_kpc=2.2)])
    where.write_text(json.dumps(g, indent=1)+'\n', encoding='utf-8')
    total = face[..., 1].sum()*(2*m['radius_kpc']*1000/size)**2
    print(f'{name}: {total:.2e} solar luminosities', flush=True)


def build(name, folder):
    where = HERE/name/'galaxy.json'
    g = json.loads(where.read_text(encoding='utf-8'))
    m, c, t = g['images'], g['center'], g.get('tilt')
    if 'twin' in m:
        return twin(name)
    kpc = c['distance_kpc']*np.radians(1/3600)          # Per arcsecond.
    half, px = m['radius_kpc']/kpc/3600, m.get('pixel_arcsec', .25)
    ra, dec = c['ra'], c['dec']
    print(f'{name}: {half*120:.1f} arcminutes across, {px*kpc*1000:.1f} parsecs per pixel', flush=True)
    n = int(2*half*3600/px)
    q = (np.arange(n)+.5-n/2)*px
    x, y = np.meshgrid(-q, q)                            # Arcseconds to the east and north.
    pa, tilt = np.radians(t['position_angle_deg']), np.radians(t['inclination_deg'])
    along, across = x*np.sin(pa)+y*np.cos(pa), (x*np.cos(pa)-y*np.sin(pa))/np.cos(tilt)
    radius = np.hypot(along, across)*kpc
    far = radius > .93*m['radius_kpc']
    unit = (c['distance_kpc']*100)**2/(kpc*1000)**2*np.cos(tilt)   # From image flux to face-on Lsun per square parsec.
    stars = moving_stars(ra, dec, half, folder, name)
    erase = [(*tangent(q['ra'], q['dec'], ra, dec), q['arcsec']) for q in m.get('erase', [])]
    layers = []
    if m.get('survey', 'pan-starrs') == 'pan-starrs':
        path = folder/f'{name}-ps1-{n}-{px}.npz'
        if not path.exists():
            np.savez(path, **survey(ra, dec, half, px, folder))
        with np.load(path) as f:
            wide = {k: f[k] for k in f}
        wide = {k: v-sky_level(v, far) for k, v in wide.items()}
        layers.append(colors(without_stars(wide, stars, px, (pa, np.cos(tilt)), False, 1., erase)))
    line = None
    if 'hubble' in m:
        fine = {}
        for band, url in m['hubble'].items():
            fine.update(mosaic(url, band, ra, dec, half, px, folder, m.get('counts_per_arcsec')))
        low = {k: np.nanpercentile(v, .3) for k, v in fine.items()}
        fine = {k: v-low[k] for k, v in fine.items()}
        narrow = fine.pop('h-alpha', None)
        fine = without_stars(fine, stars, px, (pa, np.cos(tilt)), True)
        sharp = true_colors(colors(fine), px)
        if narrow is not None:
            # Line light above the continuum of the two filters around it, at the zero point of the narrow filter.
            zero, width = m['h_alpha']['zero_point'], m['h_alpha']['width_nm']
            r = narrow*10**(-.4*(zero-4.6))-sharp[..., 0]
            known = np.isfinite(r)
            r = np.where(known, r, 0)
            r -= blur(median_filter(r[::8, ::8], 41), 8).repeat(8, 0).repeat(8, 1)[:n, :n]  # Old stars and sky.
            r = blur(r, .8)
            inside = np.clip(blur(known.astype('f4'), 6/px)*4-3, 0, 1)
            line = np.maximum(0, r-3*1.48*np.median(np.abs(r[known])))*width*inside
        if m.get('survey') == 'photographs':
            wide = photographs(m, sharp, None, radius, ra, dec, half, px, folder, name)
            wide = without_stars(dict(enumerate(wide.transpose(2, 0, 1))), stars, px, (pa, np.cos(tilt)), False, 1.5, erase)
            layers.append(np.stack([wide[k] for k in range(3)], -1))
        if layers:
            # The survey treats faint light wider than some arcminutes as sky. The mosaic brings it back where
            # it reaches, and the correction fades out beyond its edge.
            base = layers[0]
            both = np.isfinite(sharp).all(-1) & np.isfinite(base).all(-1)
            soft = lambda q, s: blur(q.astype('f4'), s/px)
            near = soft(both, 60)
            rim = both & (soft(both, 12) < .8)
            keep = soft(both, 3) > .98
            for k in range(3):
                a, b = (soft(np.where(both, q[..., k], 0), 3) for q in (sharp, base))
                slope = np.polyfit(a[keep][::97], b[keep][::97], 1)[0] if m.get('survey') != 'photographs' else 1
                print(f'  Hubble against survey, color {k}: factor {slope:.2f}', flush=True)
                base[..., k] /= slope
                step = np.where(rim, sharp[..., k]-base[..., k], 0)
                gap = 0
                for s in (80, 30, 12, 5):
                    cover = soft(rim, s)
                    trust = np.clip(cover*12, 0, 1)
                    gap = gap*(1-trust)+trust*soft(step, s)/np.maximum(cover, 1e-5)
                base[..., k] += np.maximum(0, gap)*np.clip(near*2.5, 0, 1)
            w = np.clip(soft(np.isfinite(sharp).all(-1), 6)*2.2-1.2, 0, 1)[..., None]
            layers = [np.where(w > 0, np.nan_to_num(sharp)*w+np.nan_to_num(base)*(1-w), base)]
        else:
            layers = [sharp]
    elif m.get('survey') == 'photographs':
        q = dict(m['profile'], cos=np.cos(tilt))
        wide = photographs(m, None, published(q, radius, np.hypot(x, y)*kpc, unit), radius, ra, dec, half, px, folder, name)
        wide = without_stars(dict(enumerate(wide.transpose(2, 0, 1))), stars, px, (pa, np.cos(tilt)), False, 1.5, erase)
        layers = [np.stack([wide[k] for k in range(3)], -1)]
    a = np.nan_to_num(layers[0])
    noise = max(1.48*np.median(np.abs(a[far][:, k]-np.median(a[far][:, k]))) for k in range(3)) if far.any() else 0
    sky_radius = np.hypot(x, y)*kpc
    ball = None
    if t['inclination_deg'] > 50:
        # Turned face-on, a round bulge would become a cigar. Take it out now and put it back round.
        ball = bulge_fit(a, radius, sky_radius, m)
        q = ball(sky_radius)
        a -= q*np.clip((.9*np.maximum(a, 0)/np.maximum(q, 1e-12)).min(-1, keepdims=True), 0, 1)
    a = denoise(a, noise)

    # Small background galaxies and stars too faint for Gaia, where the disk itself is faint.
    for s in (5, 11):
        calm = np.stack([median_filter(a[::3, ::3, k], s) for k in range(3)], -1).repeat(3, 0).repeat(3, 1)[:n, :n]
        spot = (a[..., 1] > 1.6*calm[..., 1]+4*noise) & (radius > m.get('clean_kpc', .72*m['radius_kpc']))
        # Young clusters are blue. Yellow and red points in the outer half are stars of our own Galaxy.
        spot |= (a[..., 1] > 1.35*calm[..., 1]+4*noise) & (a[..., 0] > 1.25*a[..., 2]) & (radius > .45*m['radius_kpc'])
        spot = blur(spot.astype('f4'), 1.5)[..., None]
        a = a*(1-np.clip(spot*4, 0, 1))+calm*np.clip(spot*4, 0, 1)

    # Beyond the visible edge only errors of the sky level are left.
    calm = blur(a[..., 1], 3/px)
    level = 10**(-.4*(m.get('faintest', 24.8)-4.82))
    a = np.maximum(a, 0)*np.clip((calm/level-.6)/1.2, 0, 1)[..., None]

    # Bulge: how far out it outshines the inward continuation of the disk.
    edges = np.concatenate([np.arange(0, 3, .1), np.arange(3, m['radius_kpc'], .3)])
    middle, ring = .5*(edges[1:]+edges[:-1]), np.digitize(radius, edges)
    profile = np.array([np.median(a[..., 1][ring == k]) if (ring == k).any() else 0 for k in range(1, len(edges))])
    lo, hi = m.get('disk_fit_kpc', [.25*m['radius_kpc'], .7*m['radius_kpc']])
    fit = (middle > lo) & (middle < hi) & (profile > 0)
    slope, start = np.polyfit(middle[fit], np.log(profile[fit]), 1)
    over = profile > 2*np.exp(start+slope*middle)
    bulge = m.get('bulge_kpc') or float(middle[np.argmin(over)]) if over[0] else .2
    print(f'  disk scale {-1/slope:.2f} kpc, bulge outshines it to {bulge:.2f} kpc', flush=True)
    balls = [dict(at_kpc=[0, 0], radius_kpc=round(bulge, 2))]
    for q in m.get('companions', []):
        x0, y0 = tangent(q['ra'], q['dec'], ra, dec)
        u, v = (x0*np.sin(pa)+y0*np.cos(pa))*3600*kpc, (x0*np.cos(pa)-y0*np.sin(pa))*3600*kpc/np.cos(tilt)
        balls.append(dict(at_kpc=[round(float(u), 3), round(float(v), 3)], radius_kpc=q['radius_kpc']))

    # Face-on.
    size = SIZE
    q = ((np.arange(size)+.5)/size*2-1)*m['radius_kpc']/kpc
    u, v = np.meshgrid(q, q)
    v = v*np.cos(tilt)
    east, north = u*np.sin(pa)+v*np.cos(pa), u*np.cos(pa)-v*np.sin(pa)
    at = [n/2+north/px-.5, n/2-east/px-.5]
    merge = max(0, 2*m['radius_kpc']/kpc/size/px-1)*.4
    turn = lambda q: map_coordinates(blur(q, merge) if merge else q, at, order=1)
    face = np.stack([turn(a[..., k]) for k in range(3)], -1)
    glow = turn(line) if line is not None else None
    edge = np.clip((1-np.hypot(u*kpc, v/np.cos(tilt)*kpc)/m['radius_kpc'])/.28, 0, 1)
    if ball:
        face += ball(np.hypot(u, v/np.cos(tilt))*kpc)/np.cos(tilt)
    face = np.maximum(0, face)*(edge*edge*(3-2*edge))[..., None]

    # No mix of stars is redder than this, even behind dust. What is, comes from the bulge taken out and put back.
    face[..., 1] = np.maximum(face[..., 1], .62*face[..., 0])
    face[..., 2] = np.maximum(face[..., 2], .36*face[..., 0])

    # Dust from reddening. Half of the stars lie in front of it.
    kp = 2*m['radius_kpc']/size
    ratio = np.log(np.maximum(blur(face[..., 0], 1.), 1e-9)/np.maximum(blur(face[..., 2], 1.), 1e-9))
    bright = np.clip(blur(face[..., 1], 6)/max(noise, 1e-12)/6-.5, 0, 1) if noise else 1.
    base = blur(ratio, .55/kp)
    dark = np.log(np.maximum(blur(face[..., 0], .5/kp), 1e-9)/np.maximum(blur(face[..., 0], 1.), 1e-9))
    tau = np.clip((ratio-base)*2.6, 0, None)+.6*np.clip(dark-.08, 0, 1.2)*(ratio > base-.05)
    # Even dust that reddens everything alike does not show face-on. Typical spirals hold this much.
    away = np.hypot(u*kpc, v/np.cos(tilt)*kpc)/m['radius_kpc']
    tau = np.clip(tau*bright+.45*np.exp(-2.2*away)*bright, 0, 3.5)
    dimmed = .5+.5*np.exp(-tau[..., None]*np.array([.80, 1., 1.27]))
    # The dust also scatters light toward us, as in galaxy.cpp.
    dimmed = dimmed+.27*(1-np.exp(-tau[..., None]))/(1+.5*tau[..., None])
    face = face/dimmed
    # Units: solar luminosities per square parsec, from flux relative to a Sun at 10 pc per square arcsecond.
    face *= unit
    if glow is not None:
        glow = glow*unit/dimmed[..., 0]*edge
        face += glow[..., None]*np.array([1., .09, .5])*m['h_alpha'].get('gain', 1.)
    g['maps'] = save(where, face, tau, m, balls)
    # Smooth stand-in, only for the number of single stars that a planet inside this galaxy would see.
    length, total = max(.5, float(-1/slope)), face[..., 1].sum()*(kp*1000)**2
    center = total/(2*np.pi*(length*1000)**2)
    if 'arms' not in g:  # Otherwise the file has its own model for the view from inside.
        g.update(disk=dict(length_kpc=round(length, 2), old_Lsun_pc2=round(.65*center, 1), young_Lsun_pc2=round(.35*center, 1), thick_Lsun_pc2=0),
                 bulge_Lsun=0, halo_Lsun=0, dust_mag_kpc=5)
    where.write_text(json.dumps(g, indent=1)+'\n', encoding='utf-8')
    print(f'  {total:.2e} solar luminosities, magnitude {4.83-2.5*np.log10(total)+5*np.log10(c["distance_kpc"]*100):.2f} without dust', flush=True)


if __name__ == '__main__':
    work = Path(sys.argv[2] if len(sys.argv) > 2 else HERE.parent/'.build/galaxies')
    work.mkdir(parents=True, exist_ok=True)
    build(sys.argv[1], work)
