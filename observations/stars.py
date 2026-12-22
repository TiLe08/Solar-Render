"""The real starry sky above one place and minute, in the brightness units of the renderer.

Positions, brightness and color of 130,000 stars come from Hipparcos and Tycho-2, the light of
all fainter ones from a map (data/stars/build.py). Nothing is brightened. Whether a star shows
depends on the exposure, so a sunlit landscape has a black sky, as in the Apollo photographs.
"""
from functools import lru_cache
import hashlib
from math import pi, radians
from pathlib import Path

import numpy as np

from observations import ephemeris
from observations.remote import Offline

ROOT = Path(__file__).resolve().parents[1]
FOLDER = ROOT/'data/stars'
SUN = -26.76  # Apparent V magnitude at 1 au, Willmer 2018, doi 10.3847/1538-4365/aabfdf
GALACTIC = np.array([[-.0548755604, -.8734370902, -.4838350155],
                     [.4941094279, -.4448296300, .7469822445],
                     [-.8676661490, -.1980763734, .4559837762]])
# Planets that can look like stars: equatorial radius and geometric albedo.
WANDERERS = {199: (2440.5, .142), 299: (6051.8, .689), 399: (6378.1, .434), 4: (3396.2, .170),
             5: (71492., .538), 6: (60268., .499), 7: (25559., .488), 8: (24764., .442)}
TINTS = {199: 1.0, 299: .8, 399: .2, 4: 1.4, 5: .87, 6: 1.1, 7: .5, 8: .4}  # B-V


@lru_cache(1)
def catalog():
    with np.load(FOLDER/'catalog.npz') as f:
        ra, dec = np.radians(f['ra']/36000), np.radians(f['dec']/36000)
        position = np.stack([np.cos(dec)*np.cos(ra), np.cos(dec)*np.sin(ra), np.sin(dec)], -1)
        east = np.stack([-np.sin(ra), np.cos(ra), 0*ra], -1)
        north = np.cross(position, east)
        motion = np.radians(f['motion']/3.6e6)  # Per year.
        return position, east*motion[:, :1]+north*motion[:, 1:], f['magnitude']/100, f['color']/100


def rgb(bv):
    """Linear sRGB of a star with luminance 1, in a camera balanced for sunlight."""
    bv = np.asarray(bv, float)
    # Ballesteros 2012, doi 10.1209/0295-5075/97/34008, then a black body through CIE 1931
    # with the analytic fit of Wyman, Sloan and Shirley 2013.
    kelvin = 4600*(1/(.92*bv+1.7)+1/(.92*bv+.62))
    nm = np.arange(380., 781., 5)

    def lobe(center, left, right):
        return np.exp(-.5*((nm-center)*np.where(nm < center, left, right))**2)
    xyz = np.array([.362*lobe(442, .0624, .0374)+1.056*lobe(599.8, .0264, .0323)-.065*lobe(501.1, .0490, .0382),
                    .821*lobe(568.8, .0213, .0247)+.286*lobe(530.9, .0613, .0322),
                    1.217*lobe(437, .0845, .0278)+.681*lobe(459, .0385, .0725)])
    to_rgb = np.array([[3.2406, -1.5372, -.4986], [-.9689, 1.8758, .0415], [.0557, -.2040, 1.0570]])

    def color(t):
        c = nm**-5/np.expm1(1.4387769e7/(nm*np.asarray(t, float)[..., None]))@xyz.T@to_rgb.T
        return c/(c@[.2126, .7152, .0722])[..., None]
    c = np.maximum(color(kelvin)/color(5772.), 0)
    return c/(c@[.2126, .7152, .0722])[..., None]


@lru_cache(1)
def palette():
    grid = np.linspace(-.4, 2.3, 271)
    return rgb(grid)


def tint(bv):
    return palette()[np.clip(np.round((np.asarray(bv)+.4)*100).astype(int), 0, 270)]


def orientation(g, online=False):
    """Matrix from ICRF to east, north, up at the site, the observer state and the time."""
    e = ephemeris.shared(online)
    et = ephemeris.seconds(g['utc'])
    body = g['body']
    try:
        m = e.frame(body, et)
    except Offline:
        m = e.frame(body, et, precise=False)
    pos, enu = ephemeris.site(e.radii(body), g['lat'], g['east'], 0.)
    return e, et, m, pos, enu@m


def planets(e, et, m, pos, g):
    """Distant planets as points of light, unless the scene already draws them as disks."""
    drawn = {t.get('id') for t in g.get('targets') or [g.get('planet') or {}]}
    drawn |= {g.get('parent'), g['body']}
    center, velocity = e.state(g['body'], et)
    out, notes = [], []
    for k, (radius, albedo) in WANDERERS.items():
        if (k*100+99 if k < 10 else k) in drawn or k == g['body']//100:
            continue
        p, u, lag = e.apparent(center+m.T@pos, velocity, k, et)
        s = e.state(10, et-lag)[0]-e.state(k, et-lag)[0]
        d, r = np.linalg.norm(p), np.linalg.norm(s)
        a = np.arccos(np.clip(-p@s/d/r, -1, 1))
        share = albedo*(np.sin(a)+(pi-a)*np.cos(a))/pi*(radius/d)**2*(ephemeris.AU/r)**2
        out.append((u, share, k))
        notes.append(dict(id=k, magnitude=round(float(SUN-2.5*np.log10(max(share, 1e-30))), 2)))
    return out, notes, velocity


def sky(g, online=False):
    """Stars for the renderer: rows of direction and light, the glow map, and evidence.

    Light is in units of the direct Sun at this distance, as reflected by a white diffuse surface.
    """
    e, et, m, pos, local = orientation(g, online)
    p, motion, magnitude, bv = catalog()
    u = p+motion*((et/86400)/365.25)
    light = 10**(-.4*(magnitude-SUN))
    color = tint(bv)
    note = []
    try:
        found, note, velocity = planets(e, et, m, pos, g)
        u = u+velocity/ephemeris.C  # Stellar aberration, up to 0.01 degrees.
        if found:
            u = np.vstack([u, [f[0] for f in found]])
            light = np.concatenate([light, [f[1] for f in found]])
            color = np.vstack([color, tint([TINTS[f[2]] for f in found])])
    except (Offline, ValueError) as why:
        note = f'Planets as points left out: {why}'
    u = u/np.linalg.norm(u, axis=1, keepdims=True)
    scale = pi*g['sun']['au']**2
    rows = np.hstack([u@local.T, color*(light*scale)[:, None]])
    with np.load(FOLDER/'glow.npz') as f:
        # Stars of magnitude 10 per square degree, to radiance.
        glow = 2**(f['log']/20.)*10**(-.4*(10-SUN))*scale/radians(1)**2
    # Averages over the hemisphere above the site: light on level ground from the whole sky.
    up = rows[:, 2] > 0
    ambient = (rows[up, 3:]*rows[up, 2:3]).sum(0)/pi
    h, w = glow.shape
    b, l = np.radians((np.arange(h)+.5)/h*180-90), (np.arange(w)+.5)/w*2*pi
    axes = GALACTIC@local.T
    q = np.stack([np.cos(b)[:, None]*np.cos(l), np.cos(b)[:, None]*np.sin(l), np.repeat(np.sin(b)[:, None], w, 1)], -1)
    ambient = ambient+(glow*np.cos(b)[:, None]*np.maximum(0, q@axes[:, 2])).sum()*(pi/h)*(2*pi/w)/pi*tint(.7)
    return dict(rows=rows.astype('f'), glow=glow.astype('f'), glow_rgb=tint(.7), axes=axes, ambient=ambient,
                report=dict(stars=len(p), planets=note, catalog='Hipparcos and Tycho-2 to V 9.0, fainter light as a map',
                            sha256=hashlib.sha256((FOLDER/'catalog.npz').read_bytes()).hexdigest()))


def count(heaven, cam, w, h, exposure):
    """How many points of light this exposure records in the frame, before terrain hides any."""
    from observations.sky import direction
    d, light = heaven['rows'][:, :3], heaven['rows'][:, 3:].max(1)
    axes = [direction(cam['az'], cam['el']), direction(cam['az']+90, 0), direction(cam['az'], cam['el']+90)]
    z, x, y = (d@a for a in axes)
    t = np.tan(radians(cam['hfov'])/2)
    inside = (z > 0) & (np.abs(x) < z*t) & (np.abs(y) < z*t*h/w) & (d[:, 2] > 0)
    # The sharpest pixel of the lens blur gets half of the light. 0.003 is one step above black.
    return int((inside & (light*.5*exposure/(2*t/w)**2 > .003)).sum())
