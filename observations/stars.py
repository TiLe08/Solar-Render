"""The real starry sky above one place and minute, in the brightness units of the renderer.

Positions, brightness, color and distance of the stars come from Gaia, Hipparcos and Tycho-2, the
light of all fainter ones and of glowing gas from color maps (data/stars/build.py). From another
star the sky shifts by the real distances, and far away observations/galaxy.py takes over.
Nothing is brightened. Whether a star shows depends on the exposure, so a sunlit landscape has
a black sky, as in the Apollo photographs.
"""
from functools import lru_cache
import hashlib
from math import pi, radians
from pathlib import Path

import numpy as np

from observations import ephemeris, galaxy, zodiacal
from observations.remote import Offline

ROOT = Path(__file__).resolve().parents[1]
FOLDER = ROOT/'data/stars'
SUN = -26.76  # Apparent V magnitude at 1 au, Willmer 2018, doi 10.3847/1538-4365/aabfdf
GALACTIC = galaxy.GALACTIC
# Planets that can look like stars: equatorial radius and geometric albedo.
WANDERERS = {199: (2440.5, .142), 299: (6051.8, .689), 399: (6378.1, .434), 4: (3396.2, .170),
             5: (71492., .538), 6: (60268., .499), 7: (25559., .488), 8: (24764., .442)}
# One Rayleigh of H alpha with the H beta that comes with it, in linear RGB, in tenth-magnitude
# stars per square degree. From the CIE functions at 656 and 486 nm, 2.41e-10 W/m2/sr per Rayleigh.
HYDROGEN = np.array([.085, .008, .042])
TINTS = {199: 1.0, 299: .8, 399: .2, 4: 1.4, 5: .87, 6: 1.1, 7: .5, 8: .4}  # B-V


@lru_cache(1)
def catalog():
    """Unit vectors in ICRF at J2000, motion per year, V magnitude, B-V and distance of every star."""
    with np.load(FOLDER/'catalog.npz') as f:
        ra, dec = np.radians(f['ra']/36000), np.radians(f['dec']/36000)
        position = np.stack([np.cos(dec)*np.cos(ra), np.cos(dec)*np.sin(ra), np.sin(dec)], -1)
        east = np.stack([-np.sin(ra), np.cos(ra), 0*ra], -1)
        north = np.cross(position, east)
        motion = np.radians(f['motion']/3.6e6)
        return dict(position=position, motion=east*motion[:, :1]+north*motion[:, 1:], magnitude=f['magnitude']/100,
                    color=f['color']/100, distance_pc=1e5/f['parallax'])


@lru_cache(1)
def measured():
    """Light of everything the catalog leaves out, as seen from the Sun, in tenth-magnitude stars per square degree."""
    with np.load(FOLDER/'glow.npz') as f:
        light, bv, gas = 2**(f['light']/16.)-1, f['color']/100., 2**(f['gas']/18.)-1
    m = light[..., None]*tint(bv)
    # The gas map is twice as fine. Interpolate the starlight between its cells.
    m = np.pad(np.pad(m, ((1, 1), (0, 0), (0, 0)), 'edge'), ((0, 0), (1, 1), (0, 0)), 'wrap')
    m = (.75*m[1:-1, None]+.25*np.stack([m[:-2], m[2:]], 1)).reshape(-1, *m.shape[1:])
    m = (.75*m[:, 1:-1, None]+.25*np.stack([m[:, :-2], m[:, 2:]], 2)).reshape(len(m), -1, 3)
    return m+gas[..., None]*HYDROGEN


def black_body(kelvin):
    """Light of a glowing surface in linear sRGB, in a camera balanced for sunlight. Any number for the unit."""
    # CIE 1931 with the analytic fit of Wyman, Sloan and Shirley 2013.
    nm = np.arange(380., 781., 5)

    def lobe(center, left, right):
        return np.exp(-.5*((nm-center)*np.where(nm < center, left, right))**2)
    xyz = np.array([.362*lobe(442, .0624, .0374)+1.056*lobe(599.8, .0264, .0323)-.065*lobe(501.1, .0490, .0382),
                    .821*lobe(568.8, .0213, .0247)+.286*lobe(530.9, .0613, .0322),
                    1.217*lobe(437, .0845, .0278)+.681*lobe(459, .0385, .0725)])
    to_rgb = np.array([[3.2406, -1.5372, -.4986], [-.9689, 1.8758, .0415], [.0557, -.2040, 1.0570]])

    def color(t):
        return nm**-5/np.expm1(1.4387769e7/(nm*np.asarray(t, float)[..., None]))@xyz.T@to_rgb.T
    sun = color(5772.)
    return np.maximum(color(kelvin)/(sun/(sun@[.2126, .7152, .0722])), 0)


def rgb(bv):
    """Linear sRGB of a star with luminance 1, in a camera balanced for sunlight."""
    bv = np.asarray(bv, float)
    # Ballesteros 2012, doi 10.1209/0295-5075/97/34008.
    c = black_body(4600*(1/(.92*bv+1.7)+1/(.92*bv+.62)))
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
    pos, enu = ephemeris.stand(body, e.radii(body), g['lat'], g['east'], 0., online)
    return e, et, m, pos, enu@m


def turning(g, online=False):
    """How the sky turns over a camera fixed to the ground: axis in east, north, up times radians per second."""
    if 'sky_turn' in g:
        return np.array(g['sky_turn'])
    e = ephemeris.shared(online)
    et = ephemeris.seconds(g['utc'])
    def ground(t):
        try:
            m = e.frame(g['body'], t)
        except Offline:
            m = e.frame(g['body'], t, precise=False)
        return ephemeris.stand(g['body'], e.radii(g['body']), g['lat'], g['east'], 0., online)[1]@m
    r = ground(et+300)@ground(et-300).T
    v = np.array([r[2, 1]-r[1, 2], r[0, 2]-r[2, 0], r[1, 0]-r[0, 1]])/2
    size = np.linalg.norm(v)
    return v*0 if size < 1e-12 else v/size*np.arctan2(size, (np.trace(r)-1)/2)/600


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


def sky(g, online=False, cam=None, width=1000):
    """Stars for the renderer: rows of direction and light, the diffuse map, and evidence.

    Light is in units of the direct star at this distance, as reflected by a white diffuse surface.
    """
    c = catalog()
    if 'eye_kpc' in g:
        u, light, color, glow, low, note = elsewhere(np.array(g['eye_kpc']), g, cam, width)
        axes = np.array(g['to_galactic']).T
        rows = np.hstack([u@axes, color*light[:, None]])
        scale = pi/g['light_vs_sun']
    elif 'axes_icrf' in g:
        # An invented world near the Sun: the stars as we know them, in the directions that the scene gives.
        local = np.array(g['axes_icrf'])
        show = c['magnitude'] < galaxy.FAINTEST
        light = 10**(-.4*(c['magnitude'][show]-SUN))
        rows = np.hstack([c['position'][show]@local.T, tint(c['color'][show])*light[:, None]])
        axes, scale, glow = GALACTIC@local.T, pi, measured()
        low, note = glow, dict(kind='the stars around the Sun, as if this world were near')
    else:
        e, et, m, pos, local = orientation(g, online)
        show = c['magnitude'] < galaxy.FAINTEST
        u = (c['position']+c['motion']*((et/86400)/365.25))[show]
        light = 10**(-.4*(c['magnitude'][show]-SUN))
        color = tint(c['color'][show])
        planet_note = []
        try:
            found, planet_note, velocity = planets(e, et, m, pos, g)
            u = u+velocity/ephemeris.C  # Stellar aberration, up to 0.01 degrees.
            if found:
                u = np.vstack([u, [f[0] for f in found]])
                light = np.concatenate([light, [f[1] for f in found]])
                color = np.vstack([color, tint([TINTS[f[2]] for f in found])])
        except (Offline, ValueError) as why:
            planet_note = f'Planets as points left out: {why}'
        u = u/np.linalg.norm(u, axis=1, keepdims=True)
        rows = np.hstack([u@local.T, color*light[:, None]])
        axes = GALACTIC@local.T
        glow, dust = measured(), 'modeled dust cloud, brightness of Leinert et al. 1998'
        try:
            eye = (e.state(g['body'], et)[0]+m.T@pos-e.state(10, et)[0])/ephemeris.AU
            glow = glow+zodiacal.chart(eye, GALACTIC, glow.shape[:2])
        except Offline:
            dust = None
        low = glow
        scale = pi*g['sun']['au']**2
        note = dict(kind='measured from the Sun', planets=planet_note, zodiacal_light=dust)
    rows[:, 3:] *= scale
    # Tenth-magnitude stars per square degree, to radiance.
    unit = 10**(-.4*(10-SUN))*scale/radians(1)**2
    glow, low = glow*unit, low*unit
    # Averages over the hemisphere above the site: light on level ground from the whole sky.
    up = rows[:, 2] > 0
    ambient = (rows[up, 3:]*rows[up, 2:3]).sum(0)/pi
    h, w = low.shape[:2]
    b, l = np.radians((np.arange(h)+.5)/h*180-90), (np.arange(w)+.5)/w*2*pi
    q = np.stack([np.cos(b)[:, None]*np.cos(l), np.cos(b)[:, None]*np.sin(l), np.repeat(np.sin(b)[:, None], w, 1)], -1)@axes
    ambient = ambient+(low*(np.cos(b)[:, None]*np.maximum(0, q[..., 2]))[..., None]).sum((0, 1))*(pi/h)*(2*pi/w)/pi
    seen = q[..., 2] > 0
    if cam:
        from observations.sky import direction
        seen &= q@direction(cam['az'], cam['el']) > np.cos(radians(cam['hfov']/2))
    # What a light meter would weigh: the mean brightness, counted by light, of the sky in view.
    v = (low.max(2)*np.cos(b)[:, None]*(seen if seen.any() else 1))
    bright = max(float((v*low.max(2)).sum()/max(v.sum(), 1e-30)), 3*unit)
    # A small bright cloud in a dark sky may come out brighter than a sky full of stars.
    typical = max(float(np.median(low.max(2)[seen] if seen.any() else low)), unit)
    bright /= min(6., max(1., (bright/typical)**.6))
    return dict(rows=rows.astype('f'), glow=glow.astype('f'), axes=axes, ambient=ambient,
                bright=bright,
                report=dict(stars=len(rows), **note, sources='Gaia DR3, Hipparcos, Tycho-2'+(', H alpha map' if 'eye_kpc' not in g else ''),
                            sha256=hashlib.sha256((FOLDER/'catalog.npz').read_bytes()).hexdigest()))


def elsewhere(eye, g, cam, width):
    """The sky from a place far from the Sun, directions in galactic axes."""
    from observations.sky import direction
    c = catalog()
    p = c['position']@GALACTIC.T*(c['distance_pc']/1000)[:, None]-eye
    d = np.linalg.norm(p, axis=1)*1000
    magnitude = c['magnitude']+5*np.log10(np.maximum(d, 1e-3)/c['distance_pc'])
    show = (magnitude < galaxy.FAINTEST) & (d > .02)  # Leaves out the host star itself.
    more, faint, bv = galaxy.unseen(eye)
    home = np.linalg.norm(eye)*1000
    u = np.vstack([p[show]*1000/d[show, None], (more-eye)/np.linalg.norm(more-eye, axis=1, keepdims=True), [-eye/np.linalg.norm(eye)]])
    sun = 4.83+5*np.log10(home/10)
    light = 10**(-.4*(np.concatenate([magnitude[show], faint, [sun]])-SUN))
    color = tint(np.concatenate([c['color'][show], bv, [.65]]))
    note = dict(measured_stars=int(show.sum()), statistical_stars=len(faint), sun=dict(distance_pc=round(float(home), 2), magnitude=round(float(sun), 2)))
    if home <= galaxy.MEASURED_KPC*1000:
        glow = measured()
        return u, light, color, glow, glow, dict(kind='measured maps of the Sun\'s sky, stars moved to this place', **note)
    low = galaxy.diffuse(eye, 512)
    glow = low
    if cam:
        # Fine enough for this lens, and only where it looks.
        axis = direction(cam['az'], cam['el'])@np.array(g['to_galactic'])
        need = 360/cam['hfov']*width*.8
        glow = galaxy.diffuse(eye, 1024 if need < 1500 else 2048 if need < 3000 else 4096, axis=axis,
                              cone=float(np.cos(radians(min(175, cam['hfov']*.72+3)))))
    return u, light, color, glow, low, dict(kind='model of the galaxies', **note)


def count(heaven, cam, w, h, exposure, drift=(0., 0., 0.)):
    """How many points of light this exposure records in the frame, before terrain hides any."""
    from observations.sky import direction
    d, light = heaven['rows'][:, :3], heaven['rows'][:, 3:].max(1)
    # A moving star shares its light among the pixels of its trail.
    trail = np.linalg.norm(np.cross(d, drift), axis=1)/(2*np.tan(radians(cam['hfov'])/2)/w)
    light = light/np.maximum(1, trail)
    axes = [direction(cam['az'], cam['el']), direction(cam['az']+90, 0), direction(cam['az'], cam['el']+90)]
    z, x, y = (d@a for a in axes)
    t = np.tan(radians(cam['hfov'])/2)
    inside = (z > .02) & (np.abs(x) < z*t) & (np.abs(y) < z*t*h/w) & (d[:, 2] > 0)
    # The sharpest pixel of the lens blur gets half of the light. 0.003 is one step above black.
    return int((inside & (light*.5*exposure/(2*t/w)**2 > .003)).sum())
