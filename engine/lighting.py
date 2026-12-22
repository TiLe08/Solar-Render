"""Which light reaches the ground: direct Sun, partial or total eclipse, or a planet at night."""
from math import asin, atan2, cos, degrees, pi, radians, sin

import numpy as np

from observations.sky import direction

COPPER = np.array([1., .22, .05])


def eclipse(sun, targets):
    """Visible share of the limb-darkened solar disk, its bright center, and who covers it."""
    s = direction(sun['az'], sun['el'])
    R = radians(sun['diameter']/2)
    n = 65
    y, x = (np.mgrid[:n, :n]-n//2)/(n/2)*R
    disk = x*x+y*y < R*R
    flux = np.where(disk, 1-.6*(1-np.sqrt(np.maximum(0, 1-(x*x+y*y)/(R*R)))), 0)
    right = np.array([cos(radians(sun['az'])), -sin(radians(sun['az'])), 0])
    up = np.cross(right, s)
    rays = s+x[..., None]*right+y[..., None]*up
    rays /= np.linalg.norm(rays, axis=-1, keepdims=True)
    left, blockers = flux.copy(), []
    for t in targets:
        d = direction(t['az'], t['el'])
        # Silhouette of an oblate body, squashed along its projected pole.
        a, b = t['radii_km']
        pole = np.array(t['pole_enu'])
        axis = pole-d*(pole@d)
        size = np.linalg.norm(axis)
        axis = axis/size if size > 1e-9 else up
        side = np.cross(d, axis)
        half = np.sqrt(b*b*size**2+a*a*(1-size**2))/a
        r = asin(min(1, a/t['distance_km']))
        cover = ((rays@side)/np.sin(r))**2+((rays@axis)/(np.sin(r)*half))**2 < 1
        cover &= rays@d > 0
        if (cover & disk).any() and t['distance_km'] < sun['au']*149597870.7:
            left[cover] = 0
            blockers.append(t.get('id'))
    share = float(left.sum()/flux.sum())
    # Report the center of the visible crescent, so that shadows follow it.
    v = (rays*left[..., None]).sum((0, 1)) if share > 0 else s
    return share, v/np.linalg.norm(v), blockers


def reflected(t):
    """Illuminance from a planet in the sky, relative to direct sunlight, for a diffuse globe."""
    p = radians(t['phase'])
    phase = (sin(p)+(pi-p)*cos(p))/pi
    return max(0, phase)*(t['radii_km'][0]/t['distance_km'])**2


def resolve(g, colors, atmosphere=None, starlight=None):
    """Light source for the renderer. colors maps body IDs to their mean disk color."""
    sun = g['sun']
    s = direction(sun['az'], sun['el'])
    out = dict(kind='sun', beam=[1., 1., 1.], direction=s.tolist(), diameter=sun['diameter'], eclipsed_by=[], share=1.)
    targets = g.get('targets') or ([g['planet']] if g.get('planet') else [])
    if atmosphere:
        if sun['el'] <= 0:
            raise ValueError('Night under a dense atmosphere is not modeled. Choose a time with the Sun up')
        out.update(kind='diffuse sky', beam=atmosphere['beam'])
        return out
    if sun['el']+sun['diameter']/2 > 0:
        share, v, by = eclipse(sun, targets)
        out.update(share=share, eclipsed_by=by, direction=v.tolist())
        if share > 0:
            out['beam'] = [share*c for c in g.get('star_rgb', (1., 1., 1.))]
            if by:
                out['kind'] = 'partially eclipsed Sun'
            return out
        if 399 in by:
            # Sunlight bent through Earth's air. Roughly 1/20000 of full Sun, strongly red.
            t = next(t for t in targets if t['id'] == 399)
            out.update(kind='Earth atmosphere during a total eclipse', beam=(5e-5*COPPER).tolist(), diameter=t['diameter'],
                       direction=direction(t['az'], t['el']).tolist())
            return out
    lamps = [(reflected(t)*np.mean(colors.get(t['id'], [.4]*3)), t) for t in targets if t['el'] > 0]
    power, t = max(lamps, key=lambda q: q[0], default=(0, None))
    if power < 1e-7 and starlight is not None:
        out.update(kind='starlight', beam=[float(c) for c in starlight], share=0.)
        return out
    if power < 1e-7:
        raise ValueError('Dark scene: the Sun is hidden and no sunlit planet lights this site. Choose another time or place')
    beam = reflected(t)*np.array(colors.get(t['id'], [.4]*3))
    p = np.array(t['solar_enu'])
    d = direction(t['az'], t['el'])
    # The bright limb, not the center of the disk, is where the light comes from.
    v = d+p*sin(radians(t['diameter']/2))*(1-t['lit'])*.8
    v /= np.linalg.norm(v)
    if v[2] <= 0:
        v = d
    out.update(kind=f"light reflected by body {t['id']}", beam=beam.tolist(), direction=v.tolist(),
               diameter=t['diameter']*max(.15, t['lit']))
    return out


def angles(v):
    return dict(az=degrees(atan2(v[0], v[1])) % 360, el=degrees(asin(max(-1, min(1, v[2])))))
