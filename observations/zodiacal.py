"""Sunlight scattered by the dust between the planets: zodiacal light, gegenschein and outer corona.

The dust thins out as r^-1.3, as the Helios probes found (Leinert et al.
1981, 1981A&A...103..177L), and as exp(-2.6 |sin latitude|), chosen to match the measured poles, around
the plane of symmetry of Kelsall et al. 1998 (doi 10.1086/306380).
Its scattering function is the one fitted to visible light by Hong 1985 (1985A&A...146...67H). One factor
sets the brightness 90 degrees from the Sun, seen from Earth, to the value of Leinert et al. 1998
(doi 10.1051/aas:1998105). The same cloud then gives the light seen from any other planet.
"""
from functools import lru_cache
from math import pi, radians

import numpy as np

INCLINATION, NODE, POWER, FLAT = radians(2.03), radians(77.7), 1.3, 2.6
LOBES = ((.70, .665), (-.20, .330), (-.81, .005))  # Hong 1985, for density falling as r^-1.3.
AT_90 = 202.  # Tenth-magnitude stars per square degree at 90 degrees in the ecliptic, Leinert table 16.
OBLIQUITY = radians(23.4392911)
ECLIPTIC = np.array([[1, 0, 0], [0, np.cos(OBLIQUITY), np.sin(OBLIQUITY)], [0, -np.sin(OBLIQUITY), np.cos(OBLIQUITY)]])
SUN_DISK = 10**(.4*(10+26.76))/(pi*radians(.26656)**2)*radians(1)**2  # Mean brightness of the solar disk, same unit.
WARM = np.array([1.05, .99, .91])  # Slightly redder than the Sun, Leinert et al. 1998, section 8.4.2.


def density(p):
    """Relative dust density at heliocentric ecliptic positions in au."""
    r = np.maximum(np.linalg.norm(p, axis=-1), .02)
    z = np.abs(p@np.array([np.sin(NODE)*np.sin(INCLINATION), -np.cos(NODE)*np.sin(INCLINATION), np.cos(INCLINATION)]))/r
    return r**-POWER*np.exp(-FLAT*z)*(r < 5.2)


def scattering(c):
    """Phase function against the cosine of the scattering angle, 1 is forward."""
    return sum(w*(1-g*g)/(1+g*g-2*g*c)**1.5 for g, w in LOBES)/(4*pi)


def column(eye, d):
    """Light from directions d seen from eye, before calibration."""
    r0 = np.linalg.norm(eye)
    along = -(d@eye)  # Distance to the point nearest to the Sun, au.
    near = np.sqrt(np.maximum(r0*r0-along*along, 1e-10))
    # Toward the Sun, equal steps of the angle at the Sun follow the dust where it is dense. Away from it, steps grow with distance.
    first, last = np.arctan2(-along, near), np.arctan2(6.5+r0-along, near)
    toward = along > 0
    total = 0
    n = 72
    for i in range(n):
        a = first+(last-first)*(i+.5)/n
        grow = np.log(1+6.5/r0)
        far = r0*np.exp(grow*(i+.5)/n)
        s = np.where(toward, along+near*np.tan(a), far-r0)
        step = np.where(toward, near/np.cos(a)**2*(last-first)/n, far*grow/n)
        p = eye+d*s[..., None]
        r2 = (p*p).sum(-1)
        total = total+density(p)*scattering(-(p*d).sum(-1)/np.sqrt(r2))/r2*step
    return total


@lru_cache(1)
def factor():
    return AT_90/float(np.mean(column(np.array([1., 0, 0]), np.array([[0, 1., 0], [0, -1., 0]]))))


def light(eye, d):
    """Tenth-magnitude stars per square degree, linear RGB, for ICRF directions d from eye (ICRF, au from the Sun)."""
    eye = ECLIPTIC@np.asarray(eye, float)
    out = factor()*column(eye, np.asarray(d)@ECLIPTIC.T)[..., None]*WARM
    r0 = np.linalg.norm(eye)
    apart = np.arccos(np.clip(-(np.asarray(d)@ECLIPTIC.T)@eye/r0, -1, 1))
    rho = np.maximum(np.sin(apart)*r0/.00465047, 1.01)
    # Corona of electrons and dust close to the Sun, November and Koutchmy 1996, doi 10.1086/177566.
    corona = 1e-6*(3.670*rho**-18+1.939*rho**-7.8+.0551*rho**-2.5)*SUN_DISK
    share = np.clip((radians(12)-apart)/radians(6), 0, 1)
    return np.maximum(out, (corona*share)[..., None])


def chart(eye, axes, shape):
    """The same on a map of the sky. axes are the rows that turn ICRF into the frame of the map."""
    h, w = shape
    def grid(h, w):
        b, l = np.radians((np.arange(h)+.5)/h*180-90)[:, None], ((np.arange(w)+.5)/w*2*pi)[None]
        return np.stack([np.cos(b)*np.cos(l), np.cos(b)*np.sin(l), np.sin(b)*np.ones_like(l)], -1)@axes
    # Coarse everywhere, exact near the Sun, where the light changes quickly.
    k = max(1, w//360)
    small = np.log(np.maximum(light(eye, grid(h//k, w//k)), 1e-6))
    small = np.pad(small, ((1, 1), (1, 1), (0, 0)), 'wrap')
    small[0], small[-1] = small[1], small[-2]
    y, x = (np.arange(h)+.5)/k+.5, (np.arange(w)+.5)/k+.5
    i, j = np.minimum(y.astype(int), small.shape[0]-2), np.minimum(x.astype(int), small.shape[1]-2)
    v, u = (y-i)[:, None, None], (x-j)[None, :, None]
    rows = small[:, j]*(1-u)+small[:, j+1]*u
    out = np.exp(rows[i]*(1-v)+rows[i+1]*v)
    d = grid(h, w)
    near = d@(-np.asarray(eye)/np.linalg.norm(eye)) > np.cos(radians(14))
    out[near] = light(eye, d[near])
    return out
