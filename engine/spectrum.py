"""Eight-band sunlight and single scattering for temperate planets.

Distances in km. Integrate both the curved path to the star and the path
from scatterer to eye. The response is a simple daylight-balanced camera,
not a CIE standard observer. No external spectra or lookup tables required.
"""
import numpy as np

NM = np.arange(400., 701., 40.)  # 400 through 680 nm
RESPONSE = np.exp(-.5*((NM[:, None]-[607, 543, 454])/[42, 34, 30])**2)


def planck(kelvin):
    t = np.asarray(kelvin)[..., None]
    if not np.all(np.isfinite(t) & (t >= 500) & (t <= 100000)):
        raise ValueError('Temperature must be between 500 and 100000 K')
    return (550/NM)**5/np.expm1(14387769/(NM*t))


CAMERA = RESPONSE/(planck(5778) @ RESPONSE)


def stellar_rgb(kelvin):
    rgb = planck(kelvin) @ CAMERA
    return rgb / rgb.max(axis=-1, keepdims=True)


def coefficients(aerosol, ozone):
    # Vertical optical depths. Broad approximate Chappuis absorption.
    ray = .097*(550/NM)**4.08
    haze = aerosol*(550/NM)**1.25
    gas = .038*ozone*np.exp(-.5*((NM-602)/56)**2)
    return np.stack((ray, haze, gas))


def density(h):
    return np.stack((np.exp(-h/8)/8, np.exp(-h/1.3)/1.3,
                     np.maximum(0, 1-abs(h-25)/15)/15), -1)


def column(height, mu, radius=6371., steps=56):
    """Sunward path at local solar zenith cosine mu. Mask planetary shadow."""
    r = radius+np.asarray(height)
    b = r*mu
    end = np.sqrt(b*b+(radius+100)**2-r*r)-b
    u = np.linspace(0, 1, steps+1)**2
    t = end[..., None]*(u[1:]+u[:-1])*.5
    h = np.sqrt(r[..., None]**2+t*(2*b[..., None]+t))-radius
    integral = (density(np.maximum(h, 0))*np.diff(u)[:, None]).sum(-2)*end[..., None]
    return np.where(((b < 0) & (r*r-b*b < radius**2))[..., None], 1e6, integral)


def atmosphere(elevation, kelvin=5350., aerosol=.06, ozone=1., radius=6371.):
    """Sky radiance table by view elevation sine and star separation cosine."""
    if not (-90 <= elevation <= 90 and 0 <= aerosol <= 2 and 0 <= ozone <= 10):
        raise ValueError('Invalid atmosphere')
    tau = coefficients(aerosol, ozone)
    sun = np.sin(np.radians(elevation))
    spectrum = planck(kelvin)*(5778/kelvin)**4
    direct = (spectrum*np.exp(-column(0., sun, radius)@tau)) @ CAMERA
    m = np.linspace(0, 1, 96)[:, None]**2
    end = np.sqrt((radius*m)**2+200*radius+10000)-radius*m
    edges = end*np.linspace(0, 1, 65)**2
    t, ds = .5*(edges[:, 1:]+edges[:, :-1]), np.diff(edges)
    r = np.sqrt(radius**2+t*(t+2*radius*m))
    rho = density(r-radius)*ds[..., None]
    eye = (np.cumsum(rho, axis=1)-.5*rho)@tau
    table = []
    for c in np.linspace(-1, 1, 65):
        # Limit the dot product to the range realizable at this elevation.
        span = np.sqrt((1-m*m)*(1-sun*sun))
        local = (radius*sun+t*np.clip(c, m*sun-span, m*sun+span))/r
        trans = np.exp(-eye-column(r-radius, local, radius)@tau)
        pr = .1875*(1+c*c)
        g = .76
        pm = .25*(1-g*g)/(1+g*g-2*g*c)**1.5
        scatter = rho[..., :1]*tau[0]*pr + rho[..., 1:2]*tau[1]*.92*pm
        table.append(((scatter*trans).sum(1)*spectrum) @ CAMERA)
    return direct, np.stack(table, 1)


def display(rgb, exposure=1.):
    """Common smooth shoulder in linear RGB, then a soft roll toward white."""
    a = np.maximum(0, rgb*exposure)
    peak = np.maximum(1e-10, a.max(-1, keepdims=True))
    a /= peak
    a += (1-a)*(1-np.exp(-.11*np.maximum(0, peak-1)))
    a *= peak/(.78+peak)
    return np.uint8(np.clip(255*np.where(a < .0031308, 12.92*a, 1.055*a**(1/2.4)-.055)+.5, 0, 255))
