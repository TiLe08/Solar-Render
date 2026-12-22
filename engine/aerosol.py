"""Scattering by dust, haze and droplets of any size and color, from Mie theory.

A world's air is described by what floats in it. This turns particle size and refractive index into
the numbers the sky needs: how much light is lost, how much of it is scattered, and in which directions.
Method: Bohren and Huffman 1983, Absorption and Scattering of Light by Small Particles, appendix A.
"""
from functools import lru_cache

import numpy as np

WAVES = 390+30*np.arange(12)  # nm, as in engine/weather/air.hpp
ANGLES = np.concatenate((np.arange(0, 10, .25), np.arange(10, 30, 1.), np.arange(30, 181, 2.5)))


def sphere(x, m, mu):
    """Efficiencies for extinction and scattering, and |S1|^2+|S2|^2 at the cosines mu."""
    n = int(x+4*x**(1/3)+2)
    mx = m*x
    size = int(max(n, abs(mx))+16)
    d = np.zeros(size+1, complex)
    for k in range(size, 0, -1):
        d[k-1] = k/mx-1/(d[k]+k/mx)
    psi0, psi1, chi0, chi1 = np.cos(x), np.sin(x), -np.sin(x), np.cos(x)
    pi0, pi1 = np.zeros_like(mu), np.ones_like(mu)
    s1, s2 = np.zeros(len(mu), complex), np.zeros(len(mu), complex)
    ext = sca = 0.
    for k in range(1, n+1):
        psi = (2*k-1)*psi1/x-psi0
        chi = (2*k-1)*chi1/x-chi0
        xi, xi1 = complex(psi, -chi), complex(psi1, -chi1)
        a = ((d[k]/m+k/x)*psi-psi1)/((d[k]/m+k/x)*xi-xi1)
        b = ((m*d[k]+k/x)*psi-psi1)/((m*d[k]+k/x)*xi-xi1)
        ext += (2*k+1)*(a+b).real
        sca += (2*k+1)*(abs(a)**2+abs(b)**2)
        tau = k*mu*pi1-(k+1)*pi0
        f = (2*k+1)/(k*(k+1))
        s1 += f*(a*pi1+b*tau)
        s2 += f*(a*tau+b*pi1)
        pi0, pi1 = pi1, ((2*k+1)*mu*pi1-(k+1)*pi0)/k
        psi0, psi1, chi0, chi1 = psi1, psi, chi1, chi
    return 2/x**2*ext, 2/x**2*sca, abs(s1)**2+abs(s2)**2


@lru_cache(16)
def table(radius_um, variance, real, imaginary):
    """Extinction relative to 550 nm, share of it that is scattered, and the phase function by wavelength.

    radius_um and variance are the effective radius and variance of a gamma distribution. imaginary is a
    tuple of (wavelength in nm, imaginary refractive index) pairs. Phase functions integrate to 1 over the sphere.
    """
    if not .02 <= radius_um <= 20 or not .01 <= variance <= .4 or not 1.01 <= real <= 3:
        raise ValueError('particles need a radius of .02 to 20 micrometers, a variance of .01 to .4 and a refractive index of 1.01 to 3')
    mu = np.cos(np.radians(ANGLES))
    r = radius_um*np.exp(np.linspace(np.log(.04), np.log(1+7*variance**.5), 56))
    weight = r**((1-3*variance)/variance)*np.exp(-r/(radius_um*variance))*r  # Steps are equal in log r.
    known = np.array(sorted(imaginary), float)
    ext, albedo, phase = [], [], []
    for wave in [*WAVES, 550]:
        k = float(np.exp(np.interp(wave, known[:, 0], np.log(np.maximum(known[:, 1], 1e-9)))))
        e = s = 0.
        p = np.zeros(len(mu))
        for a, w in zip(r, weight):
            x = 2*np.pi*a*1000/wave
            q, c, i = sphere(x, complex(real, k), mu)
            e += w*a*a*q
            s += w*a*a*c
            p += w*i*(wave/1000)**2
        angle = np.radians(ANGLES)
        p /= 2*np.pi*np.trapezoid(p*np.sin(angle), angle)
        ext.append(e)
        albedo.append(s/e)
        phase.append(p)
    return np.array(ext[:-1])/ext[-1], np.array(albedo[:-1]), np.array(phase[:-1])
