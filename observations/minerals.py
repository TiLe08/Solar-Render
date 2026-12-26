"""Colors of minerals and of oxide films on iron, from spectra measured in the laboratory.

    python -m observations.minerals            lists all powders with their color
    python -m observations.minerals magnetite  colors of iron under a film of that oxide

Colors are linear sRGB, seen in sunlight. Gray stays gray.
"""
from functools import lru_cache
import json
import math
from pathlib import Path
import sys

import numpy as np

FILE = Path(__file__).resolve().parents[1]/'data/optics/minerals.json'


@lru_cache(1)
def library():
    return json.loads(FILE.read_text())


@lru_cache(1)
def _eye():
    """Wavelengths, the three color curves of the eye (Wyman et al. 2013) under sunlight, and the matrix to linear sRGB."""
    w = np.array(library()['wavelength_nm'], float)

    def hump(m, a, b):
        return np.exp(-.5*((w-m)*np.where(w < m, a, b))**2)
    curves = np.array([1.056*hump(599.8, .0264, .0323)+.362*hump(442, .0624, .0374)-.065*hump(501.1, .049, .0382),
                       .821*hump(568.8, .0213, .0247)+.286*hump(530.9, .0613, .0322),
                       1.217*hump(437, .0845, .0278)+.681*hump(459, .0385, .0725)])
    curves = curves/(w**5*np.expm1(1.4388e7/w/5772))
    curves /= curves.sum(1)[:, None]
    return w, curves*np.array([[.9505], [1.], [1.089]]), np.array([[3.2406, -1.5372, -.4986], [-.9689, 1.8758, .0415], [.0557, -.204, 1.057]])


def color(reflectance):
    """Linear sRGB of a reflectance given at the wavelengths of the library. The last axis is the wavelength."""
    _, curves, matrix = _eye()
    return np.asarray(reflectance)@curves.T@matrix.T


def powder(name):
    known = library()['powders']
    if name not in known:
        raise ValueError(f'Unknown mineral {name}. Known: '+' '.join(known))
    return color(known[name]['reflectance'])


def fullness(law, phase_deg=30.):
    """How much brighter dust looks in full light than in the laboratory, where the light comes from 30 degrees aside."""
    w, g, rise, wide = law['w'], law['g'], law['rise'], law['wide']
    root = math.sqrt(1-w)

    def seen(a):
        def spread(x):
            return (1+2*x)/(1+2*x*root)
        m = math.cos(a)
        return ((1+rise/(1+math.tan(a/2)/wide))*(1-g*g)/(1+2*g*m+g*g)**1.5+spread(m)*spread(1.)-1)/(m+1)
    return seen(0.)/seen(math.radians(phase_deg))


def film(oxide, nm):
    """Colors of iron under oxide films of these thicknesses, seen from straight above. Light from the top and the
    bottom of the film adds up or cancels: the straw, purple and blue of tempered steel. The high index of the oxides
    bends all light nearly upright inside the film, so the color changes little with the angle."""
    r = library()['refractive']
    w, iron, cover = _eye()[0], *(np.array(r[k]['n'])+1j*np.array(r[k]['k']) for k in ('iron', oxide))
    top, bottom = (1-cover)/(1+cover), (cover-iron)/(cover+iron)
    p = bottom*np.exp(4j*np.pi*cover*np.atleast_1d(np.asarray(nm, float))[:, None]/w)
    return np.maximum(color(abs((top+p)/(1+top*p))**2), 0)


def main():
    if len(sys.argv) > 1:
        for d, c in zip(range(0, 161, 10), film(sys.argv[1], range(0, 161, 10))):
            print(f'{d:4} nm  '+' '.join(f'{x:.3f}' for x in c))
        return
    for k, m in library()['powders'].items():
        print(f'{k:16} '+' '.join(f'{x:.3f}' for x in powder(k))+f"  {m['what']}")


if __name__ == '__main__':
    main()
