"""Small-field synthetic source for comparing pupils on identical stars."""
import numpy as np
from scipy.ndimage import map_coordinates

from engine import spectrum, telescope


def field(w, h):
    """Fixed angular width. Correlated turbulent sheets and two star populations."""
    y, x = np.indices((h, w), dtype='f4')
    x = (x+.5)/w-.5
    y = (y+.5-h/2)/w
    rng = np.random.default_rng(1284)

    def structure(a, b):
        value = np.zeros_like(a)
        for i in range(10):
            scale = 3.2*2**i
            grid = rng.normal(size=(192, 192)).astype('f')
            value += .55**(i*.77)*map_coordinates(grid, [a*scale, b*scale], mode='grid-wrap', order=1)
        return value

    swirl = structure(x, y)
    column = structure(x+.065*swirl, y-.053*swirl)
    ridge = structure(.72*x+.12*y, 1.8*y+.5*x+.22*column)
    distance = np.hypot(x-.154, y+.059)
    dust = np.exp(np.clip(1.7*ridge-.82+1.4*column, -5, 4))
    boundary = y-.34*x-.061-.056*column+.032*ridge+.038*np.cos(11*x)
    blue = .004*np.exp(.73*column-.66*ridge)/(distance**1.5+.009)
    amber = (.052+.23*np.exp(-abs(boundary)*82))*np.exp(.85*column+.58*ridge)
    amber *= .12+.88/(1+np.exp(-boundary*51))
    nebula = blue[..., None]*[.18,.59,.92]+amber[..., None]*[1.,.345,.092]
    nebula *= np.exp(-dust[..., None]*[.22,.39,.61])
    stars = np.zeros_like(nebula)
    for count, cluster in [(1750, False), (630, True)]:
        pts = rng.normal([.154,-.059], [.079,.069], (count,2)) if cluster else rng.uniform(-.5,.5,(count,2))
        flux = np.minimum(rng.pareto(.79, count), 1600)*.24
        rgb = spectrum.stellar_rgb(np.exp(rng.uniform(np.log(2600), np.log(22000), count)))
        if cluster:
            pts[:4] = [[.154,-.059], [-.265,.051], [.018,-.133], [.37,.134]]
            flux[:4] = [68000,18000,7500,2600]
            rgb[:4] = spectrum.stellar_rgb([17000,3800,7600,4500])
        i, j = np.floor(pts*w+[w/2,h/2]).astype(int).T
        ok = (i>=0)&(i<w)&(j>=0)&(j<h)
        np.add.at(stars,(j[ok],i[ok]),rgb[ok]*flux[ok,None]*(w/1920)**2)
    return nebula+stars


def render(w, h, name):
    return telescope.observe(field(w, h), name, 23.04/w)
