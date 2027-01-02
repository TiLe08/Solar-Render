"""The mineral haze at the edge of day on a hot giant planet, from published numbers to light.

library/worlds/NAME.json gives a planet `mist`: temperature by pressure, grain minerals, sizes and amounts. Here they become
heights (hydrostatic balance), colors (Mie theory with measured refractive indices) and lines of sodium and potassium.
engine/mist/mist.cpp then follows the light. See guides/mist.md.
"""
import hashlib
import json
import os
import subprocess
import tempfile
from functools import lru_cache
from math import cos, radians, sin, asin, sqrt, pi
from pathlib import Path

import numpy as np

from engine import aerosol

ROOT = Path(__file__).resolve().parents[1]
K, AMU = 1.380649e-23, 1.66053907e-27
WAVES = aerosol.WAVES
NW = 132  # Wavelengths followed. Six of them share each path.
FINE = 390+330*(np.arange(NW)+.5)/NW


def profile(m, levels=600):
    """Height in m above the deepest level, pressure in Pa and temperature, in hydrostatic balance."""
    bar, kelvin = np.array(m['temperature']).T
    lnp = np.linspace(np.log(bar[0]), np.log(m['top_bar']), 6000)
    t = np.interp(-lnp, -np.log(bar), kelvin)
    scale = K*t/(m['molar_mass_g']*AMU*m['gravity'])
    z = np.concatenate(([0], np.cumsum(.5*(scale[1:]+scale[:-1])*-np.diff(lnp))))
    at = np.linspace(0, z[-1], levels)
    return at, 1e5*np.exp(np.interp(at, z, lnp)), np.interp(at, z, t)


def minerals():
    return json.loads((ROOT/'library/minerals.json').read_text())['minerals']


def blend(parts):
    """Refractive index of a grain of several minerals by wavelength: Bruggeman's rule."""
    book, total = minerals(), sum(parts.values())
    eps = []
    for w in WAVES:
        known = []
        for name, share in parts.items():
            lam, n, k = np.array(book[name]['index']).T
            known.append((share/total, complex(np.interp(w, lam, n), np.interp(w, lam, k))**2))
        e = sum(f*x for f, x in known)
        for _ in range(400):
            e = sum(f*x/(x+2*e) for f, x in known)/sum(f/(x+2*e) for f, x in known)
        eps.append(e)
    return np.sqrt(np.array(eps))


def density(parts):
    book = minerals()
    return sum(f*book[n]['density'] for n, f in parts.items())/sum(parts.values())


@lru_cache(8)
def grains(radius_um, spread, parts):
    """Extinction efficiency over the mean area, share scattered and phase function of a log-normal mix of sizes."""
    m = blend(dict(parts))
    mu = np.cos(np.radians(aerosol.ANGLES))
    x = np.linspace(-2.6, 2.6, 41)
    r, weight = radius_um*np.exp(x*np.log(spread)), np.exp(-.5*x*x)
    out = []
    for w, n in zip(WAVES, m):
        e = s = 0.
        p = np.zeros(len(mu))
        for a, g in zip(r, weight):
            q, c, i = aerosol.sphere(2*pi*a*1000/w, complex(n), mu)
            e, s, p = e+g*a*a*q, s+g*a*a*c, p+g*i
        angle = np.radians(aerosol.ANGLES)
        out.append((e, s/e, p/(2*pi*np.trapezoid(p*np.sin(angle), angle))))
    mass = 4/3*density(dict(parts))*(weight*r**3).sum()*1e-6  # kg per m2 of pi r^2
    return np.array([o[0] for o in out])/mass, np.array([o[1] for o in out]), np.array([o[2] for o in out]), m


def vapor(m, p, t):
    """Absorption per m by the lines of sodium and potassium, for each wavelength and level."""
    n = p/(K*t)
    nu = 1e7/FINE[:, None]
    out = np.zeros((NW, len(p)))
    for line in m['lines']:
        # Lorentz wings. The cores are narrower than the steps in wavelength, so each step takes its mean.
        half = line['half_width_cm_atm']*(p/101325)*(296/t)**line['cools']
        edge = [1e7/(FINE[:, None]+d*330/NW/2) for d in (-1, 1)]
        c = 1e7/line['nm']
        share = (np.arctan((edge[0]-c)/half)-np.arctan((edge[1]-c)/half))/pi/(edge[0]-edge[1])
        out += 8.853e-13*line['strength']*share*(n*line['amount'])*1e-4
    return out


def color():
    """What light of each wavelength adds to linear red, green and blue. Daylight of 6504 K is white."""
    def lobe(c, a, b):
        t = (FINE-c)*np.where(FINE < c, a, b)
        return np.exp(-.5*t*t)
    xyz = np.stack([.362*lobe(442, .0624, .0374)+1.056*lobe(599.8, .0264, .0323)-.065*lobe(501.1, .0490, .0382),
                    .821*lobe(568.8, .0213, .0247)+.286*lobe(530.9, .0613, .0322), 1.217*lobe(437, .0845, .0278)+.681*lobe(459, .0385, .0725)])
    rgb = np.array([[3.2406, -1.5372, -.4986], [-.9689, 1.8758, .0415], [.0557, -.2040, 1.0570]])@xyz
    white = (FINE/550.)**-5/np.expm1(1.4387769e7/(FINE*6504))
    return (rgb/(rgb*white).mean(1, keepdims=True)).T


def ramp(x, a, b):
    """0 at a, 1 at b, smooth in the logarithm."""
    u = np.clip(np.log(x/a)/np.log(b/a), 0, 1)
    return u*u*(3-2*u)


def build():
    f = ROOT/'engine/mist/mist.cpp'
    exe = ROOT/'.build'/('mist-'+hashlib.sha256(f.read_bytes()).hexdigest()[:16])
    if not exe.exists():
        exe.parent.mkdir(exist_ok=True)
        with tempfile.TemporaryDirectory(dir=exe.parent) as d:
            subprocess.run(['g++', '-std=c++20', '-O3', '-march=x86-64-v3', '-ffast-math', '-fopenmp', str(f), '-o', d+'/mist'], check=True)
            os.replace(d+'/mist', exe)
    return exe


def state(m):
    """Everything the tracer needs about the air, and numbers worth telling."""
    z, p, t = profile(m)
    bar, gas = p/1e5, p*m['molar_mass_g']*AMU/(K*t)
    lines, facts = {}, {}
    for name, short in (('oxides', 'ox'), ('silicates', 'si')):
        g = m[name]
        ext, albedo, phase, n = grains(g['radius_um'], g['spread'], tuple(g['parts'].items()))
        load = g['mass_share']*gas*ramp(bar, *g['from_bar'])*(1-ramp(bar, *g['until_bar']))
        lines[{'ox': 'oxide', 'si': 'silicate'}[short]] = load
        lines['ext_'+short], lines['albedo_'+short], lines['phase_'+short] = ext, albedo, phase
        facts[name] = dict(scattered=[round(float(x), 4) for x in albedo], index_550=[round(float(np.interp(550, WAVES, v)), 4) for v in (n.real, n.imag)], m2_per_kg_550=round(float(np.interp(550, WAVES, ext)), 1))
    a = 5500.  # Angstrom
    h2 = 8.14e-13/a**4+1.28e-6/a**6+1.61/a**8  # cm2, Dalgarno and Williams 1962
    he = 5.484e-14/a**4*(1+2.44e5/a**2)**2     # cm2, Chan and Dalgarno 1965
    cross = (.86*h2+.14*he)*1e-4
    lines.update(rayleigh=cross*p/(K*t), temperature=t, vapor=vapor(m, p, t), top=z[-1], radius=m['radius_m'])
    # A few kilometers into the lower clouds no light is left. Denser than one grain in 2.5 km looks no different.
    lines['silicate'] = np.minimum(lines['silicate'], 4e-4/lines['ext_si'].max())
    # Near the line centers nothing is seen through the vapor anyway. A cap of one grain depth, or 50 km in clear air, keeps the steps long.
    grain = lines['oxide']*lines['ext_ox'].min()+lines['silicate']*lines['ext_si'].min()
    lines['vapor'] = np.minimum(lines['vapor'], np.maximum(2e-5, grain))
    dz = z[1]-z[0]
    ext = lines['oxide']*np.interp(550, WAVES, lines['ext_ox'])+lines['silicate']*np.interp(550, WAVES, lines['ext_si'])+lines['rayleigh']
    tau = np.cumsum(ext[::-1])[::-1]*dz
    tau_ox = np.cumsum(lines['oxide'][::-1])[::-1]*dz*np.interp(550, WAVES, lines['ext_ox'])
    facts.update(one_bar=float(np.interp(-1, -tau, bar)), oxide_depth=float(tau_ox[0]), scale_height_km=float(K*np.interp(-.01, -bar, t)/(m['molar_mass_g']*AMU*m['gravity'])/1000))
    facts['height'] = lambda b: float(np.interp(-np.log(b*1e5), -np.log(p), z))
    facts['tau_at'] = lambda b: float(np.interp(-b, -bar, tau))
    return lines, facts


def world(name):
    """The haze of a planet of another star, from library/worlds."""
    from observations import worlds
    found = worlds.find(str(name))
    if not found or 'mist' not in found[0]['planets'][found[1]]:
        raise ValueError(f'{name} has no mist in library/worlds yet. See guides/mist.md')
    return found[0]['planets'][found[1]]['mist'], found[0]['title']+' '+found[1]


def sun(lat, east):
    """Direction east, north and up of a star that stands still over longitude 0."""
    a, b = radians(lat), radians(east)
    return [-sin(b), -sin(a)*cos(b), cos(a)*cos(b)]


KEYS = dict(lat=(-89, 89), east=(-180, 180), eye_bar=(1e-5, 1), span=(5, 1000), seed=(0, 1e9), spp=(6, 4096), width=(64, 8192), height=(64, 8192))


def resolve(p):
    extra = set(p)-{*KEYS, 'flight', 'mist', 'camera', 'quality', 'title'}
    if extra:
        raise ValueError(f"a flight through mist takes {', '.join(sorted(KEYS))}, camera and title, not {', '.join(sorted(extra))}")
    world(p['flight'])
    q = dict(lat=45., east=-84., eye_bar=.0004, span=110, seed=84, **{})
    q.update(p)
    for k, (lo, hi) in KEYS.items():
        if k in q and not (type(q[k]) in (int, float) and lo <= q[k] <= hi):
            raise ValueError(f'{k} is a number from {lo:g} to {hi:g}')
    d = sun(q['lat'], q['east'])
    q['sun'] = dict(el=round(np.degrees(asin(d[2])).item(), 2), az=round(np.degrees(np.arctan2(d[0], d[1])).item() % 360, 2))
    q.setdefault('camera', dict(az=round(q['sun']['az']+15, 1), el=-4., hfov=76.))
    for k, (lo, hi) in dict(az=(-360, 360), el=(-89, 89), hfov=(1, 120)).items():
        if not lo <= q['camera'][k] <= hi:
            raise ValueError(f'{k} is a number from {lo} to {hi}')
    q.setdefault('spp', dict(preview=24, standard=40, final=120)[q.get('quality', 'preview')])
    return q


def draw(q, out, quality='preview'):
    from PIL import Image
    m, _ = world(q['flight'])
    w, h = q.get('width', 960), q.get('height', 540)
    pic, var, star, facts = trace(m, sun(q['lat'], q['east']), q['camera'], w, h, q['spp'], q['eye_bar'], q['seed'])
    smooth = quiet(pic, var, facts['guide'])
    if not np.all(np.isfinite(smooth+star)):
        raise ValueError('Nonfinite radiance in the mist')
    Image.fromarray(develop(smooth+star, q['span'], q['seed'])).save(out)
    hot = float(np.interp(-.01, -np.array(m['temperature'])[:, 0][::1], np.array(m['temperature'])[:, 1]))
    planck = lambda t: float((color()@EYE*(FINE/550.)**-5/np.expm1(1.4387769e7/(FINE*t))).mean())
    haze = float(np.median((smooth@EYE)[(star@EYE) <= 0]))
    return dict(mist=True, sun=q['sun'], stellar_diameter_deg=2*float(np.degrees(asin(1/m['star_distance_radii']))), star_over_haze=round(float((star@EYE).max())/max(haze, 1e-12), 1),
                heat_share_of_light=float(f"{planck(hot)/max(haze, 1e-12):.2g}"), paths=w*h*q['spp'], seed=q['seed'], sources=m['sources'], assumptions=m['assumptions'],
                eye_height_km=round(facts['height'](q['eye_bar'])/1000), cloud_top_bar=round(facts['one_bar'], 4), scale_height_km=round(facts['scale_height_km']), oxides=facts['oxides'], silicates=facts['silicates'],
                eye_above_cloud_km=round((facts['height'](q['eye_bar'])-facts['height'](facts['one_bar']))/1000), horizon_km=round(sqrt(2*m['radius_m']*max(0, facts['height'](q['eye_bar'])-facts['height'](facts['one_bar'])))/1000), light_lost_overhead=round(1-float(np.exp(-facts['tau_at'](q['eye_bar']))), 4))


def summary(q):
    c = q['camera']
    return f"{world(q['flight'])[1]} {q['lat']:g} {q['east']:g} | mineral haze, {q['eye_bar']*1000:g} millibar | star {q['sun']['el']}° az {q['sun']['az']}° | az/el/fov {c['az']}/{c['el']}/{c['hfov']}° | {q['spp']} light paths per pixel"


def notes(q, meta, report, repeat):
    return '\n'.join([f"# {q.get('title') or 'Mineral haze'}", '', report['summary'], '', '## Sources', '', *[f'- {x}' for x in meta['sources']],
                      '- Refractive indices of the minerals: library/minerals.json, with a source for each', '', '## Computed', '',
                      f"- The star is {meta['stellar_diameter_deg']:.1f}° wide and {meta['star_over_haze']:g} times as bright as the haze in this view",
                      f"- One scale height is {meta['scale_height_km']} km. The camera hangs {meta['eye_above_cloud_km']} km above the level where the view straight down fades, at {meta['cloud_top_bar']*1000:g} millibar. A level horizon would be {meta['horizon_km']:,} km away",
                      f"- Grains of the upper haze scatter {meta['oxides']['scattered'][5]:.2%} of the light they catch, grains of the layer below {meta['silicates']['scattered'][5]:.0%} (Mie theory)",
                      f"- The heat of the grains adds about {100*meta['heat_share_of_light']:.2g}% to the light of the haze",
                      f"- {meta['paths']:,} light paths with any number of scatterings, in {NW} wavelengths, around a round planet. Grain was filtered out of the scattered light with a guide that knows where crests and shadows lie, not out of the star", '',
                      '## Assumed', '', *[f'- {x}' for x in meta['assumptions']],
                      '- Brightness runs through one logarithmic curve for the whole picture. To an eye or a normal camera the star would burn out', '- No picture of this place exists', '', '## Again', '', f'`{repeat}`', ''])


def trace(m, direction, camera, width, height, spp, eye_bar, seed=84):
    lines, facts = state(m)
    lines.update(width=width, height=height, spp=spp, seed=seed, eye=facts['height'](eye_bar), deck=facts['height'](sqrt(np.prod(m['silicates']['from_bar']))), star=direction, star_k=m['star_k'], star_radius=asin(1/m['star_distance_radii']),
                 limb1=m['limb'][0], limb2=m['limb'][1], angles=aerosol.ANGLES, color=color(), waves=m['waves'], billows=m['billows'], sheet_m=m['sheet_m'], patchy=m['patchy'], wind_from=m['wind_from'], **camera)
    text = '\n'.join(k+' '+' '.join(f'{float(x):.9g}' for x in np.ravel(v)) for k, v in lines.items())
    raw = subprocess.run([str(build())], input=text.encode(), check=True, stdout=subprocess.PIPE).stdout
    pic = np.frombuffer(raw, 'f4').reshape(height, width, 11)
    facts['guide'] = pic[..., 9:]
    return pic[..., :3], pic[..., 3:6], pic[..., 6:9], facts


EYE = np.array([.2126, .7152, .0722])


def quiet(pic, var, guide, size=None):
    """Take the grain of counted light paths out of the scattered light.

    Around each pixel the light is fitted to a slope up and across the picture and to the guide of mist.cpp, which knows crests,
    shadows and the edge of the lower clouds without any noise. So relief survives, and only what nothing explains is smoothed.
    """
    from scipy.ndimage import gaussian_filter, median_filter
    h, w = pic.shape[:2]
    size = size or max(2., w/400)
    x = pic.astype(float)
    for c in range(3):  # Single paths that hit it lucky. What they bring above their neighbors is spread widely, not lost.
        x[..., c] = np.minimum(x[..., c], median_filter(x[..., c], 7)+2.5*np.sqrt(gaussian_filter(median_filter(var[..., c].astype(float), 5), 3)))
    lucky, ground = pic-x, guide[..., 1].astype(float)
    light = guide[..., 0]/max(1e-12, float(guide[..., 0].max()))
    row, col = np.mgrid[:h, :w]/size
    f = np.stack([light, np.sqrt(light), guide[..., 1].astype(float)], -1)

    def blur(a, s=size):
        return gaussian_filter(a, s)
    n = f.shape[-1]+2
    mean = [blur(f[..., i]) for i in range(n-2)]
    edge = [blur(row), blur(col)]
    parts = [*(f[..., i] for i in range(n-2)), row, col]
    mid = [*mean, *edge]
    gram, goal = np.zeros((h, w, n, n)), np.zeros((h, w, n, 3))
    flat = [blur(x[..., c]) for c in range(3)]
    for i in range(n):
        for j in range(i, n):
            gram[..., i, j] = gram[..., j, i] = blur(parts[i]*parts[j])-mid[i]*mid[j]
        for c in range(3):
            goal[..., i, c] = blur(parts[i]*x[..., c])-mid[i]*flat[c]
    gram += np.eye(n)*np.array([2e-5]*(n-2)+[2e-2]*2)
    fit = np.linalg.solve(gram, goal)
    off = np.stack([parts[i]-mid[i] for i in range(n)], -1)
    out = np.stack(flat, -1)+np.einsum('hwi,hwic->hwc', off, fit)
    # Over the horizon there are only flat sheets of haze. They vary upward, hardly sideways.
    air = 1-guide[..., 1].astype(float)
    wide = (1.5*size, 9*size)
    sky = np.stack([gaussian_filter(x[..., c]*air, wide) for c in range(3)], -1)/np.maximum(gaussian_filter(air, wide), 1e-6)[..., None]
    out = np.maximum(0, out*(1-air[..., None])+sky*air[..., None])
    for part in (ground, 1-ground):
        near = gaussian_filter(part, 8*size)
        out += part[..., None]*np.stack([gaussian_filter(lucky[..., c]*part, 8*size) for c in range(3)], -1)/np.maximum(near, 1e-3)[..., None]
    # Few wavelengths share a path, so color is grainier than brightness. It also changes slower across the picture.
    hue = [gaussian_filter(a, (3*size, 3*size, 0)[:a.ndim]) for a in (out, out@EYE)]
    return hue[0]/np.maximum(hue[1], 1e-30)[..., None]*(out@EYE)[..., None]


def develop(light, span=60., seed=84, glare=.006):
    """One curve for the whole picture, logarithmic like film of very long range, so the star and the haze both show.

    span is how much brighter than the foot of the curve the star is. Hue is kept.
    """
    from scipy.ndimage import gaussian_filter
    n = light.shape[1]
    for size, share in ((n/300, .5), (n/60, .3), (n/15, .2)):  # Glare of a clean lens.
        light = light+glare*share*gaussian_filter(light, (size, size, 0))
    full = np.percentile(light@EYE, 99.8)*1.3
    y = np.maximum(light@EYE, 1e-12)/full
    out = light/full/y[..., None]*(np.log1p(span*y)/np.log1p(span))[..., None]
    out = np.clip(out, 0, 1)
    out = np.where(out < .0031308, 12.92*out, 1.055*out**(1/2.4)-.055)
    out += np.random.default_rng(seed).normal(0, .0035, (*out.shape[:2], 1))
    return np.uint8(np.clip(255*out+.5, 0, 255))
