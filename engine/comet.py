"""Picture of a comet in the sky: dust that sunlight pushes out of the orbit, gas that the solar wind carries off.

Dust grains leave the nucleus at different times and move on their own orbits under gravity and the
pressure of light (Finson and Probstein 1968, doi 10.1086/149761). Where they are at the minute of the
picture gives the shape and curve of the tail. Nothing is painted.
"""
import numpy as np

from observations import comets

KM = 149597870.7
DAY = 86400.
SUNLIGHT_ON_DUST = np.array([1.10, 1.0, .84])  # Cometary dust is a little redder than the Sun.
ION = np.array([.16, .42, 1.0])     # CO+ bands from 400 to 460 nm and H2O+ in the red, as linear RGB.
CARBON = np.array([.12, 1.0, .52])  # C2 Swan bands around 516 nm with CN.
WIND = 400*DAY/KM  # Solar wind, au per day.


def fly(at, v, beta, days, steps=160):
    """Move grains by days under gravity less light pressure. Arrays of the same leading shape."""
    p, v = at.copy(), v.copy()
    mu = comets.MU*(1-beta)[..., None]
    # Steps shrink with the distance to the Sun, so grains near perihelion stay exact.
    h = (days/steps)[..., None]
    def pull(p):
        return -mu*p/np.linalg.norm(p, axis=-1, keepdims=True)**3
    for _ in range(steps):
        k1 = pull(p)
        k2 = pull(p+v*h/2)
        k3 = pull(p+v*h/2+k1*h*h/4)
        k4 = pull(p+v*h+k2*h*h/2)
        p = p+v*h+(k1+k2+k3)*h*h/6
        v = v+(k1+2*k2+2*k3+k4)*h/6
    return p, v


def wander(n, rng, octaves=5):
    """Smooth random curve with values around 0, for uneven activity."""
    out = np.zeros(n)
    x = np.linspace(0, 1, n)
    for k in range(octaves):
        m = 5*2**k+1
        out += np.interp(x*(m-1), np.arange(m), rng.normal(size=m))*.6**k
    return out


def grains(c, jd, rng, count):
    """Positions of dust in au from the nucleus, the size of their spread, and the light of each."""
    orbit, d = c['orbit'], c['dust']
    now, vnow = comets.kepler(orbit, jd)
    na, nb = 260, 56
    ages = d['days']*(np.linspace(0, 1, na)**2)
    low, high = d['beta']
    betas = low*(high/low)**np.linspace(0, 1, nb)
    start = [comets.kepler(orbit, jd-a) for a in ages]
    p0 = np.repeat(np.array([s[0] for s in start])[:, None], nb, 1)
    v0 = np.repeat(np.array([s[1] for s in start])[:, None], nb, 1)
    B, A = np.meshgrid(betas, ages)
    end, _ = fly(p0, v0, B, A)
    end = end-now
    r0 = np.linalg.norm(p0[:, 0], axis=-1)
    # Activity rises toward the Sun. A turning nucleus and its jets make it uneven.
    uneven = np.exp(d.get('bands', 0)*wander(4000, rng, 7))
    n = count
    # Half of the grains evenly in time for the tail, half evenly in the logarithm for the head.
    half = n//2
    young = 2e-3
    age = np.concatenate([d['days']*rng.random(half), young*(d['days']/young)**rng.random(n-half)])
    density = .5/d['days']+.5/(np.maximum(age, young)*np.log(d['days']/young))
    u = rng.random(n)
    beta = low*(high/low)**u
    a = np.sqrt(age/d['days'])*(na-1)
    b = u*(nb-1)
    i, j = np.minimum(a.astype(int), na-2), np.minimum(b.astype(int), nb-2)
    f, g = (a-i)[:, None], (b-j)[:, None]
    p = (end[i, j]*(1-f)+end[i+1, j]*f)*(1-g)+(end[i, j+1]*(1-f)+end[i+1, j+1]*f)*g
    r = np.interp(age, ages, r0)
    light = r**-d.get('activity', 4.)*uneven[np.minimum((age/d['days']*3999).astype(int), 3999)]/density
    # Cross section per step of ln(beta) for sizes falling as a^-3.5. The smallest grains scatter poorly.
    light *= beta**.5/(1+(beta/(.7*high))**4)
    # Gas drags small grains harder. The far end of the release window fades in.
    speed = d['speed_km_s']*np.sqrt(np.minimum(beta, 1.))*r**-.5*DAY/KM
    light *= np.clip((1-age/d['days'])*4, 0, 1)
    push = rng.normal(size=(n, 3))*.58
    p += push*(speed*age)[:, None]
    return p, speed*age, light, now, vnow


def striae(c, jd, rng, total, now):
    """Straight streaks: large grains that broke up later, whose pieces light then sorted by size (Sekanina and Farrell 1980)."""
    d, orbit = c['dust'], c['orbit']
    k, m = d.get('striae', 0), 60
    if not k:
        return np.zeros((0, 3)), np.zeros(0), np.zeros(0)
    age = np.sort(d['days']*(.3+.68*rng.random(k)))
    parent = .55+.25*rng.random(k)
    split = .35+.3*rng.random(k)  # Part of its life that the parent stayed whole.
    s = [comets.kepler(orbit, jd-a) for a in age]
    p, v = fly(np.array([q[0] for q in s]), np.array([q[1] for q in s]), parent, age*split)
    x = np.linspace(0, 1, m)[None].repeat(k, 0)
    beta = parent[:, None]*(.35+(1.6+1.0*rng.random(k)[:, None])*x)
    e, _ = fly(np.repeat(p[:, None], m, 1), np.repeat(v[:, None], m, 1), beta, np.repeat((age*(1-split))[:, None], m, 1))
    e = e-now
    each = max(1, total//(k*m))
    t = rng.random((k, m-1, each))[..., None]
    q = e[:, :-1, None]*(1-t)+e[:, 1:, None]*t
    shape = (np.sin(np.pi*x[:, :-1])**2*np.exp(.5*rng.normal(size=(k, 1))))[..., None]
    wide = (1.8e-4*age*np.exp(.6*rng.normal(size=k)))[:, None, None]
    q = q+rng.normal(size=q.shape)*wide[..., None]*.6
    strength = np.interp(age, [0, d['days']], [1., .25])[:, None, None]
    return q.reshape(-1, 3), np.broadcast_to(wide, q.shape[:3]).ravel(), (np.broadcast_to(shape*strength, q.shape[:3])/each).ravel()


def gas(c, s, rng, count):
    """The ion tail: thin rays that follow the solar wind, which seems to come a little from the side."""
    g = c['ion']
    away = s['position']/s['r']
    wind = away*WIND-s['velocity']
    wind /= np.linalg.norm(wind)
    side = np.cross(wind, s['velocity'])
    side /= np.linalg.norm(side)
    up = np.cross(side, wind)
    rays = g['rays']
    L = g['length_au']
    n = count//rays
    out, blur, light = [], [], []
    # Kinks and knots that all rays share, because the same gusts hit them.
    m = 600
    gust = np.stack([wander(m, rng, 3), wander(m, rng, 3)], 1)
    knots = np.exp(.45*wander(m, rng, 7))
    for k in range(rays):
        reach = L*np.exp(.35*rng.normal())
        x = reach*rng.random(n)**1.6  # Distance along the tail, au.
        t = np.minimum(x/L, 2.4)
        i = np.minimum(t*(m-1)/2.5, m-1).astype(int)
        lean = rng.normal(size=2)*.035
        curl = np.stack([wander(m, rng, 2), wander(m, rng, 2)], 1)
        # Rays start wide around the head and fold toward the axis.
        hug = (rng.normal(size=2)*.0016)*(1-np.exp(-x/.004))[:, None]*np.exp(-x/(.25*L))[:, None]
        smooth = lambda a: np.stack([np.interp(t*(m-1)/2.5, np.arange(m), a[:, q]) for q in (0, 1)], 1)
        off = hug+x[:, None]*lean+x[:, None]*(.010*smooth(gust)+.006*smooth(curl))
        # Most of the gas is spread out between the rays.
        w = np.where(rng.random(n) < .35, .00010+.004*x*(.4+rng.random()), .00025+.03*x)
        off = off+rng.normal(size=(n, 2))*w[:, None]
        q = np.exp(.5*rng.normal())*np.maximum(0, 1-x/reach)**1.5*knots[i]*np.exp(.5*np.interp(t*(m-1)/2.5, np.arange(m), wander(m, rng, 6)))
        out.append(wind*x[:, None]+side*off[:, :1]+up*off[:, 1:])
        blur.append(w)
        light.append(q)
    return np.concatenate(out), np.concatenate(blur), np.concatenate(light)


def coma(s, rng, count, reach=9e4):
    """Gas that streams out evenly and lives for about a day before sunlight breaks it."""
    reach = reach*s['r']**2/KM
    d = -np.log(rng.random(count))*reach*rng.random(count)
    v = rng.normal(size=(count, 3))
    return v/np.linalg.norm(v, axis=1)[:, None]*d[:, None], .02*reach+.5*d


class Frame:
    """Plane of the sensor. Collects points of light, each blurred a little to hide that there are finitely many."""
    def __init__(self, matrix, cam, w, h):
        from observations.sky import direction
        self.w, self.h = w, h
        self.F, self.R, self.U = direction(cam['az'], cam['el']), direction(cam['az']+90, 0), direction(cam['az'], cam['el']+90)
        self.m = np.array([self.F, self.R, self.U])@matrix
        self.px = 2*np.tan(np.radians(cam['hfov']/2))/w

    def draw(self, eye_to, spread, light, fine=.7):
        """eye_to: points in au from the eye, ICRF. light: value of each, summed per pixel. Returns h x w."""
        w, h = self.w, self.h
        q = eye_to@self.m.T
        front = q[:, 0] > 1e-9
        z = np.where(front, q[:, 0], 1.)
        x, y = q[:, 1]/z/self.px+w/2, h/2-q[:, 2]/z/self.px
        size = np.where(front, spread/np.linalg.norm(q, axis=1)/self.px, 0)*fine
        # Neighboring levels mix, so that no edge shows where the blur changes.
        mixed = np.random.default_rng(5).random(len(size))
        level = np.clip(np.floor(np.log2(np.maximum(size, .3))+mixed)+1, 0, 8).astype(int)
        out = np.zeros((h, w))
        for k in range(9):
            f = max(1, 2**k//2)
            pad = 4
            gw, gh = w//f+1+2*pad, h//f+1+2*pad
            u, v = x/f+pad-.5, y/f+pad-.5
            on = front & (level == k) & (u > 0) & (v > 0) & (u < gw-1.01) & (v < gh-1.01)
            if not on.any():
                continue
            i, j, l = u[on].astype(int), v[on].astype(int), light[on]
            a, b = u[on]-i, v[on]-j
            grid = np.zeros(gw*gh)
            for di, dj, share in ((0, 0, (1-a)*(1-b)), (1, 0, a*(1-b)), (0, 1, (1-a)*b), (1, 1, a*b)):
                grid += np.bincount((j+dj)*gw+i+di, l*share, gw*gh)
            grid = grid.reshape(gh, gw)
            for _ in range(0 if k == 0 else 2 if k == 1 else 4):
                for axis in (0, 1):
                    grid = .5*grid+.25*(np.roll(grid, 1, axis)+np.roll(grid, -1, axis))
            if f == 1:
                out += grid[pad:pad+h, pad:pad+w]
            else:
                yy, xx = (np.arange(h)+.5)/f+pad-.5, (np.arange(w)+.5)/f+pad-.5
                j, i = yy.astype(int), xx.astype(int)
                b, a = (yy-j)[:, None], (xx-i)[None]
                out += ((grid[j][:, i]*(1-a)+grid[j][:, i+1]*a)*(1-b)+(grid[j+1][:, i]*(1-a)+grid[j+1][:, i+1]*a)*b)/f**2
        return out


def paint(s, eye, jd, matrix, cam, w, h, unit, seed=1):
    """Light of a comet per pixel, height x width x RGB.

    s: from comets.where. eye: heliocentric au. matrix: ICRF to east, north, up.
    unit: value of a star of magnitude 0 spread over one steradian.
    """
    c, rng = s['comet'], np.random.default_rng(seed+int(c_id(s['comet'])))
    f = Frame(matrix, cam, w, h)
    here = s['delta']*s['direction']
    n = int(min(12e6, max(3e6, 6*w*h)))
    seen = jd-s['delta']/173.1446
    total = 10**(-.4*s['magnitude'])*unit
    dust_share, ion_share = c['dust']['share'], c['ion']['share']
    out = np.zeros((h, w, 3))
    # Dust. The head within 200 000 km has the measured total magnitude, the tail follows from it.
    p, blur, light, now, _ = grains(c, seen, rng, n)
    def lit(p):
        at = p+now
        r = np.linalg.norm(at, axis=1)
        to = at-eye
        d = np.linalg.norm(to, axis=1)
        angle = np.arccos(np.clip((to*at).sum(1)/r/d, -1, 1))
        return (comets.phase(angle) if c['brightness'].get('forward', True) else .3+.7*comets.phase(angle)/comets.phase(np.radians(s['phase_deg'])))/r**2/d**2
    value = light*lit(p)
    head = value[np.linalg.norm(p, axis=1) < 2e5/KM].sum()
    q, wide, extra = striae(c, seen, rng, n//2, now)
    if len(q):
        # Striae hold a set part of the light of the tail.
        tail = value.sum()-head
        extra = extra*lit(q)
        extra *= c['dust'].get('striae_share', .3)*tail/extra.sum()
        p, blur, value = np.concatenate([p, q]), np.concatenate([blur, wide*.5]), np.concatenate([value, extra])
    out += f.draw(p+here, blur, value*total*dust_share/head)[..., None]*SUNLIGHT_ON_DUST
    p, blur, light = gas(c, s, rng, n//2)
    out += f.draw(p+here, blur, light*total*ion_share/light.sum())[..., None]*ION
    p, blur = coma(s, rng, n//6)
    out += f.draw(p+here, blur, np.full(len(p), total*(1-dust_share-ion_share)/len(p)))[..., None]*CARBON
    # Pixels at the edge of a flat sensor cover less sky.
    y, x = np.mgrid[:h, :w]
    c3 = (1+((x+.5-w/2)*f.px)**2+((y+.5-h/2)*f.px)**2)**-1.5
    return (out/(f.px**2*c3)[..., None]).astype('f')


def c_id(c):
    return sum(ord(x)*(i+1) for i, x in enumerate(c['title']))
