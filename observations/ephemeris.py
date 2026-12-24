"""Independent sky geometry from public SPICE kernels, without JPL Horizons.

Reads the few Chebyshev records that one place and minute need out of the kernels that
the USGS Astrogeology ISIS archive serves. The result has the same fields as a Horizons
observer table, so every renderer accepts either. tests/test_ephemeris.py compares the
two on the Horizons replies stored in data/horizons.
"""
from datetime import datetime, timedelta
from functools import lru_cache
import hashlib
import json
from math import acos, asin, atan2, cos, degrees, floor, pi, radians, sin, sqrt
from pathlib import Path
import re
import struct

import numpy as np

from observations import orbits, shape
from observations.remote import Remote

ROOT = Path(__file__).resolve().parents[1]

BASE = 'https://asc-isisdata.s3.us-west-2.amazonaws.com/usgs_data/'
SPK = BASE+'base/kernels/spk/'
PLANETS = SPK+'de430.bsp'
SYSTEMS = {4: [SPK+'mar097.bsp'], 5: [SPK+'jup310.bsp'], 6: [SPK+'sat425.bsp', SPK+'sat393.bsp'],
           7: [SPK+'ura111.bsp', SPK+'ura115.bsp', SPK+'ura112.bsp'], 8: [SPK+'nep081.bsp', SPK+'nep086.bsp']}
# The current IAU set (2015 report, doi 10.1007/s10569-017-9805-5) as NAIF publishes it. Shipped,
# because the USGS archive still serves the set of 2006, which has other prime meridians.
CONSTANTS = ROOT/'data/kernels/pck00011.tpc'
MOON = BASE+'base/kernels/pck/moon_pa_de418_1950-2050.bpc'
C = 299792.458
AU = 149597870.7
# Leap seconds: TAI-UTC from each date on. Prolonged unchanged after the last entry.
LEAPS = [(1972, 1, 10), (1972, 7, 11), (1973, 1, 12), (1974, 1, 13), (1975, 1, 14), (1976, 1, 15),
         (1977, 1, 16), (1978, 1, 17), (1979, 1, 18), (1980, 1, 19), (1981, 7, 20), (1982, 7, 21),
         (1983, 7, 22), (1985, 7, 23), (1988, 1, 24), (1990, 1, 25), (1991, 1, 26), (1992, 7, 27),
         (1993, 7, 28), (1994, 7, 29), (1996, 1, 30), (1997, 7, 31), (1999, 1, 32), (2006, 1, 33),
         (2009, 1, 34), (2012, 7, 35), (2015, 7, 36), (2017, 1, 37)]
# TT-UT before atomic civil time, in seconds. Good to about one second.
DELTA_T = [(1900, -2.7), (1910, 10.5), (1920, 21.2), (1930, 24.0), (1940, 24.3), (1950, 29.1),
           (1960, 33.2), (1965, 35.7), (1970, 40.2), (1972, 42.2)]


def clock_offset(dt):
    """Terrestrial Time minus civil time in seconds."""
    if dt >= datetime(1972, 1, 1):
        return 32.184+[n for y, m, n in LEAPS if dt >= datetime(y, m, 1)][-1]
    return float(np.interp(dt.year+dt.timetuple().tm_yday/365.25, *zip(*DELTA_T)))


def seconds(utc):
    """TDB seconds past J2000 for a UTC timestamp."""
    dt = datetime.strptime(utc, '%Y-%m-%dT%H:%MZ')
    if not 1900 <= dt.year < 2100:
        raise ValueError('The kernels cover 1900 through 2099')
    tt = (dt-datetime(2000, 1, 1, 12)).total_seconds()+clock_offset(dt)
    return tt+.001657*sin(6.239996+1.99096871e-7*tt)


class Kernel:
    """Chebyshev segments (SPK types 2 and 3, binary PCK type 2) in one remote DAF file."""
    def __init__(self, url, online):
        self.file = Remote(url, online)
        head = self.file.read(0, 1024)
        if head[:4] != b'DAF/' or head[88:96] not in (b'LTL-IEEE', b'BIG-IEEE'):
            raise ValueError('Unsupported kernel '+url)
        self.end = '<' if head[88:96] == b'LTL-IEEE' else '>'
        nd, ni = struct.unpack(self.end+'2i', head[8:16])
        self.segments = []
        record = struct.unpack(self.end+'i', head[76:80])[0]
        size = 8*(nd+(ni+1)//2)
        while record:
            raw = self.file.read(1024*(record-1), 1024)
            record, _, count = map(int, struct.unpack(self.end+'3d', raw[:24]))
            for i in range(count):
                s = raw[24+i*size:]
                start, stop = struct.unpack(self.end+'2d', s[:16])
                ints = struct.unpack(f'{self.end}{ni}i', s[8*nd:8*nd+4*ni])
                # SPK has target, center, frame, type. PCK has frame, reference, type.
                target, center, kind = (ints[0], ints[1], ints[3]) if ni == 6 else (ints[0], None, ints[2])
                self.segments.append((target, center, kind, start, stop, ints[-2], ints[-1]))

    def doubles(self, word, count):
        return np.frombuffer(self.file.read(8*(word-1), 8*count), self.end+'f8')

    def find(self, target, et):
        for s in reversed(self.segments):
            if s[0] == target and s[3] <= et <= s[4]:
                return s

    def evaluate(self, segment, et):
        _, _, kind, _, _, first, last = segment
        if kind not in (2, 3):
            raise ValueError(f'Unsupported segment type {kind} in {self.file.url}')
        start, step, size, count = self.doubles(last-3, 4)
        size = int(size)
        i = min(int((et-start)//step), int(count)-1)
        r = self.doubles(first+i*size, size)
        c = r[2:].reshape(3 if kind == 2 else 6, -1)[:3]
        x = (et-r[0])/r[1]
        poly = np.polynomial.chebyshev
        return poly.chebval(x, c.T), poly.chebval(x, poly.chebder(c.T))/r[1]


def rotate(axis, angle):
    """Coordinate-frame rotation about axis 0, 1 or 2."""
    c, s = cos(angle), sin(angle)
    j, k = (axis+1) % 3, (axis+2) % 3
    m = np.eye(3)
    m[j, j] = m[k, k] = c
    m[j, k], m[k, j] = s, -s
    return m


def constants(text):
    out = {}
    for block in re.findall(r'\\begindata(.*?)(?:\\begintext|\Z)', text, re.S):
        for name, value in re.findall(r'(\w+)\s*=\s*(\([^)]*\)|\S+)', block):
            try:
                out[name] = [float(v.replace('D', 'E').replace('d', 'e')) for v in value.strip('()').replace(',', ' ').split()]
            except ValueError:
                pass
    return out


class Ephemeris:
    def __init__(self, online=False):
        self.online = online
        self.kernels = {}
        self.pck = {**constants(CONSTANTS.read_text('latin1')), **orbits.constants()}

    def kernel(self, url):
        if url not in self.kernels:
            self.kernels[url] = Kernel(url, self.online)
        return self.kernels[url]

    def radii(self, body):
        try:
            return self.pck[f'BODY{body}_RADII']
        except KeyError:
            raise ValueError(f'No size and shape for body {body} in the planetary constants') from None

    def state(self, body, et):
        """Geometric position (km) and velocity (km/s) from the solar system barycenter."""
        if body in orbits.small():
            return self.minor(orbits.small()[body], et)
        p = v = np.zeros(3)
        node = body
        if body in (901, 999):
            return self.pluto(body, et)
        while node != 0:
            urls = [PLANETS] if node < 100 or node in (199, 299, 301, 399) else SYSTEMS.get(node//100, [])
            for url in urls:
                k = self.kernel(url)
                s = k.find(node, et)
                if s:
                    break
            else:
                raise ValueError(f'No public kernel is registered for body {node} at this date. JPL Horizons may have it')
            a, b = k.evaluate(s, et)
            p, v, node = p+a, v+b, s[1]
        return p, v

    def until(self, *bodies):
        """Last day for which the orbits of these bodies are known, as a timestamp."""
        own = [orbits.small()[b]['orbit'] for b in bodies if b in orbits.small()]
        return min([o['known'][1] if 'known' in o else o['to'] for o in own]+['2099-12-31'])+'T00:00Z'

    def minor(self, d, et):
        """Asteroids and comets from their shipped table, their moons from the partner and a small orbit."""
        o = d['orbit']
        if 'around' not in o:
            return orbits.state(d, et)
        if 'elements' in o:
            p, v = self.state(o['around'], et)
            pole = self.frame(o['around'], et)[2]
            at = lambda t: orbits.moon(o['elements'], t, pole)
            return p+at(et), v+(at(et+60)-at(et-60))/120
        # The prime meridian of a locked moon faces the body it circles.
        at = lambda t: self.frame(d['id'], t).T@[-o['distance_km'], 0., 0.]
        p, v = self.state(o['around'], et)
        return p+at(et), v+(at(et+60)-at(et-60))/120

    def pluto(self, body, et):
        """No satellite kernel for this system is public here. Use its mutual tidal lock.

        Charon stays above one meridian of Pluto on a circular orbit of 19,596 km radius
        (Brozovic et al. 2015, doi 10.1016/j.icarus.2014.03.015), with 0.1085 of the mass. The
        meridian, 1.5 degrees east, is fitted to one JPL Horizons reply for 2025. Live replies
        between 1995 and 2044 agree within 0.09 degrees.
        """
        share = -.1085 if body == 999 else .8915
        at = lambda t: self.frame(999, t).T@[19596.*share*cos(.02611), 19596.*share*sin(.02611), 0.]
        p, v = self.state(9, et)
        return p+at(et), v+(at(et+60)-at(et-60))/120

    def frame(self, body, et, precise=True):
        """Rotation from ICRF to the body-fixed, planetocentric, east-positive frame."""
        if precise and body == 301 and -1.57e9 < et < 1.57e9:
            k = self.kernel(MOON)
            phi, theta, psi = k.evaluate(k.segments[0], et)[0]
            pa = rotate(2, psi)@rotate(0, theta)@rotate(2, phi)
            a = np.radians(np.array([68., 78.62, .27])/3600)
            # Principal axes to mean Earth/polar axis, constants of the DE418 lunar frame kernel.
            return (rotate(2, a[0])@rotate(1, a[1])@rotate(0, a[2])).T@pa
        d = et/86400
        t = d/36525
        c = self.pck
        if body == 399:
            # Earth turns with civil time, and the IAU expression drifts by 0.1 degrees. Use mean
            # sidereal time (IAU 1982 rate) on the precessing equator. Leaves out nutation, 0.005 degrees.
            u = d-clock_offset(datetime(2000, 1, 1, 12)+timedelta(seconds=et))/86400
            node = .6406161*t
            return rotate(2, radians(190.46061837+360.98564736629*u-node))@rotate(0, radians(.5567530*t))@rotate(2, radians(90-node))
        if f'BODY{body}_PM' not in c:
            raise ValueError(f'No rotation model for body {body}')
        system = body if body < 100 else body//100
        terms = int(c.get(f'BODY{system}_MAX_PHASE_DEGREE', [1])[0])+1
        angles = np.radians(np.reshape(c.get(f'BODY{system}_NUT_PREC_ANGLES', []), (-1, terms))@[1, t, t*t][:terms])
        def value(key, x, wave):
            a = sum(k*x**i for i, k in enumerate(c[f'BODY{body}_{key}']))
            n = c.get(f'BODY{body}_NUT_PREC_{key.split("_")[-1]}', [])
            return radians(a+sum(k*wave(q) for k, q in zip(n, angles)))
        ra, dec, w = value('POLE_RA', t, np.sin), value('POLE_DEC', t, np.cos), value('PM', d, np.sin)
        return rotate(2, w)@rotate(0, pi/2-dec)@rotate(2, pi/2+ra)

    def apparent(self, observer, velocity, target, et):
        """Light-time corrected vector, and its direction with stellar aberration."""
        lag = 0.
        for _ in range(6):
            p = self.state(target, et-lag)[0]-observer
            lag = np.linalg.norm(p)/C
        u = p/np.linalg.norm(p)
        w = velocity/C
        side = w-u*(u@w)
        s = np.linalg.norm(side)
        if s > 1e-12:
            q = asin(min(1., s))
            u = u*cos(q)+side/s*sin(q)
        return p, u, lag

    def sources(self):
        return [k.file.provenance() for k in self.kernels.values()]+[dict(url='https://naif.jpl.nasa.gov/pub/naif/generic_kernels/pck/pck00011.tpc',
                       sha256=hashlib.sha256(CONSTANTS.read_bytes()).hexdigest())]


@lru_cache(2)
def shared(online):
    return Ephemeris(online)


def site(axes, lat, east, height_km):
    """Planetodetic coordinates on a spheroid with the mean equatorial radius given by the
    long axis, as JPL Horizons defines them. Returns position and the local east-north-up rows."""
    a, _, c = axes
    p, q = radians(lat), radians(east)
    up = np.array([cos(p)*cos(q), cos(p)*sin(q), sin(p)])
    n = a*a/sqrt((a*cos(p))**2+(c*sin(p))**2)
    pos = np.array([n, n, n*(c/a)**2])*up+height_km*up
    right = np.array([-sin(q), cos(q), 0.])
    return pos, np.array([right, np.cross(up, right), up])


def stand(body, axes, lat, east, height_km=0., online=False):
    """Like site, but on the real surface and against real gravity where a small body has a shape model."""
    d = orbits.small().get(body, {})
    if 'shape' not in d:
        return site(axes, lat, east, height_km)
    pos, enu = shape.stand(d, lat, east, online)
    return pos+enu[2]*height_km, enu


def reference(body, axes):
    """Axes that the rest of the toolkit uses for latitude and curvature."""
    return [float(np.mean(axes))]*3 if 'shape' in orbits.small().get(body, {}) else axes


def geodetic(axes, v):
    """Planetodetic subpoint (degrees east, north) of a body-fixed direction."""
    a, _, c = axes
    r = v/np.linalg.norm(v)
    return degrees(atan2(r[1], r[0])) % 360, degrees(atan2(r[2]*(a/c)**2, sqrt(r[0]**2+r[1]**2)))


def west_positive(body):
    """IAU sign of planetographic longitude, as Horizons prints it."""
    return not (body in (10, 299, 301, 399, 799, 801, 901, 999) or 701 <= body <= 727 or body > 1000)


def view(e, observer, velocity, target, et, center=None):
    """Appearance of a target from an inertial observer state. Angles in degrees."""
    p, u, lag = e.apparent(observer, velocity, target, et)
    axes = e.radii(target)
    distance = float(np.linalg.norm(p))
    out = dict(axes_km=axes, direction=u, distance_km=distance, au=distance/AU,
               diameter=degrees(2*asin(min(1., axes[0]/distance))))
    if target == 10:
        return out
    body, vel = e.state(target, et-lag)
    s, seen, _ = e.apparent(body, vel, 10, et-lag)
    toward = -p/distance
    m = e.frame(target, et-lag)
    sub, sun = geodetic(axes, m@toward), geodetic(axes, m@(s/np.linalg.norm(s)))
    north = np.array([0., 0., 1.])
    d = p/distance
    east = np.cross(north, d)
    east /= np.linalg.norm(east)
    north = np.cross(d, east)
    angle = lambda v: degrees(atan2(v@east, v@north)) % 360
    phase = degrees(acos(np.clip(toward@s/np.linalg.norm(s), -1, 1)))
    out.update(phase=phase, lit=(1+cos(radians(phase)))/2, sub_east=sub[0], sub_lat=sub[1],
               sun_east=sun[0], sun_lat=sun[1], pole_pa=angle(m[2]), solar_pa=angle(s))
    out['sub_lon'] = -sub[0] % 360 if west_positive(target) else sub[0]
    return out


def table(body, target, lat, east, height_m, utc, online=False):
    """Drop-in replacement for one Horizons topocentric observer table."""
    e = shared(online)
    et = seconds(utc)
    axes = e.radii(body)
    pos, enu = stand(body, axes, lat, east, height_m/1000, online)
    center, velocity = e.state(body, et)
    m = e.frame(body, et)
    spin = (e.frame(body, et+30)-e.frame(body, et-30))/60
    out = view(e, center+m.T@pos, velocity+spin.T@pos, target, et)
    x, y, z = enu@(m@out.pop('direction'))
    out.update(az=degrees(atan2(x, y)) % 360, el=degrees(asin(max(-1., min(1., z)))),
               observer_axes_km=reference(body, axes), **record(e, body, target, utc))
    return out


NAMES = {10: 'Sun', 199: 'Mercury', 299: 'Venus', 301: 'Moon', 399: 'Earth', 401: 'Phobos', 402: 'Deimos',
         499: 'Mars', 501: 'Io', 502: 'Europa', 503: 'Ganymede', 504: 'Callisto', 599: 'Jupiter', 601: 'Mimas',
         602: 'Enceladus', 603: 'Tethys', 604: 'Dione', 605: 'Rhea', 606: 'Titan', 607: 'Hyperion',
         608: 'Iapetus', 699: 'Saturn', 701: 'Ariel', 702: 'Umbriel', 703: 'Titania', 704: 'Oberon',
         705: 'Miranda', 799: 'Uranus', 801: 'Triton', 899: 'Neptune', 901: 'Charon', 999: 'Pluto'}


def flyby(target, center, utc, online=False):
    """Appearance of a body from the center of another, with the fields of engine.flyby.decode."""
    if center < 0:
        raise ValueError('Spacecraft trajectories need JPL Horizons')
    e = shared(online)
    et = seconds(utc)
    position, velocity = e.state(center, et)
    out = view(e, position, velocity, target, et)
    return dict(target=NAMES.get(target, str(target)), observer=NAMES.get(center, str(center)),
                axes_km=out['axes_km'], distance_km=out['distance_km'], diameter_error_deg=0.,
                observer_east_lat=[out['sub_east'], out['sub_lat']], sun_east_lat=[out['sun_east'], out['sun_lat']],
                phase_deg=out['phase'], phase_error_deg=0., native_longitude='East', reported_diameter_deg=out['diameter'],
                table=None, **record(e, center, target, utc))


def record(e, body, target, utc):
    sources = e.sources()
    return dict(source='SPICE kernels', url=PLANETS, kernels=sources,
                sha256=hashlib.sha256(json.dumps([sources, body, target, utc], sort_keys=True).encode()).hexdigest())
