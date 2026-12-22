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
import re
import struct

import numpy as np

from observations.remote import Remote

BASE = 'https://asc-isisdata.s3.us-west-2.amazonaws.com/usgs_data/'
SPK = BASE+'base/kernels/spk/'
PLANETS = SPK+'de430.bsp'
SYSTEMS = {4: [SPK+'mar097.bsp'], 5: [SPK+'jup310.bsp'], 6: [SPK+'sat425.bsp', SPK+'sat393.bsp'],
           7: [SPK+'ura111.bsp', SPK+'ura115.bsp', SPK+'ura112.bsp'], 8: [SPK+'nep081.bsp', SPK+'nep086.bsp']}
CONSTANTS = BASE+'base/kernels/pck/pck00009.tpc'
MOON = BASE+'base/kernels/pck/moon_pa_de418_1950-2050.bpc'
# IAU values newer than the 2006 set in the kernel above (WGCCRE 2009 and 2015, Archinal et al.
# 2011 and 2018, doi 10.1007/s10569-017-9805-5) where JPL Horizons already uses them. Each is
# verified by a stored Horizons reply or, for Phobos, by its tidal lock to Mars.
NEWER_IAU = dict(
    BODY10_RADII=[695700.]*3, BODY401_RADII=[13.0, 11.4, 9.1], BODY516_RADII=[30., 20., 17.],
    BODY502_RADII=[1562.6, 1560.3, 1559.5], BODY503_RADII=[2631.2]*3, BODY504_RADII=[2410.3]*3,
    BODY599_PM=[284.95, 870.536, 0.], BODY602_PM=[6.32, 262.7318996, 0.],
    BODY899_PM=[249.978, 541.1397757, 0.],
    # The north pole of Pluto changed sides in 2009. Its maps from New Horizons use the new one.
    BODY999_POLE_RA=[132.993], BODY999_POLE_DEC=[-6.163], BODY999_PM=[302.695, 56.3625225], BODY999_RADII=[1188.3]*3,
    BODY901_POLE_RA=[132.993], BODY901_POLE_DEC=[-6.163], BODY901_PM=[122.695, 56.3625225], BODY901_RADII=[606.]*3,
    BODY401_POLE_RA=[317.67071657, -.10844326], BODY401_POLE_DEC=[52.88627266, -.06134706],
    BODY401_PM=[35.18774440, 1128.84475928, 12.72192797/36525**2],
    BODY401_NUT_PREC_RA=[-1.78428399, .02212824, -.01028251, -.00475595],
    BODY401_NUT_PREC_DEC=[-1.07516537, .00668626, -.00648740, .00281576],
    BODY401_NUT_PREC_PM=[1.42421769, -.02273783, .00410711, .00631964, 1.143],
    BODY401_ANGLES=[[190.72646643, 15917.10818695, 0.], [21.46892470, 31834.27934054, 0.],
                    [332.86082793, 19139.89694742, 0.], [394.93256437, 38280.79631835, 0.],
                    [189.63271560, 41215158.18420050, 12.71192322]])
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
        self.text = Remote(CONSTANTS, online)
        self.pck = constants(self.text.read(0, self.text.size).decode('latin1'))
        self.pck.update(NEWER_IAU)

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

    def pluto(self, body, et):
        """No satellite kernel for this system is public here. Use its mutual tidal lock.

        Charon stays above one meridian of Pluto on a circular orbit of 19,596 km radius
        (Brozovic et al. 2015, doi 10.1016/j.icarus.2014.03.015), with 0.1085 of the mass. The
        meridian, 1.5 degrees east, is fitted to one JPL Horizons reply for 2025. Expect
        errors up to about 1.5 degrees at other dates.
        """
        share = -.1085 if body == 999 else .8915
        at = lambda t: self.frame(999, t).T@[19596.*share*cos(.02611), 19596.*share*sin(.02611), 0.]
        p, v = self.state(9, et)
        return p+at(et), v+(at(et+60)-at(et-60))/120

    def frame(self, body, et):
        """Rotation from ICRF to the body-fixed, planetocentric, east-positive frame."""
        if body == 301 and -1.57e9 < et < 1.57e9:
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
            # Earth turns with civil time. The IAU expression is tuned to the clock offset of 2000.
            d -= (clock_offset(datetime(2000, 1, 1, 12)+timedelta(seconds=et))-63.83)/86400
        if f'BODY{body}_PM' not in c:
            raise ValueError(f'No rotation model for body {body}')
        own = c.get(f'BODY{body}_ANGLES')
        pairs = np.reshape(own or c.get(f'BODY{body//100}_NUT_PREC_ANGLES', []), (-1, 3 if own else 2))
        angles = np.radians(pairs@[1, t, t*t][:pairs.shape[1]])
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
        return [k.file.provenance() for k in self.kernels.values()]+[self.text.provenance()]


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
    pos, enu = site(axes, lat, east, height_m/1000)
    center, velocity = e.state(body, et)
    m = e.frame(body, et)
    spin = (e.frame(body, et+30)-e.frame(body, et-30))/60
    out = view(e, center+m.T@pos, velocity+spin.T@pos, target, et)
    x, y, z = enu@(m@out.pop('direction'))
    out.update(az=degrees(atan2(x, y)) % 360, el=degrees(asin(max(-1., min(1., z)))),
               observer_axes_km=axes, **record(e, body, target, utc))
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
