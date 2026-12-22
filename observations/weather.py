"""Weather of any hour since 1940 at one point, from the ERA5 reanalysis.

The public ARCO-ERA5 archive keeps one compressed global grid per variable and hour. Only the
compressed block that holds the site is downloaded, about 100 kB per variable.
"""
from datetime import datetime, timedelta, timezone
import json
import struct

import numpy as np

from observations.remote import Offline, Remote

ROOT = 'https://storage.googleapis.com/gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3/'
CREDIT = 'ERA5 hourly reanalysis, Hersbach et al. 2020, Copernicus Climate Change Service, via ARCO-ERA5 (Google)'
START = datetime(1900, 1, 1, tzinfo=timezone.utc)
ROWS, COLS = 721, 1440  # A quarter of a degree, 90 north to 90 south, 0 to 360 east.
FIELDS = dict(
    cloud_low='low_cloud_cover', cloud_mid='medium_cloud_cover', cloud_high='high_cloud_cover',
    cloud_base='cloud_base_height', cloud_water='total_column_cloud_liquid_water',
    wind_u='10m_u_component_of_wind', wind_v='10m_v_component_of_wind',
    temperature='2m_temperature', dewpoint='2m_dewpoint_temperature', pressure='surface_pressure',
    ozone='total_column_ozone', snow_depth='snow_depth', snow_density='snow_density',
    ground='geopotential_at_surface', rain_rate='mean_total_precipitation_rate', cape='convective_available_potential_energy',
    tall_type='type_of_high_vegetation', low_type='type_of_low_vegetation',
    tall_leaf='leaf_area_index_high_vegetation', low_leaf='leaf_area_index_low_vegetation')


def lz4(raw, size):
    """Expand one LZ4 block."""
    out = bytearray()
    at, end = 0, len(raw)
    while at < end:
        token = raw[at]
        at += 1
        n = token >> 4
        if n == 15:
            while True:
                n += raw[at]
                at += 1
                if raw[at-1] != 255:
                    break
        out += raw[at:at+n]
        at += n
        if at >= end:
            break
        back = raw[at]+256*raw[at+1]
        at += 2
        n = token & 15
        if n == 15:
            while True:
                n += raw[at]
                at += 1
                if raw[at-1] != 255:
                    break
        n += 4
        if not 0 < back <= len(out):
            raise ValueError('Damaged weather block')
        start = len(out)-back
        if back >= n:
            out += out[start:start+n]
        else:
            out += (out[start:]*(n//back+1))[:n]
    if len(out) != size:
        raise ValueError('Damaged weather block')
    return bytes(out)


def blosc_bytes(f, offset, count):
    """Part of the expanded content of a Blosc 1 file with byte shuffle and LZ4."""
    head = f.read(0, 16)
    flags, size = head[2], head[3]
    total, block, _ = struct.unpack('<III', head[4:])
    if flags & 2:  # Stored without compression.
        return f.read(16+offset, count)
    if flags >> 5 != 1 or flags & 4:
        raise ValueError('Unexpected compression in the weather archive')
    out = b''
    for k in range(offset//block, (offset+count-1)//block+1):
        n = min(block, total-k*block)
        at = struct.unpack('<I', f.read(16+4*k, 4))[0]
        parts = 1 if flags & 16 or n < block else size
        data = b''
        for _ in range(parts):
            length = struct.unpack('<I', f.read(at, 4))[0]
            raw = f.read(at+4, length)
            data += raw if length == n//parts else lz4(raw, n//parts)
            at += 4+length
        if flags & 1:
            whole = n//size*size
            data = np.frombuffer(data[:whole], 'u1').reshape(size, -1).T.tobytes()+data[whole:]
        out += data
    return out[offset % block:][:count]


def value(name, hour, lat, east, online=False):
    """One variable, bilinear between the four grid points around the site."""
    f = Remote(f'{ROOT}{name}/{hour}.0.0', online)
    y, x = (90-lat)*4, (east % 360)*4
    j, i = min(int(y), ROWS-2), int(x)
    total, weight = 0., 0.
    for a, wy in ((j, 1-y+j), (j+1, y-j)):
        row = np.frombuffer(blosc_bytes(f, a*COLS*4, COLS*4), '<f4')
        for b, wx in ((i, 1-x+i), (i+1, x-i)):
            v = float(row[b % COLS])
            if name.startswith('type_of'):
                # Classes can not be averaged. Take the nearest point.
                v, w = v, float(wx*wy >= .25 and wx >= .5 and wy >= .5)
            else:
                w = wx*wy
            if np.isfinite(v):
                total, weight = total+v*w, weight+w
    return total/weight if weight > .01 else None


def at(lat, east, utc, online=False):
    """Weather at the nearest full hour, in plain units, with its source."""
    from concurrent.futures import ThreadPoolExecutor
    t = datetime.strptime(utc, '%Y-%m-%dT%H:%MZ').replace(tzinfo=timezone.utc)
    hour = round((t-START).total_seconds()/3600)
    if t.year < 1940:
        raise ValueError('Hourly weather starts in 1940')
    with ThreadPoolExecutor(8) as pool:
        got = dict(zip(FIELDS, pool.map(lambda n: value(n, hour, lat, east, online), FIELDS.values())))
    if got['temperature'] is None:
        raise ValueError('No weather for this hour yet. The archive runs about a week behind')
    c = got['temperature']-273.15
    dew = (got['dewpoint'] or got['temperature'])-273.15
    # Magnus formula for water vapor pressure.
    humidity = float(np.exp(17.625*dew/(243.04+dew)-17.625*c/(243.04+c)))
    u, v = got['wind_u'], got['wind_v']

    def share(k):
        return round(min(1., max(0., got[k] or 0.)), 3)
    depth = (got['snow_depth'] or 0)*1000/max(50., got['snow_density'] or 300.)
    return dict(
        cloud_low=share('cloud_low'), cloud_mid=share('cloud_mid'), cloud_high=share('cloud_high'),
        cloud_base_m=got['cloud_base'] and round(got['cloud_base']), model_ground_m=round((got['ground'] or 0)/9.80665), cloud_water_kg_m2=round(got['cloud_water'] or 0, 4),
        wind_m_s=round(float(np.hypot(u, v)), 2), wind_from=round(float(np.degrees(np.arctan2(-u, -v)) % 360), 1),
        temperature_c=round(c, 1), humidity=round(min(1., humidity), 3), pressure_hpa=round((got['pressure'] or 101325)/100, 1),
        ozone_du=round((got['ozone'] or .00642)/2.1415e-5), snow_depth_m=round(depth, 3),
        rain_mm_h=round(max(0., (got['rain_rate'] or 0)*3600), 2),
        cape_j_kg=round(got['cape'] or 0), tall_type=int(got['tall_type'] or 0), low_type=int(got['low_type'] or 0),
        tall_leaf_area=round(got['tall_leaf'] or 0, 2), low_leaf_area=round(got['low_leaf'] or 0, 2),
        source=dict(hour=(START+timedelta(hours=hour)).strftime('%Y-%m-%dT%H:%MZ'),
                    grid='0.25 degrees, about 28 km', credit=CREDIT, url=ROOT))


if __name__ == '__main__':
    import sys
    print(json.dumps(at(float(sys.argv[1]), float(sys.argv[2]), sys.argv[3], True), indent=1))
