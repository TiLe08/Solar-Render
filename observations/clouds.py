"""Real clouds for Earth seen from space, from NOAA's hourly mosaic of all geostationary satellites.

Each place takes its light from the hours when the Sun stood high there, so one map holds the
clouds of one day everywhere. Four days, one for each season, ship with the toolkit. For any
other day since August 2021 the map is made on demand with `--online`. That needs h5py.
Future and older days get the shipped day of the same season, and the evidence says so.

    python -m observations.clouds 2025-04-13
"""
from concurrent.futures import ThreadPoolExecutor
from datetime import date, datetime, timedelta, timezone
import importlib.util
import io
from pathlib import Path
import re
import sys
import urllib.parse
import urllib.request

import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
FOLDER = ROOT/'data/clouds'
CACHE = ROOT/'.build/clouds'
BUCKET = 'https://noaa-gmgsi-pds.s3.amazonaws.com'
CREDIT = 'NOAA GMGSI, visible and infrared mosaic of GOES, Himawari and Meteosat'
SIZE = 3072, 1536


def _read(kind, hour):
    """One mosaic as a 2500 by 1500 Mercator array between 72.7 degrees south and north, or None."""
    import h5py
    prefix = f'GMGSI_{kind}/{hour:%Y/%m/%d/%H}/'
    with urllib.request.urlopen(f'{BUCKET}/?list-type=2&prefix={urllib.parse.quote(prefix)}', timeout=60) as f:
        keys = [k for k in re.findall('<Key>([^<]+)', f.read().decode()) if '.nc' in k or '_nc.' in k]
    if not keys:
        return None
    with urllib.request.urlopen(f'{BUCKET}/{urllib.parse.quote(keys[0])}', timeout=120) as f:
        raw = f.read()
    with h5py.File(io.BytesIO(raw)) as f:
        a = np.asarray(f['data'][0], 'f4')
    a = np.nan_to_num(np.where(a < 0, 0, a))
    return a


def _high(hour, lat, lon):
    """Sine of the height of the Sun, good to a degree."""
    n = (hour-datetime(hour.year, 1, 1, tzinfo=timezone.utc)).total_seconds()/86400
    tilt = np.radians(-23.44*np.cos(2*np.pi*(n+10)/365.25))
    angle = np.radians(lon+15*(hour.hour-12))
    return np.sin(lat)*np.sin(tilt)+np.cos(lat)*np.cos(tilt)*np.cos(angle)


def build(day, out):
    """Two bands: cover from 0 to 1 as red, and how high and cold the tops are as green."""
    hours = [datetime(day.year, day.month, day.day, h, tzinfo=timezone.utc) for h in range(0, 24, 3)]
    with ThreadPoolExecutor(4) as pool:
        seen, warm = (list(pool.map(lambda h: _read(k, h), hours)) for k in ('VIS', 'LW'))
    good = [i for i in range(len(hours)) if seen[i] is not None and warm[i] is not None]
    if len(good) < 6:
        raise ValueError(f'The satellite archive has no complete day {day}')
    n, m = seen[good[0]].shape
    y = np.linspace(np.arcsinh(np.tan(np.radians(72.7154))), -np.arcsinh(np.tan(np.radians(72.7154))), n)
    lat, lon = np.arctan(np.sinh(y))[:, None], (np.arange(m)*360/m-180)[None]
    total, light, cold = (np.zeros((n, m), 'f4') for _ in range(3))
    for i in good:
        up = np.clip(_high(hours[i], lat, lon), 0, 1).astype('f4')
        w = np.clip(up-.05, 0, 1)**4+1e-9
        total += w
        light += w*(seen[i]/255)**2/np.maximum(up, .1)
        cold += w*warm[i]
    light, cold = light/np.maximum(total, 1e-6), cold/np.maximum(total, 1e-6)
    bright = _join(light, lat)
    # Far north in Asia no satellite looks, and in the polar night none sees. Infrared shows the high clouds there.
    from scipy.ndimage import gaussian_filter
    warmest = np.mean([warm[i] for i in good], 0)
    highest = np.max([_high(h, lat, lon) for h in hours], 0)
    unseen = gaussian_filter(((light < .055) & (np.abs(lat) > .9)).astype('f4'), (12, 12), mode=('nearest', 'wrap'))
    blind = np.maximum(np.clip(unseen*2-.6, 0, 1), np.clip((.24-highest)/.12, 0, 1))
    row = warmest-warmest.mean(1, keepdims=True)
    guess = np.clip(.42+.24*row/np.maximum(warmest.std(1, keepdims=True), 5), .04, .8)
    bright = bright*(1-blind)+guess*blind
    cold = cold*(1-blind)+warmest*blind
    ground = _ground(lat, m)
    cover = np.clip((bright-ground-.015)/np.maximum(.80-ground, .12), 0, 1)
    save(np.stack([cover, np.clip((cold-90)/150, 0, 1)], -1), y, out)


def _join(a, lat):
    """Two satellites do not see quite the same brightness. Spread the step at their border over ten degrees."""
    from scipy.ndimage import gaussian_filter1d
    a = np.sqrt(np.maximum(a, 0))
    rows = np.abs(lat[:, 0]) > .6
    step = np.roll(a, -1, 1)-a
    jump = np.abs(gaussian_filter1d(step[rows], 25, axis=0)).mean(0)
    for x in np.flatnonzero((jump > 3.5*np.median(jump)) & (jump >= np.roll(jump, 1)) & (jump > np.roll(jump, -1))):
        width = 140
        side = lambda k: np.median(a[:, (x+np.arange(*k)) % a.shape[1]], 1)
        d = gaussian_filter1d(side((3, 14))-side((-13, -2)), 40)[:, None]
        k = np.arange(width)
        fade = (1-k/width)**2*(1+2*k/width)
        a[:, (x-k) % a.shape[1]] += .5*d*fade
        a[:, (x+1+k) % a.shape[1]] -= .5*d*fade
    return np.maximum(a, 0)**2


def _ground(lat, m):
    """Light that clear land and water send back, from the disk map of Earth."""
    from observations import atlas
    with Image.open(atlas.DISKS/'earth.jpg') as im:
        a = (np.asarray(im.convert('RGB'), 'f4')/255)**2.2
    sea = a[..., 2] > 1.15*a[..., 0]
    g = np.where(sea, .035, .4*a[..., 0]+.6*a[..., 1])
    v = np.clip(((.5-lat[:, 0]/np.pi)*len(g)).astype(int), 0, len(g)-1)
    return g[v][:, np.arange(m)*g.shape[1]//m]


def save(bands, y, out):
    """Turn Mercator rows into even latitudes. Beyond the edge of the data the pattern is mirrored."""
    w, h = SIZE
    lat = np.pi/2-(np.arange(h)+.5)*np.pi/h
    edge = np.radians(72.2)
    beyond = np.abs(lat) > edge
    inside = np.where(beyond, np.sign(lat)*(2*edge-np.abs(lat)), lat)
    row = np.interp(-np.arcsinh(np.tan(inside)), -y, np.arange(len(y)))
    i = np.clip(row.astype(int), 0, len(y)-2)
    f = (row-i)[:, None, None].astype('f4')
    a = bands[i]*(1-f)+bands[i+1]*f
    # Meridians meet at the pole, so detail along them has to grow with them.
    from scipy.ndimage import gaussian_filter1d
    for j in np.flatnonzero(np.abs(lat) > np.radians(66)):
        k = 1/max(.004, np.cos(lat[j]))
        a[j] = gaussian_filter1d(a[j], 6*(k-2.4)*len(y)/3000 if k > 2.5 else .01, axis=0, mode='wrap')
    im = [Image.fromarray(np.uint8(np.round(a[..., k]*255))).resize((w, h), Image.Resampling.LANCZOS) for k in (0, 1)]
    out.parent.mkdir(parents=True, exist_ok=True)
    Image.merge('RGB', [im[0], im[1], Image.new('L', (w, h))]).save(out, quality=86, subsampling=0)


def pick(utc, online=False):
    """File, day and a remark for a scene time like 2029-04-13T21:46Z."""
    day = datetime.strptime(utc[:10], '%Y-%m-%d').date()
    shipped = {date.fromisoformat(p.stem): p for p in FOLDER.glob('*.jpg')}
    if day in shipped:
        return shipped[day], day, 'clouds of that day'
    path = CACHE/f'{day}.jpg'
    if path.exists():
        return path, day, 'clouds of that day'
    if online and date(2021, 9, 1) <= day <= datetime.now(timezone.utc).date()-timedelta(days=1) and importlib.util.find_spec('h5py') and importlib.util.find_spec('scipy'):
        try:
            build(day, path)
            return path, day, 'clouds of that day'
        except (OSError, ValueError) as why:
            print('Clouds of the day left out:', why)
    if not shipped:
        return None, None, None
    season = lambda d: min((d.timetuple().tm_yday-day.timetuple().tm_yday) % 365, (day.timetuple().tm_yday-d.timetuple().tm_yday) % 365)
    best = min(shipped, key=season)
    return shipped[best], best, f'real clouds of {best}, not of the day in the picture'


def chart(utc, width, online=False):
    """Cover and height of the tops, no finer than the lens can show, with the source."""
    path, day, remark = pick(utc, online)
    if path is None:
        return None, None
    with Image.open(path) as im:
        if width < im.width/1.5:
            w = max(256, int(width*1.2))
            im = im.resize((w, w//2), Image.Resampling.BOX)
        a = np.asarray(im.convert('RGB'), 'f4')[..., :2]/255
    return a, dict(credit=CREDIT, url=BUCKET, day=str(day), note=remark)


if __name__ == '__main__':
    for text in sys.argv[1:]:
        build(date.fromisoformat(text), FOLDER/f'{text}.jpg')
        print(FOLDER/f'{text}.jpg')
