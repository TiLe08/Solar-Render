"""Finite-distance, north-up views from JPL observer tables and optional global albedo."""
import csv
from datetime import datetime, timedelta
import hashlib
import json
from math import asin, atan, cos, degrees, radians, sin, sqrt, tan
from pathlib import Path
import re
import urllib.parse

import numpy as np
from PIL import Image, PngImagePlugin

from engine import imaging, ovals, plume
from observations.remote import Offline
from observations.sky import API, ROOT, NoReply, ask


def vector(lon, lat, axes):
    """Planetodetic coordinates to unit body-fixed position on an oblate figure."""
    a, _, c = axes
    phi = atan((c/a)**2 * tan(radians(lat)))
    lam = radians(lon)
    return np.array([cos(phi)*cos(lam), cos(phi)*sin(lam), sin(phi)])


def decode(result, target, center, dt):
    for label, code in [('Target', target), ('Center', center)]:
        if not re.search(label + r' body name:\s*.*?\(' + str(code) + r'\)', result):
            raise ValueError(f'Horizons {label} ID mismatch')
    pole = re.search(r'Target pole/equ.*?\{(East|West)-longitude positive', result)
    radii = re.search(r'Target radii\s*:\s*([\d.]+),\s*([\d.]+),\s*([\d.]+)', result)
    if not pole or not radii or '$$SOE' not in result:
        raise ValueError('Missing target orientation, shape or observation')
    axes = list(map(float, radii.groups()))
    a, b, c = axes
    if not a == b >= c > 0:
        raise ValueError('This projection requires an oblate or spherical target')
    header, data = result.split('$$SOE', 1)
    names = next(x for x in header.splitlines() if 'ObsSub-LON' in x)
    row = next(csv.reader([data.strip().splitlines()[0]]))
    if row[0].strip() != dt.strftime('%Y-%b-%d %H:%M'):
        raise ValueError('Horizons UTC mismatch')
    fields = dict(zip(map(str.strip, names.split(',')), map(str.strip, row)))
    sign = 1 if pole[1]=='East' else -1
    def point(key):
        lon = sign * float(fields[key+'-LON'])
        lat = float(fields[key+'-LAT'])
        if not -90 <= lat <= 90 or not -360 <= lon <= 360:
            raise ValueError('Invalid subpoint')
        return [lon % 360, lat]
    observer, sun = point('ObsSub'), point('SunSub')
    distance = float(fields['delta'])*149597870.7
    if not np.isfinite(distance) or distance <= a:
        raise ValueError('An external observer is required')
    phase = degrees(np.arccos(np.clip(vector(*observer, axes) @ vector(*sun, axes), -1, 1)))
    error = abs(phase-float(fields['phi']))
    if not error <= .1:
        raise ValueError('Subpoints disagree with Horizons phase by more than 0.1 degree')
    diameter = float(fields['Ang-diam'])/3600
    diameter_error = abs(diameter-degrees(2*asin(a/distance)))
    if not diameter_error <= max(.00001,diameter*.001):
        raise ValueError('Angular diameter inconsistent with range and equatorial radius')
    def label(kind):
        return re.search(kind+r' body name:\s*([^\n{]+)',result)[1].strip()
    return dict(target=label('Target'),observer=label('Center'),diameter_error_deg=diameter_error,
                axes_km=axes, distance_km=distance, observer_east_lat=observer,
                sun_east_lat=sun, phase_deg=float(phase), phase_error_deg=float(error),
                native_longitude=pole[1], reported_diameter_deg=diameter)


def stationed(spec, online):
    """An invented spacecraft at from: [latitude, east longitude, km from the center], with the true Sun of that minute."""
    from observations import atlas, ephemeris
    if 'center' in spec or 'table' in spec or spec.get('map') != 'atlas':
        raise ValueError('A camera set by "from" needs "map": "atlas" and no center or table')
    lat, east, distance = spec['from']
    e, et = ephemeris.shared(online), ephemeris.seconds(spec['utc'])
    axes = [float(x) for x in e.radii(spec['body'])]
    if not -90 <= lat <= 90 or not axes[0]*1.02 < distance < 1e8:
        raise ValueError('from is latitude, east longitude and distance to the center in km, outside the body')
    s = e.frame(spec['body'], et)@e.apparent(*e.state(spec['body'], et), 10, et)[1]
    sun = [degrees(np.arctan2(s[1], s[0])) % 360, degrees(asin(s[2]))]
    d = vector(east, lat, axes)
    d_map = atlas.bodies()[spec['body']]
    half = axes[0]/distance/sqrt(1-(axes[0]/distance)**2)
    hfov = spec.get('hfov', degrees(2*atan(half/.8)))
    return dict(target=d_map['name'], observer='invented spacecraft', axes_km=axes, distance_km=float(distance), observer_east_lat=[east % 360, lat], sun_east_lat=sun,
                phase_deg=degrees(np.arccos(np.clip(d@s, -1, 1))), phase_error_deg=0., native_longitude='East', reported_diameter_deg=degrees(2*asin(axes[0]/distance)),
                hfov=hfov, disk_fits=bool(half <= tan(radians(hfov/2))) or 'look' in spec, sources=[d_map['disk']['map']])


def resolve(spec, online=False):
    allowed = {'body','center','utc','table','map','color','exposure','hfov','from','plumes','look','shine','aurora'}
    if set(spec)-allowed:
        raise ValueError('Unknown flyby settings: '+str(sorted(set(spec)-allowed)))
    for k in spec.get('plumes', []):
        plume.check(k, spec['body'])
    if 'aurora' in spec:
        ovals.check(spec['aurora'], spec['body'])
    if 'from' in spec:
        return stationed(spec, online)
    target, center = spec['body'], spec['center']
    if type(target)!=int or type(center)!=int or target<=0 or center==target:
        raise ValueError('Use distinct numeric Horizons body and center IDs')
    dt = datetime.strptime(spec['utc'], '%Y-%m-%dT%H:%MZ')
    if 'table' in spec:
        key = spec['table']
        if not re.fullmatch('[a-f0-9]{20}', key):
            raise ValueError('Expected observer table cache key')
        raw = json.loads((ROOT/'data/horizons'/f'{key}.json').read_text())
        url = raw['url']
        if not url.startswith(API+'?') or hashlib.sha256(url.encode()).hexdigest()[:20]!=key:
            raise ValueError('Invalid observer table origin')
    else:
        def fmt(t):
            return t.strftime("'%Y-%m-%d %H:%M'")
        query = dict(format='json', COMMAND=target, CENTER=f'500@{center}',
                     START_TIME=fmt(dt), STOP_TIME=fmt(dt+timedelta(minutes=1)),
                     STEP_SIZE='1m', QUANTITIES="'10,13,14,15,20,43'", CSV_FORMAT='YES',
                     EXTRA_PREC='YES')
        url = API+'?'+urllib.parse.urlencode(query)
        key = hashlib.sha256(url.encode()).hexdigest()[:20]
        cache = ROOT/'data/horizons'/f'{key}.json'
        if cache.exists():
            raw = json.loads(cache.read_text())
            if raw.get('url') != url:
                raise ValueError('Cache URL mismatch')
        else:
            try:
                raw = ask(url, online)
                raw['url'] = url
            except NoReply as why:
                from observations import ephemeris
                try:
                    model, raw = ephemeris.flyby(target, center, spec['utc'], online), None
                except Offline as e:
                    raise ValueError('No cached observer table. Use --online once.') from e
                except ValueError as e:
                    raise ValueError(f'{e}. {why}') from e
    if raw is not None:
        if 'error' in raw:
            raise ValueError(str(raw['error'])[:280])
        model = decode(raw['result'], target, center, dt)
        if 'table' not in spec and not cache.exists():
            cache.write_text(json.dumps(raw))
        model.update(url=url, table=key, sha256=hashlib.sha256(raw['result'].encode()).hexdigest())
    a = model['axes_km'][0]
    ratio = a/model['distance_km']
    half = ratio/sqrt(1-ratio*ratio)
    model['hfov'] = spec.get('hfov', degrees(2*atan(half/.85)))
    if not 0 < model['hfov'] < 179 or not 0 < spec.get('exposure',1) <= 100:
        raise ValueError('Check camera field or exposure')
    if spec.get('map')=='lroc-lola' and target==301:
        if model['distance_km']<=1749:
            raise ValueError('Lunar observer too close for full relief bound')
        ratio=1749/model['distance_km']
        half=ratio/sqrt(1-ratio*ratio)
    model['disk_fits'] = half <= tan(radians(model['hfov']/2))
    if ('map' in spec) == ('color' in spec):
        raise ValueError('Supply one map pack or an explicit illustrative linear color')
    if spec.get('map')=='lroc-lola':
        from bodies.moon import lunar
        if target!=301:
            raise ValueError('LROC/LOLA maps require body 301')
        model.update(sources=lunar.prepare(online),elevation_ppd=16,color_width=4096)
    elif 'map' in spec:
        if not re.fullmatch('[a-zA-Z0-9_-]+', spec['map']):
            raise ValueError('Use a data pack basename')
        path = ROOT/'data'/(spec['map']+'.npz')
        with np.load(path,allow_pickle=False) as pack:
            raster = pack['albedo']
            if int(pack['body'])!=target or raster.ndim!=3 or raster.shape[2]!=3:
                raise ValueError('Check map registration or RGB channels')
            h,w,_=raster.shape
            west,north,ppd = map(float,pack['albedo_grid'])
            if not (np.isfinite(west) and north==90 and w==2*h and abs(180*ppd-h)<1e-6
                    and np.isfinite(raster).all() and 0<=raster.min()<=raster.max()<=1):
                raise ValueError('Use global planetocentric linear albedo with no missing cells')
            sources=json.loads(str(pack['sources']))
            if not sources or not all(s.get('url') and re.fullmatch('[a-f0-9]{64}',s.get('sha256','')) for s in sources):
                raise ValueError('Provide map sources and SHA256 hashes')
        model.update(map_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                     sources=sources, west=west, pixels_per_degree=ppd)
    else:
        rgb=np.array(spec['color'],float)
        if rgb.shape!=(3,) or not np.all((0<=rgb)&(rgb<=1)):
            raise ValueError('Provide three linear channel values in [0,1]')
    return model


def sample(raster, west, lon, lat):
    """Bilinear interpolation across the longitude seam and clamped polar rows."""
    h,w,_=raster.shape
    x=(lon-west)%360*(w/360)-.5
    y=np.clip((90-lat)*(h/180)-.5,0,h-1)
    i,j=np.floor(x).astype(int),np.floor(y).astype(int)
    u,v=(x-i)[:,None],(y-j)[:,None]
    def row(k):
        return (1-u)*raster[k,i%w]+u*raster[k,(i+1)%w]
    return (1-v)*row(j)+v*row(np.minimum(j+1,h-1))


def rings(info, origin, d, light, axes):
    """Rings of a planet along rays from outside: their light, and the share of what lies behind that passes. Also the distance."""
    r = info['rings_seen']
    edge, tau, bright = (np.array(r[k], float) for k in ('edges_km', 'optical_depth', 'reflects'))
    with np.errstate(divide='ignore', invalid='ignore'):
        t = np.where(abs(d[..., 2]) > 1e-9, -origin[..., 2]/d[..., 2], -1.)
        p = origin+d*t[..., None]
        far = np.hypot(p[..., 0], p[..., 1])
        k = np.clip(np.searchsorted(edge, far)-1, 0, len(tau)-1)
        # Many fine ringlets, invented in place, inside the measured regions.
        fine = np.random.default_rng(5).normal(0, 1, 1800)
        fine = np.interp(far, np.linspace(edge[0], edge[-1], 1800), np.convolve(fine, [.1, .2, .4, .2, .1], 'same'))
        slant = abs(d[..., 2])/np.linalg.norm(d, axis=-1)
        depth = tau[k]*np.exp(.6*fine)
        cover = (1-np.exp(-depth/np.maximum(.02, slant)))*((t > 0) & (far > edge[0]) & (far < edge[-1]))
        same = light[2]*origin[..., 2] > 0
        # From the unlit side only what trickles through the rings is seen, most where they are thin.
        glow = bright[k]*abs(light[2])**.25*np.where(same, 1, .5*np.exp(-depth*1.2)+.02)
        # Shadow of the planet: does the way to the Sun meet the spheroid?
        inv = 1/np.square(axes)
        a, b, c = light@(light*inv), p@(light*inv), (p*p*inv).sum(-1)-1
        dark = (b < 0) & (b*b-a*c > 0)
    return np.nan_to_num(cover*glow*~dark)[..., None]*np.array(r['color']), 1-np.nan_to_num(cover), t


def night(spec, model, frame, axes, width, light):
    """Stars and Milky Way behind a planet, with a mask of what hides them, in the unit of a white card in sunlight."""
    from observations import ephemeris, stars
    e, et = ephemeris.shared(True), ephemeris.seconds(spec['utc'])
    far = np.linalg.norm(e.state(spec['body'], et)[0]-e.state(10, et)[0])/ephemeris.AU
    c = stars.catalog()
    u = c['position']@e.frame(spec['body'], et).T
    forward, right, up = axes
    z = u@forward
    x, y = u@right, u@up
    w = len(frame)
    px = width/w
    ok = z > .05
    i, j = np.full(len(u), -9.), np.full(len(u), -9.)
    i[ok], j[ok] = x[ok]/z[ok]/px+w/2, w/2-y[ok]/z[ok]/px
    ok &= (i > 2) & (j > 2) & (i < w-3) & (j < w-3)
    glow = 10**(-.4*(c['magnitude'][ok]-stars.SUN))*np.pi*far**2/(px*px*z[ok]**3)
    rgb = stars.tint(c['color'][ok])*glow[:, None]
    out = np.zeros_like(frame)
    i, j = i[ok], j[ok]
    I, J = np.floor(i).astype(int), np.floor(j).astype(int)
    spots = [(a, b, np.exp(-((I+a+.5-i)**2+(J+b+.5-j)**2)/.42)) for a in (-1, 0, 1) for b in (-1, 0, 1)]
    total = sum(s for _, _, s in spots)
    for a, b, s in spots:
        np.add.at(out, (J+b, I+a), rgb*(s/total)[:, None])
    return out


def render(spec, model, width, final, out):
    """Ray intersection with a finite-distance spheroid, in blocks of scanlines."""
    axes=model['axes_km']
    direction=vector(*model['observer_east_lat'],axes)
    light=vector(*model['sun_east_lat'],axes)
    lon=radians(model['observer_east_lat'][0])
    right=np.array([-sin(lon),cos(lon),0.])
    up=np.cross(direction,right)
    origin=direction*model['distance_km']
    inv=1/np.square(axes)
    c=origin@(origin*inv)-1
    scale=2*tan(radians(model['hfov']/2))/width
    if 'look' in spec:
        # Point the camera at a place on or above the ground: [latitude, east longitude, km above it].
        lat, east, high = spec['look']
        ahead = vector(east, lat, axes)*(axes[0]+high)-origin
        ahead /= np.linalg.norm(ahead)
        up = vector(east, lat, axes)
        right = np.cross(ahead, up)
        right /= np.linalg.norm(right)
        up = np.cross(right, ahead)
        direction = -ahead
    if spec.get('map')=='atlas':
        from observations import atlas
        albedo, model['map_record'] = atlas.disk(atlas.bodies()[spec['body']], 4*axes[0]/model['distance_km']/scale*1.6, True)
        model['west'] = -180.
    elif spec.get('map')=='lroc-lola':
        from bodies.moon import lunar
        return lunar.render(spec,model,width,final,out,direction,light,right,up,scale)
    elif 'map' in spec:
        with np.load(ROOT/'data'/(spec['map']+'.npz')) as pack:
            albedo=pack['albedo']
    frame=np.zeros((width,width,3),'f')
    clear=np.ones((width,width),'f')  # Share of the sky behind that is seen.
    info=None
    if spec.get('map')=='atlas':
        from observations import atlas
        info=atlas.bodies()[spec['body']]
    ringed=bool(info and 'rings_seen' in info)
    side=2 if final else 1
    if spec.get('map')=='atlas' and spec['body']==699:side=3  # Rings are finer than a pixel.
    counts=[0,0]
    for start in range(0,width,48):
        block=frame[start:start+48]
        for j in range(side):
            for i in range(side):
                x=(np.arange(width)+(i+.5)/side-width/2)*scale
                y=(width/2-start-np.arange(len(block))-(j+.5)/side)*scale
                d=-direction+x[None,:,None]*right+y[:,None,None]*up
                a=(d*d*inv).sum(axis=2)
                b=d@(origin*inv)
                disc=b*b-a*c
                hit=(disc>=0)&(b<0)
                if ringed:
                    glow,passes,at=rings(info,origin,d,light,axes)
                    near=np.where(hit,c/(-b+np.sqrt(np.maximum(disc,0))),np.inf)
                    front=at<near
                    block+=glow*(front[...,None]*spec.get('exposure',1)/side**2)
                    passes=np.where(front,passes,1)
                else:passes=np.ones(hit.shape)
                clear[start:start+48]-=((1-passes*~hit)/side**2).astype('f')
                if not hit.any():
                    continue
                t=c/(-b[hit]+np.sqrt(disc[hit]))
                p=origin+d[hit]*t[:,None]
                n=p*inv
                mu=np.maximum(0,(n@light)/np.linalg.norm(n,axis=1))
                if 'map' in spec:
                    lon=np.degrees(np.arctan2(p[:,1],p[:,0]))
                    lat=np.degrees(np.arctan2(p[:,2],np.hypot(p[:,0],p[:,1])))
                    color=sample(albedo,model['west'],lon,lat)
                else:
                    color=np.asarray(spec['color'])
                if 'shine' in spec:
                    # Light of the planet on the night side, from longitude 0 of a moon that always shows it one face.
                    mu=mu+spec['shine']*np.maximum(0,n[:,0]/np.linalg.norm(n,axis=1))
                if ringed:
                    # The rings throw their shadow on the clouds.
                    mu=mu*rings(info,p,np.broadcast_to(light,p.shape),light,axes)[1] if abs(light[2])>.005 else mu
                block[hit]+=color*(mu*passes[hit])[:,None]*(spec.get('exposure',1)/side**2)
                counts[0]+=int(hit.sum())
                counts[1]+=int((mu>0).sum())
    if not counts[0]:
        raise ValueError('No disk samples. Check angular scale.')
    if spec.get('plumes'):
        def where(v):
            return vector(v[1], v[0], [1, 1, 1])
        glow, through = plume.march(spec['plumes'], spec['body'], where, origin, (-direction, right, up), light, scale*width, width, width, 72, 4 if final else 2)
        frame = (frame*through[..., None]+glow*spec.get('exposure', 1)).astype('f')
    shown = None
    if 'aurora' in spec:
        q = ovals.check(spec['aurora'], spec['body'])
        shine = ovals.paint(q, model, spec['utc'], origin, (-direction, right, up), scale*width, width, online=True, spp=4 if final else 2)
        weigh = np.array([.2126, .7152, .0722])
        if q['light'] == 'visible':
            # Far too faint beside sunlit clouds, so the exposure belongs to the aurora alone.
            top = float(np.percentile((shine@weigh)[shine.any(2)], 97)) if shine.any() else 0
            if not top:
                raise ValueError('No aurora in the frame. Move the camera or change look')
            much = spec.get('exposure', 1)*.32/top
            sky = night(spec, model, frame, (-direction, right, up), scale*width, light)*much
            sky /= 1+sky.max(2, keepdims=True)/1.5  # Bright stars keep their order instead of all ending as white squares.
            frame = (frame/spec.get('exposure', 1)+shine)*much+sky*clear[..., None]
        else:
            much = 1.
            frame = frame+shine
        frame = np.minimum(frame, 60).astype('f')
        shown = dict(q, preset=ovals.preset(q['name'])['title'], exposure_gain=much, **ovals.places(q['name'], model, spec['utc'], True))
    meta=PngImagePlugin.PngInfo()
    meta.add_text('Description','Numerical reconstruction. Apparent Horizons subpoints, north up.')
    Image.fromarray(imaging.develop(frame,72)).save(out/'flyby.png',pnginfo=meta)
    return dict(observer=model, settings=spec, disk_samples=counts[0], lit_samples=counts[1], aurora=shown,
                assumptions='Projected body north up. Lambert reflectance, no relief or atmosphere. Rings only where body.json has rings_seen. No '
                            'cast shadows of moons, other bodies or instrument attitude. Plumes, if any, follow library/plumes. No absolute calibration.')
