"""One Horizons observer table per target. Cache the original replies with each request."""
from pathlib import Path
from datetime import datetime,timedelta
from math import *
import numpy as np
import urllib.request,urllib.parse,hashlib,time,json,re,csv,io
from observations.remote import Offline
ROOT=Path(__file__).resolve().parents[1]
API='https://ssd.jpl.nasa.gov/api/horizons.api'
SITES={
 'hili':(-57,35,1352600,801,899,'1989-08-25T09:10Z'),
 'mahilani':(-50.5,-.5,1352600,801,899,'1989-08-25T09:10Z'),
 'apollo17':(20.191,30.772,1737400,301,399,'1972-12-11T19:55Z')}
# azimuth from observer towards vent (approx), range in km
STATIONS=[(345,21),(339,16),(351,25),(303,17),(335,27),(350,14)]
def site(key,station):
    lat,lon,R,body,parent,utc=SITES[key]
    if body==301:
        if station!=0: raise ValueError('Apollo 17 supports station 0')
        return lat,lon
    a,d=STATIONS[station]
    b=radians(a+180)
    t=d*1000/R
    l=radians(lat)
    p=asin(sin(l)*cos(t)+cos(l)*sin(t)*cos(b))
    q=atan2(sin(b)*sin(t)*cos(l),cos(t)-sin(l)*sin(p))
    return round(degrees(p),7),round((lon+degrees(q))%360,7)

def horizons_longitude(body,east):
    # JPL Horizons Manual, Entering Observer Site Coordinates.
    # For Pluto the service accepts negative values but reports native east longitude.
    return east%360 if body in (10,299,301,399,799,801,901) or 701<=body<=715 else (-((-east)%360) if body==999 else -(east%360))

UNREACHABLE=[]  # Remember one failed Horizons connection for the rest of the process.
class NoReply(ValueError):pass

def ask(url,online):
    """One Horizons reply. Raises NoReply if the service cannot be used from here."""
    if not online:raise NoReply('No cached Horizons reply')
    if UNREACHABLE:raise NoReply(UNREACHABLE[0])
    for i in range(2):
        try:
            with urllib.request.urlopen(url,timeout=45) as f:return json.load(f)
        except OSError as e:
            if i==1 or 'Forbidden' in str(e):
                UNREACHABLE.append(f'JPL Horizons unreachable: {e}')
                raise NoReply(UNREACHABLE[0]) from e
            time.sleep(1)

def table(body,target,lat,lon,height,utc,online):
    """Observer table from a cached or live Horizons reply, otherwise from public SPICE kernels."""
    from observations import orbits
    try:
        if {body,target}&set(orbits.small()):raise NoReply('Uses its own orbit table')
        return horizons(body,target,lat,lon,height,utc,online)
    except NoReply as why:
        from observations import ephemeris
        try:return ephemeris.table(body,target,lat,lon,height,utc,online)
        except Offline as e:
            raise ValueError(f'No cached sky geometry for {utc} at this site. Use --online once.') from e
        except ValueError as e:raise ValueError(f'{e}. {why}') from e

def horizons(body,target,lat,lon,height,utc,online):
    requested_east=lon
    lon=horizons_longitude(body,lon)
    dt=datetime.strptime(utc,'%Y-%m-%dT%H:%MZ')
    fmt=lambda t:t.strftime("'%Y-%m-%d %H:%M'")
    p=dict(format='json',COMMAND=target,CENTER=f'coord@{body}',SITE_COORD=f"'{lon:.7f},{lat:.7f},{height/1000:.7f}'",
           START_TIME=fmt(dt),STOP_TIME=fmt(dt+timedelta(minutes=1)),STEP_SIZE='1m',
           QUANTITIES="'4,10,13,14,15,16,17,20,43'",CSV_FORMAT='YES',EXTRA_PREC='YES')
    url=API+'?'+urllib.parse.urlencode(p)
    name=hashlib.sha256(url.encode()).hexdigest()[:20]+'.json'
    path=ROOT/'data'/'horizons'/name
    if not path.exists():
        res=ask(url,online)
        path.parent.mkdir(exist_ok=True)
        if 'error' in res or '$$SOE' not in res.get('result',''): raise ValueError(str(res)[-600:])
        res['url']=url
    else: res=json.loads(path.read_text())
    s=res['result']
    if (res['url']!=url or not re.search(r'Target body name: .*?\('+str(target)+r'\)',s)
        or not re.search(r'Center body name: .*?\('+str(body)+r'\)',s)):raise ValueError('Unexpected Horizons response')
    # Verify the native site header before combining a sky with the ground map.
    m=re.search(r'Center geodetic\s*:\s*([-.0-9]+),\s*([-.0-9]+),.*?\{([WE])-lon',s)
    if not m:raise ValueError("Missing or unsupported Horizons observer coordinates")
    east=float(m[1])*(-1 if m[3]=='W' else 1)
    if abs((east-requested_east+180)%360-180)>1e-5 or abs(float(m[2])-lat)>1e-5:
        raise ValueError("Horizons observer and requested site disagree")
    line=s.split('$$SOE')[1].strip().splitlines()[0]
    row=[v.strip() for v in next(csv.reader([line]))]
    if row[0]!=dt.strftime('%Y-%b-%d %H:%M') or len(row)<18:raise ValueError(line)
    def axes(label):
        m=re.search(label+r' radii\s*: *([.0-9]+), *([.0-9]+), *([.0-9]+)',s)
        if not m:raise ValueError("Body radii unavailable in Horizons")
        return list(map(float,m.groups()))
    out=dict(axes_km=axes("Target"),observer_axes_km=axes("Center"),az=float(row[3]),el=float(row[4]),diameter=float(row[6])/3600,au=float(row[15]),
             source=name,sha256=hashlib.sha256(s.encode()).hexdigest(),url=url)
    if target!=10:
        out.update(lit=float(row[5])*.01,sub_lon=float(row[7]),sub_lat=float(row[8]),
                   sub_east=(-float(row[7])%360 if re.search(r'Target pole/equ.*?\{West-longitude positive',s) else float(row[7])),
                   solar_pa=float(row[11]),pole_pa=float(row[13]),phase=float(row[17]))
    if not path.exists():path.write_text(json.dumps(res,indent=2))
    return out

def direction(az,el):
    a,e=map(radians,(az,el))
    return np.array([sin(a)*cos(e),cos(a)*cos(e),sin(e)])
def unit(v):return v/np.linalg.norm(v)
def solution(key,station,utc=None,online=False):
    a,b,R,body,parent,date=SITES[key]
    lat,lon=site(key,station)
    utc=utc or date
    # Nominal topocentre on the Horizons reference surface. Local relief datum separate.
    sun,p=[table(body,t,lat,lon,1.6,utc,online) for t in (10,parent)]
    orient(p,sun,parent)
    # Orthographic tangent coordinates of vent relative to local normal
    rel=direction(b-lon,a)
    vent=[R*rel[0],R*(rel[2]*cos(radians(lat))-rel[1]*sin(radians(lat)))]
    return dict(site=key,station=station,lat=lat,east=lon,radius=R,utc=utc,body=body,parent=parent,
         observer_m=1.6,vent_xy_m=vent if body==801 else None,sun=sun,planet=p,irradiance_W_m2=1361/sun['au']**2)

def orient(p,sun,parent):
    s=direction(sun['az'],sun['el'])
    d=direction(p['az'],p['el'])
    u=unit(s-d*(d@s))
    pa=radians(p['pole_pa']-p['solar_pa'])
    # Horizons PA increases counterclockwise in the sky, about the axis toward observer.
    axis=u*cos(pa)+np.cross(u,d)*sin(pa)
    re,_,rp=p["axes_km"]
    beta=atan((rp/re)**2*tan(radians(p['sub_lat'])))
    pole=axis*cos(beta)-d*sin(beta)
    delta=degrees(acos(np.clip(-s@d,-1,1)))
    if abs(delta-p['phase'])>.3:raise ValueError('Sun/planet phase consistency check failed')
    p.update(pole_enu=pole.tolist(),radii_km=[re,rp],distance_km=p['au']*149597870.7,
             solar_enu=(u*sin(radians(p['phase']))-d*cos(radians(p['phase']))).tolist())

def passes(req,target,sun,p,online):
    """True if a long asteroid leaves the Sun free although the globe around it would hide it."""
    from observations import ephemeris,orbits,shape
    d=orbits.small().get(target,{})
    if 'shape' not in d:return False
    s=direction(sun['az'],sun['el'])
    if degrees(acos(np.clip(s@direction(p['az'],p['el']),-1,1)))>(p['diameter']+sun['diameter'])/2:return False
    e=ephemeris.shared(online);et=ephemeris.seconds(req['utc'])
    pos,enu=ephemeris.stand(req['body'],e.radii(req['body']),req['lat'],req['east'],0.,online)
    m=e.frame(req['body'],et);n=e.frame(target,et)
    eye=n@(e.state(req['body'],et)[0]-e.state(target,et)[0]+m.T@pos)
    v,t,_=shape.coarse(d,online)
    return not shape.hits(v,t,eye,n@m.T@enu.T@s)

def custom(req,online):
    body=req['body'];lat=req['lat'];lon=req['east'];utc=req['utc']
    if body in [10,599,699,799,899]:raise ValueError('This renderer needs a solid surface.')
    sun=table(body,10,lat,lon,1.6,utc,online)
    objects=[]
    for config in req.get('targets',[]):
        target=config['id']
        p=table(body,target,lat,lon,1.6,utc,online)
        orient(p,sun,target)
        p.update(config)
        if passes(req,target,sun,p,online):p['misses_sun']=True
        objects.append(p)
    return dict(site='custom',station=0,lat=lat,east=lon,radius=1000*np.mean(sun['observer_axes_km']),utc=utc,
      body=body,parent=objects[0]['id'] if objects else None,observer_m=1.6,vent_xy_m=None,sun=sun,
      planet=objects[0] if objects else None,targets=objects,irradiance_W_m2=1361/sun['au']**2)

if __name__=='__main__':
    for k in SITES:
        for i in range(1 if k=='apollo17' else 6):
            g=solution(k,i,online=True)
            print(k,i,g['lat'],g['east'],g['sun']['el'],g['planet']['az'],g['planet']['el'],g['planet']['lit'],flush=True)
