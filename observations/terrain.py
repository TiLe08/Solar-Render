"""Generate small local bundles from public PDS / NASA strip data."""
from observations.prepare import *
from math import *
MOLA='https://pds-geosciences.wustl.edu/mgs/mgs-m-mola-5-megdr-l3-v1/mgsl_300x/meg128/'

def map_lat(g):
    a,_,c=g['sun']['observer_axes_km']
    return degrees(atan2((c/a)**2*sin(radians(g['lat'])),cos(radians(g['lat']))))

def fetch(g,online=True):
    body=g['body'];lat=map_lat(g);lon=g['east']%360
    name='patch_'+hashlib.sha256(repr((body,lat,lon)).encode()).hexdigest()[:16]
    path=ROOT/'data'/(name+'.npz')
    if path.exists():return name
    if not online:raise ValueError("No cached terrain patch. Enable --online to fetch the DEM.")
    sources=[]
    def get(url,lo,hi):
        data=download(url,(lo,hi))
        if len(data)!=hi-lo+1:raise IOError('Incomplete strip')
        sources.append(dict(url=url,byte_range=[lo,hi],sha256=hashlib.sha256(data).hexdigest()))
        return data
    if body==301:
        if abs(lat)>87:raise ValueError('Use a polar terrain product here.')
        url=SVS+'ldem_64_uint.tif'
        if get(url,0,4095)[:8]!=bytes.fromhex('49492a000800a41f'):raise ValueError('LOLA file changed')
        y=floor((90-lat)*64)-104
        start=8+46080*y
        strip=get(url,start,start+46080*210-1)
        dem=np.frombuffer(strip,dtype='<u2').reshape(210,-1).astype('f')*.5-10000
        col=floor(((lon+180)%360)*64)
        span=ceil(110/cos(radians(abs(lat)+1.4)))
        dem=dem[:,np.arange(col-span,col+span+1)%23040]
        west,north,ppd=(col-span)/64-180,90-y/64,64
    elif body==499:
        if abs(lat)>86:raise ValueError('Use a polar terrain product here.')
        # Assemble adjacent tiles when a region crosses the equator or prime meridian.
        ppd=128; y=floor((88-lat)*ppd)-115
        x=floor(lon*ppd)-ceil(120/cos(radians(abs(lat)+1)))
        nx=2*(floor(lon*ppd)-x)+1; ny=232
        dem=np.empty((ny,nx),dtype='f')
        for row in range(y//5632,(y+ny-1)//5632+1):
            start=max(0,row*5632-y);stop=min(ny,(row+1)*5632-y)
            for col in range(x//11520,(x+nx-1)//11520+1):
                left=max(0,col*11520-x);right=min(nx,(col+1)*11520-x)
                url=MOLA+'megt'+['88n','44n','00n','44s'][row]+f'{(col%4)*90:03d}hb.img'
                begin=(start+y-row*5632)*23040
                strip=get(url,begin,begin+(stop-start)*23040-1)
                a=np.frombuffer(strip,dtype='>i2').reshape(stop-start,11520)
                dem[start:stop,left:right]=a[:,x+left-col*11520:x+right-col*11520]
        west,north=x/128,88-y/128
    else: raise ValueError('Automatic DEM download covers Mars and the Moon. Supply a local pack for other bodies.')
    tmp=path.with_suffix('.tmp.npz')
    np.savez_compressed(tmp,dem=dem,dem_grid=[west,north,ppd],body=body,sources=json.dumps(sources))
    tmp.replace(path)
    return name
