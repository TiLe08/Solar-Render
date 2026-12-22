"""Steady, gravity-stretched sheets and graybody surface cooling in vacuum."""
import math,json,sys,hashlib,urllib.request
import numpy as np
from pathlib import Path
from PIL import Image
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT))
from observations import sky

URL='https://assets.science.nasa.gov/content/dam/science/psd/photojournal/pia/pia02/pia02536/PIA02536.jpg'
HASH='5f0f290f1e61fc8eb4a765a297ba1d44e6dd3d5f9c6bfd2bf456f03658e021e9'
def thermal(t,initial=1650.,diff=6e-7,rho=2750.,cp=1280.,emissivity=.94):
    # Radiate from an effective growing conductive layer. Ignores latent heat.
    depth0=.0018
    alpha=2*np.sqrt(diff)
    q=np.sqrt(np.maximum(0.,np.asarray(t,dtype=float)))
    integral=2*(alpha*q-depth0*np.log1p(alpha*q/depth0))/alpha**2
    return (initial**-3+3*emissivity*5.670374419e-8*integral/(rho*cp))**(-1/3)

def radiance(T,diameter):
    # Three broad spectral bands relative to unit-albedo diffuse solar white.
    wl=np.arange(390,751,2)*1e-9
    bands=np.exp(-.5*((wl[:,None]*1e9-[625,538,455])/[36,32,28])**2)
    B=lambda temp:wl**-5/np.expm1(.01438777/(np.asarray(temp)[...,None]*wl))
    return .94*(B(T)@bands)/(B(5772.)@bands)/math.sin(math.radians(diameter/2))**2

def prepare(station='site.json'):
    from scipy.ndimage import gaussian_filter
    site=json.loads((Path(__file__).parent/station).read_text())
    g=sky.custom(site,False)
    p=Path('Galileo.jpg')
    raw=p.read_bytes() if p.exists() else urllib.request.urlopen(URL,timeout=60).read()
    if hashlib.sha256(raw).hexdigest()!=HASH: raise ValueError('Different PIA02536 revision')
    if not p.exists():p.write_bytes(raw)
    # Interior of a single frame, away from bars, annotation and the seam.
    tile=np.asarray(Image.open(p),float)[48:560,408:664]
    detail=gaussian_filter(tile,1.5)-gaussian_filter(tile,16.)
    (np.clip(detail/detail.std(),-2.5,2.5)).astype('f').tofile('tile.bin')
    S=g['sun']
    radiance(np.arange(300,1901),S['diameter']).astype('f').tofile('color.bin')
    thermal(np.arange(10001)/10).astype('f').tofile('cool.bin')
    local=sky.direction(S['az']-site['camera']['az'],S['el'])
    Path('solar.txt').write_text(' '.join(map(str,(*local,site['camera']['hfov'],site['camera']['el']))))
    info=dict(ephemeris=g,site=site,texture=dict(url=URL,sha256=HASH,source='Galileo SSI PIA02536, 11 October 1999. Relative texture, no location registration.'),cooling_K={str(t):float(thermal(t)) for t in (0,1,5,10,20,40,120,600)})
    info.update(
        scenario='One modeled rim crossing near the 1997 eruption peak. Simultaneity and exact time unknown.',
        portrait_camera_deg=dict(az=342,el=27,hfov=73),
        adopted=dict(drop_m=1230,bench_height_m=52.4,gravity_m_s2=1.796,
                     initial_K=1650,emissivity=.94,channels=8,
                     plume_apex_scale_km=140,plume_range_km=80,plume_azimuth_deg=351),
        limitations=['No registered DEM. Illustrative landing site, cliff, lava paths and spatter.',
                     'Kinematic flow and radiative skin model without latent heat or coupled fluid dynamics.',
                     'Ballistic dust with illustrative scattering, no gas solver. Tone-mapped approximate color.'],
        observations=['https://rpif.asu.edu/daw_pdf/2001Keszthelyietal.pdf',
                      'https://science.nasa.gov/image-article/apod-2007-february-11-io-the-prometheus-plume/',
                      'https://www.jpl.nasa.gov/images/pia02536-1997-lava-flows-near-pillan-patera-io/',
                      'https://doi.org/10.1016/j.icarus.2007.07.008'])
    if station!='site.json':return info
    Path('geometry.json').write_text(json.dumps(info,indent=2))
    print(info['cooling_K'])
    print(radiance([1000,1200,1400,1550,1650],S['diameter']))
if __name__=='__main__':prepare()
