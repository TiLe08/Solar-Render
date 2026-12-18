"""Sun-adapted spectrum and sky for the E11-era floor view."""
import math
import json
from pathlib import Path
import numpy as np
if __package__:
    from . import model, plume
else:
    import model, plume


def spectrum(temperature, diameter):
    # Wyman, Sloan & Shirley (2013), CIE 1931 2-degree fit, JCGT 2(2).
    nm=np.arange(380.,781.)
    def lobe(center,a,b):
        return np.exp(-.5*((nm-center)*np.where(nm<center,a,b))**2)
    x=.362*lobe(442,.0624,.0374)+1.056*lobe(599.8,.0264,.0323)-.065*lobe(501.1,.049,.0382)
    y=.821*lobe(568.8,.0213,.0247)+.286*lobe(530.9,.0613,.0322)
    z=1.217*lobe(437,.0845,.0278)+.681*lobe(459,.0385,.0725)
    response=np.stack((x,y,z),axis=-1)@np.array([[3.24045,-.96927,.05564],
        [-1.53714,1.87601,-.20403],[-.49853,.04156,1.05723]])
    def rgb(t):
        return (nm**-5/np.expm1(14387770./(np.asarray(t)[...,None]*nm)))@response
    scale=math.sin(math.radians(diameter/2))**2
    return np.maximum(0.,.94*rgb(temperature)/(rgb(5772.)*scale))


def vent(site):
    # E11 Pillan-N nominal position. Longitudes positive east here.
    p,q,d=np.radians([site['lat'],-9.3,117.3-site['east']])
    az=np.arctan2(np.sin(d)*np.cos(q),np.cos(p)*np.sin(q)-np.sin(p)*np.cos(q)*np.cos(d))
    theta=np.arccos(np.sin(p)*np.sin(q)+np.cos(p)*np.cos(q)*np.cos(d))
    return float(theta*plume.R),float(np.degrees(az)%360)


def prepare():
    info=model.prepare('station.json')
    site=info['site']
    dist,az=vent(site)
    sun=info['ephemeris']['sun']
    spectrum(np.arange(300,1901),sun['diameter']).astype('f').tofile('color.bin')
    with open('solar.txt','a') as f:
        print('',dist,az-site['camera']['az'],file=f)
    plume.density(118.).tofile('plume.bin')
    info.pop('portrait_camera_deg')
    info.update(scenario='Illustrative daylight during the E11 encounter. Exact time and local morphology unknown.',
        adopted=dict(camera_above_ground_m=1.6,gravity_m_s2=1.796,
        plume_reference_km=118,plume_height_error_km=28,plume_range_km=dist,
        plume_azimuth_deg=az,initial_K=1650,emissivity=.94))
    info['observations'][1]='https://lasp.colorado.edu/mop/files/2018/07/Chapter-8.compressed.pdf'
    info['observations'].append('https://jcgt.org/published/0002/02/01/')
    Path('geometry.json').write_text(json.dumps(info,indent=2))
    print(info['adopted'])
    print(spectrum([1050.,1200.,1350.,1500.],sun['diameter']))


if __name__=='__main__':
    prepare()
