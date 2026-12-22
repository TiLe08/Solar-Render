"""Sun-adapted spectrum and sky for the E11-era floor view."""
import math
import json
from pathlib import Path
import numpy as np
if __package__:
    from . import model, plume, materials
else:
    import model, plume, materials


def spectrum(temperature,diameter):
    return materials.emission(temperature,diameter)


def vent(site):
    # E11 Pillan-N nominal position. Longitudes positive east here.
    p,q,d=np.radians([site['lat'],-9.3,117.3-site['east']])
    az=np.arctan2(np.sin(d)*np.cos(q),np.cos(p)*np.sin(q)-np.sin(p)*np.cos(q)*np.cos(d))
    theta=np.arccos(np.sin(p)*np.sin(q)+np.cos(p)*np.cos(q)*np.cos(d))
    return float(theta*plume.R),float(np.degrees(az)%360)


def prepare(station='station.json'):
    info=model.prepare(station)
    site=info['site']
    dist,az=vent(site)
    sun=info['ephemeris']['sun']
    spectrum(np.arange(300,1901),sun['diameter']).astype('f').tofile('color.bin')
    with open('solar.txt','a') as f:
        print('',dist,az-site['camera']['az'],file=f)
    plume.density(118.).tofile('plume.bin')
    palette=materials.palette()
    np.array(list(palette.values()),dtype='f').tofile('materials.bin')
    info['color']=dict(region=materials.REGION,sha256=materials.DIGEST,
        source='PIA02501, middle panel, enhanced red/green/violet at ~5 km per pixel. Regional hue prior only.',
        observer='CIE 1931 2 degree, integrated with 5772 K solar spectrum',
        reference='Trumbo et al. arXiv:2212.08783 Fig. 1, nonlocal relative spectra',
        assumed_linear_rgb={k:v.tolist() for k,v in palette.items()})
    info.pop('portrait_camera_deg')
    info.update(scenario='Illustrative daylight during the E11 encounter. Exact time and local morphology unknown.',
        adopted=dict(camera_above_ground_m=1.6,gravity_m_s2=1.796,
        plume_reference_km=118,plume_height_error_km=28,plume_range_km=dist,
        plume_azimuth_deg=az,initial_K=1650,emissivity=.94))
    info['observations'][1]='https://lasp.colorado.edu/mop/files/2018/07/Chapter-8.compressed.pdf'
    info['observations'].append('https://jcgt.org/published/0002/02/01/')
    if station=='near.json':
        info['adopted'].update(offset_right_m=390,offset_forward_m=1490,reference_az_deg=30,
                               nominal_relief_m=440)
        info['observations'][-1]='https://cie.co.at/datatable/cie-1931-colour-matching-functions-2-degree-observer'
        with open('solar.txt','a') as f:
            print(440,390,1490,site['camera']['az']-30,file=f)
    Path('geometry.json').write_text(json.dumps(info,indent=2))
    print(info['adopted'])
    print(spectrum([1050.,1200.,1350.,1500.],sun['diameter']))


if __name__=='__main__':
    import sys
    prepare('near.json' if '--near' in sys.argv else 'station.json')
