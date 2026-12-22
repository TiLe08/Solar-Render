"""Check the sky/terrain separation using the actual first-hit coverage buffer."""
import json,sys,hashlib
from pathlib import Path
import numpy as np
from PIL import Image
from engine.limb import silhouette,altaz
from observations.sky import table

variant=sys.argv[1]
w,h,spp=map(int,sys.argv[2:])
g=json.loads(Path('sky.json').read_text())
p=g['jupiter']
for num,body in [(10,g['sun']),(599,p),*g['moons'].items()]:
    cached=table(501,int(num),g['lat'],g['east'],1.6,g['utc'],False)
    if cached['sha256']!=body['sha256']:
        raise RuntimeError('Observer table mismatch')
name='Io-Jupiter-'+variant
image=Path(name+'.png')
with Image.open(image) as im:
    assert im.size==(w,h)
    im.verify()
m=np.memmap(name+'.raw',mode='r',dtype='f',shape=(h,w,4))
if not np.isfinite(m).all():raise ValueError('Bad renderer output')
terrain=m[:,:,3]>0
skyline=np.where(terrain.any(axis=0),terrain.argmax(axis=0),h)
top,bottom=silhouette(p,6.5,49.5,w,h)
mid=w//2
if np.nanmin(top)<=0 or np.isfinite(bottom[[0,-1]]).any():
    raise ValueError('Cropped disk')
tip_el,az=altaz(g['ray'])
focal=w/(2*np.tan(np.deg2rad(49.5/2)))
def row(el):
    return h/2-focal*np.tan(np.deg2rad(el-6.5))
tip=row(tip_el)
limb=row(g['lower_limb_deg'])
if abs(np.mean(bottom[mid-1:mid+1])-limb)>.01:
    raise ValueError('Analytical limb checks disagree')
if abs(az-p['az'])>2e-6 or abs(g['gap_deg']-g['gap_requested_deg'])>2e-6:
    raise ValueError('Alignment error')
if abs(skyline[mid-1:mid+1].min()-tip)>3:
    raise ValueError('Projected peak disagrees with renderer')
clear=skyline-np.ceil(bottom)
minimum=int(np.nanmin(clear))
if minimum<1:raise ValueError('Disk touches terrain. Increase gap.')
info=dict(image=image.name,pixels=[w,h],variant=variant,hfov_deg=49.5,pitch_deg=6.5,samples_per_pixel=spp,
          observer_height_m=1.6,horizontal_distance_m=np.hypot(*g['ray'][:2]),tip_y_px=tip,limb_y_px=limb,
          projected_center_gap_px=tip-limb,minimum_clear_rows_at_column_centers=minimum,
          predicted_gap_deg=g['gap_deg'],sky=g,sha256=hashlib.sha256(image.read_bytes()).hexdigest(),
          sources=json.loads(Path('sources.json').read_text()),
          limitations=['Model only. The 5 km peak is preliminary and the location is nominal.',
                       'The spire profile preserves the earlier illustration. The clear profile uses the approximate 81 x 33 km footprint. Neither is surveyed topography.',
                       'January OPAL cloud maps, modeled local color, deposits, blocks and exposure.',
                       'Clearance is geometric. Faint scattered light is excluded.'])
Path(name+'.json').write_text(json.dumps(info,indent=2))
print(name,'gap in degrees',g['gap_deg'],'center pixels',tip-limb,'minimum clear rows',minimum)
