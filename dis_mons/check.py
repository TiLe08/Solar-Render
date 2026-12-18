import json, math, numpy as np, hashlib
from pathlib import Path
from PIL import Image
g=json.load(open("sky.json"))
for b in (g['jupiter'],g['sun'],*g['moons'].values()):
    response=json.load(open(Path(__file__).resolve().parents[1]/'data'/'horizons'/b['source']))['result']
    assert hashlib.sha256(response.encode()).hexdigest()==b['sha256']
    assert '319.9836388, 70.8497212' in response
w,h=3840,2400
D=math.hypot(*g['ray'][:2])
f=.5*w/math.tan(math.radians(31))
def project(az,el):
    a,e=map(math.radians,[az-g['jupiter']['az'],el])
    t=math.radians(7)
    x,y,z=math.sin(a)*math.cos(e),math.cos(a)*math.cos(e),math.sin(e)
    r=f/(y*math.cos(t)+z*math.sin(t))
    return np.array([w/2+x*r,h/2-(z*math.cos(t)-y*math.sin(t))*r])
cent=project(g['jupiter']['az'],g['jupiter']['el'])
tip=project(math.degrees(math.atan2(*g['ray'][:2]))%360,math.degrees(math.atan2(g['ray'][2],D)))
print('Jupiter',cent,'nominal summit',tip,'residual px',np.linalg.norm(cent-tip))
assert np.linalg.norm(cent-tip)<.001
raw=np.memmap('improved.raw',mode='r',dtype='f',shape=(h,w,4))
assert np.isfinite(raw).all()
m=raw[:,:,3]
y=np.nonzero(m.max(1)>0)[0][0]
xx=np.where(m[y]>0)[0]
print('First terrain pixel',xx,y,m[y,xx])
assert abs(np.mean(xx)+.5-cent[0])<1.6 and abs(y-cent[1])<2
assert Image.open("Io-Dis-Mons-v2.png").size==(w,h)
info=dict(render='Io-Dis-Mons-v2.png',time=g['utc'],projection='rectilinear, pixel coordinates from upper left image edge',pixels=[w,h],horizontal_fov_deg=62,pitch_deg=7,azimuth_deg=g['jupiter']['az'],camera_height_m=1.6,samples_per_pixel=12,nominal_footprint_range_m=D,jupiter_center_px=cent.tolist(),summit_px=tip.tolist(),first_terrain_row_zero_based=int(y),first_terrain_columns_zero_based=xx.tolist(),center_error_px=float(np.linalg.norm(tip-cent)),europa_px=project(g['moons']['502']['az'],g['moons']['502']['el']).tolist(),data=json.load(open('sources.json')),geometry=g)
info['limitations']=['The 5 km height and nominal Dis Mons location from Ravine et al. Table 3 are approximate. Camera precision describes the model only.','Shape constrained by shadow in PIA26484. Local terrain and rocks are procedural. No survey DEM.','Cloud maps from 5-6 January 2024. The exposure and color model are approximate. No local plume, aurora, dust veil or visible rings modeled.']
info['image_sha256']=hashlib.sha256(Path('Io-Dis-Mons-v2.png').read_bytes()).hexdigest()
Path('Io-Dis-Mons-v2.json').write_text(json.dumps(info,indent=2))
