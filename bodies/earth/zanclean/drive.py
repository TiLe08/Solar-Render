"""One fixed camera and one end-Messinian overspill scenario."""
import math,json
import numpy as np
from pathlib import Path
if __package__:
    from .survey import ROOT,geo,rim,origin,profile
else:
    from survey import ROOT,geo,rim,origin,profile
import subprocess,sys,hashlib
from PIL import Image, PngImagePlugin

station = 2
cam_u, bank_v = rim[station]
cam_v=bank_v-1.42
bearing=155+44.5
pitch=-11.6
hfov=58
latitude=geo(cam_u,cam_v)[1]
hour=8.5
declination=9.
g=9.81
def solar():
    p,h,d=np.radians([latitude,15*(hour-12),declination])
    s,c=math.sin,math.cos
    E=-c(d)*s(h)
    N=c(p)*s(d)-s(p)*c(d)*c(h)
    Z=s(p)*s(d)+c(p)*c(d)*c(h)
    return math.degrees(math.atan2(E,N))%360,math.degrees(math.asin(Z))

def config(w,spp):
    az,el=solar()
    return dict(model='Hypothetical subaerial cataract during the Zanclean reflooding, circa 5.33 Ma',
        site='Noto Canyon, north rim, present map registration',
        lon_lat_deg=geo(cam_u,cam_v).tolist(),origin_lon_lat=origin.tolist(),
        map_control='survey.json, Fig. 4 picks. Horizontal uncertainty at least hundreds of metres',
        uv_m=[cam_u,cam_v],eye_m=1.65,azimuth_deg=bearing,pitch_deg=pitch,hfov_deg=hfov,
        width=w,height=round(w*5/8),samples=spp,solar_hour=hour,solar_declination_deg=declination,
        solar_azimuth_deg=az,solar_altitude_deg=el,hydraulics='Idealized central spillway, steady launch into air. Not CFD.',
        nominal_speed_m_s=31.,nominal_depth_m=39.,transverse_limits_m=[-1160.,2630.],gravity_m_s2=g)

def args(e):
    return [e['width'],e['height'],e['samples'],*e['uv_m'],e['eye_m'],e['azimuth_deg']-155,
            e['pitch_deg'],e['hfov_deg'],e['solar_azimuth_deg']-65,e['solar_altitude_deg'],
            e['nominal_speed_m_s'],e['nominal_depth_m'],*e['transverse_limits_m'],g,
            len(rim),*rim.ravel(),len(profile),*profile.ravel()]

def finish(name, e):
    h,w=e['height'],e['width']
    a=np.fromfile(name+'.rgb',dtype='f').reshape(h,w,3)
    if not np.isfinite(a).all():raise ValueError('invalid radiance')
    print('radiance',np.percentile(a,[.1,10,50,90,99.9]))
    sys.path.insert(0,str(ROOT.parent/'devonian'))
    from make import optics
    # Preserve small rock edges and foam highlights under sensor integration.
    # A narrower point-spread core plus a small defocused halo.
    core=a.copy()
    optics(core,w, .79)
    optics(a,w)
    a=.81*core+.19*a
    a=np.maximum(a*.99,0)
    a=(a*(1.89*a+.077))/(a*(1.60*a+.758)+.264)
    a=np.where(a<.0031308,12.92*a,1.055*a**(1/2.4)-.055)
    a+=np.random.default_rng(952).normal(0,.0056,(h,w,1)).astype('f')
    info=PngImagePlugin.PngInfo()
    info.add(b'sRGB',b'\x00')
    info.add_text('Description','Solar Render | Noto Canyon | Zanclean megaflood scenario based on seismic and bathymetric figure picks')
    Image.fromarray(np.uint8(np.clip(a*255+.5,0,255))).save(name+'.png',pnginfo=info)
    e['sha256']=hashlib.sha256(Path(name+'.png').read_bytes()).hexdigest()
    Path(name+'.json').write_text(json.dumps(e,indent=2)+'\n')

def run(name,w,spp):
    if not (64<=w<=8192 and 1<=spp<=128):raise ValueError('invalid size')
    e=config(w,spp)
    cmd=[str(ROOT/'flood'),name+'.rgb']
    log=subprocess.run(cmd,input=' '.join(map(str,args(e))),capture_output=False,stdout=subprocess.PIPE,text=True,check=True)
    e.update(json.loads(log.stdout))
    print(e)
    finish(name,e)
if __name__=='__main__':run(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
