"""Measure the predicted lunar footprint in a matched pair of developed images."""
if __package__:
    from .orbit import *
else:
    from orbit import *
from PIL import Image
import hashlib

def measure(e, pixels):
    u,v=e['frame']['center_px']
    w,h=e['width'],e['height']
    focal=.5*w/tan(radians(.5*e['camera']['hfov']))
    margin=ceil(focal*radians(e['diameter']))
    y,x=np.mgrid[int(v)-margin:int(v)+margin,int(u)-margin:int(u)+margin]
    pitch=radians(e['camera']['el'])
    dx=(x+.5-w/2)/focal
    up=(h/2-y-.5)/focal
    dy=cos(pitch)-sin(pitch)*up
    dz=sin(pitch)+cos(pitch)*up
    elev=np.degrees(np.arctan2(dz,np.hypot(dx,dy)))
    z=np.radians(np.interp(elev,APP,TRUE))
    az=np.arctan2(dx,dy)
    m=e['moon']
    dot=np.cos(z)*(m[0]*np.sin(az)+m[1]*np.cos(az))+m[2]*np.sin(z)
    rho=np.degrees(np.arccos(np.clip(dot,-1,1)))*2/e['diameter']
    mask=(rho<=1)&(elev>=APP[0])
    def median(sample):
        return np.median(pixels[y[sample],x[sample]],axis=0).tolist()
    center=median(rho<.6)
    above=median((rho>1.12)&(rho<1.38)&(y<v))
    return dict(median_disk_sRGB=center,sky_sRGB=above,red_difference=center[0]-above[0],
                predicted_width_px=int(np.ptp(x[mask])+1),predicted_height_px=int(np.ptp(y[mask])+1))

def check(prefix):
    file=Path(prefix+'.json')
    e=json.loads(file.read_text())
    e['deep_straight_chord']=optical_test(e['geometric_el'])
    profile=Path(prefix+'-skyline.txt')
    g=gap(e,np.loadtxt(profile))
    if abs(g['clearance_deg']-e['clearance_deg'])>1e-6:raise ValueError('Skyline mismatch')
    e['profile_sha256']=hashlib.sha256(profile.read_bytes()).hexdigest()
    e['photometry']={}
    for tag,digest in e['images'].items():
        path=Path(prefix+'-'+tag+'.png')
        if hashlib.sha256(path.read_bytes()).hexdigest()!=digest:raise ValueError(path)
        e['photometry'][tag]=measure(e,np.asarray(Image.open(path)))
    print(e['photometry'])
    if e['photometry']['Moonrise']['red_difference']<25 or abs(e['photometry']['Deep-air']['red_difference'])>12:
        raise ValueError("Check disk contrast")
    file.write_text(json.dumps(e,indent=2)+'\n')

if __name__=='__main__':check(sys.argv[1])
