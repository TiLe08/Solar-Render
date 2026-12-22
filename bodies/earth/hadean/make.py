"""Generate paired Hadean summit views, including a separate geometry record."""
from orbit import *
from bodies.io.pillan.materials import emission
from scipy.ndimage import gaussian_filter
from PIL import Image, PngImagePlugin
from pathlib import Path
import subprocess,hashlib
ROOT=Path(__file__).resolve().parent

def render(prefix,width,spp):
    if not (320<=width<=8192 and 1<=spp<=128):
        raise ValueError('Use width 320 to 8192 and 1 to 128 samples per pixel')
    profile=prefix+'-skyline.txt'
    with open(profile,'w') as f:
        subprocess.run([str(ROOT/'summit')],stdout=f,check=True)
    e=choose(np.loadtxt(profile),width)
    print(e['clearance_deg'],e['hour'],flush=True)
    e.update(samples_per_pixel=spp,terrain='Synthetic volcanic summit. Cloud surfaces and optical conditions assumed.')
    args=[width,e['height'],spp,e['camera']['el'],e['camera']['hfov'],*e['moon'],*e['light'],
          e['diameter'],*THIN['tau'],*DEEP['tau']]
    args.extend((emission(np.arange(600,1601),.533)*40000).flatten())
    args.extend(np.stack([APP,TRUE,AIR],axis=1).flatten())
    Path(prefix+'.json').write_text(json.dumps(e,indent=2))
    subprocess.run([str(ROOT/'summit'),prefix+'.rgb'],input=' '.join(map(str,args)),text=True,check=True)
    develop(prefix)

def develop(prefix):
    record=Path(prefix+'.json')
    e=json.loads(record.read_text())
    w,h=e['width'],e['height']
    data=np.memmap(prefix+'.rgb',mode='r',dtype='f',shape=(h,w,2,3))
    if not np.isfinite(data).all():raise ValueError("Nonfinite radiance")
    e['images']={}
    for i,tag in enumerate(['Moonrise','Deep-air']):
        a=data[:,:,i].copy()
        a=np.maximum(a,0)
        # Diffuse lens scatter in scene-linear light.
        hot=np.minimum(np.maximum(a-96,0),3800)
        for k,r in [(.038,5),(.017,25),(.009,89)]:
            blur=gaussian_filter(hot[::4,::4],sigma=(max(.3,r*w/15360),)*2+(0,))
            for c in range(3):
                a[:,:,c]+=k*np.asarray(Image.fromarray(blur[:,:,c]).resize((w,h),Image.Resampling.BILINEAR))
        a=gaussian_filter(a,(max(.29,.64*w/3840),)*2+(0,))
        y,x=np.ogrid[-h/2:h/2,-w/2:w/2]
        a*=(1-.118*(x*x+y*y)/(w*w/4))[...,None]
        # Smooth photographic shoulder.
        a*=.013
        a=a/(1+a)**.52/(1+np.max(a,axis=2,keepdims=True))**.48
        a=np.where(a<.0031308,12.92*a,1.055*a**(1/2.4)-.055)
        a+=np.random.default_rng(42).normal(0,.0036,(h,w,1)).astype('f')
        im=Image.fromarray(np.uint8(np.clip(a*255+.5,0,255)))
        path=Path(prefix+'-'+tag+'.png')
        meta=PngImagePlugin.PngInfo()
        meta.add(b'sRGB',b'\0')
        meta.add_text('Description','Solar Render | Hadean summit | '+('speculative low column' if not i else '100 bar CO2 datum')+' | synthetic terrain')
        im.save(path,pnginfo=meta)
        e['images'][tag]=hashlib.sha256(path.read_bytes()).hexdigest()
    record.write_text(json.dumps(e,indent=2)+'\n')

if __name__=='__main__':
    if len(sys.argv)==2:develop(sys.argv[1])
    elif len(sys.argv)==4:render(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
    else:sys.exit('Usage: python make.py PREFIX [WIDTH SAMPLES]')
