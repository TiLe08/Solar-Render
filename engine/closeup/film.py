"""Linear radiance to sRGB with broad lens wings and a shoulder on luminance."""
from pathlib import Path
import numpy as np
from PIL import Image, PngImagePlugin
from scipy.ndimage import gaussian_filter

def develop(path, field, exposure, name):
    if not np.all(np.isfinite(field)):
        raise ValueError('Non-finite samples')
    h,w,_=field.shape
    field=np.maximum(field,0)*np.float32(exposure)
    if name=="Enceladus":
        # Camera core in pixel units. Filter before tone compression.
        field=gaussian_filter(field,(.64,.64,0))
    if name=="Sun":
        from .euv import gold
        field=gold(field)
    if name=="Titan":
        from .optics import aperture
        field=aperture(field)
    def spread(fraction,step):
        step=min(step,max(1,int(fraction*w)))
        while h%step or w%step:
            step-=1
        small=field.reshape(h//step,step,w//step,step,3).mean(axis=(1,3))
        b=gaussian_filter(small,(fraction*w/step,fraction*w/step,0))
        return np.stack([np.asarray(Image.fromarray(c).resize((w,h),Image.Resampling.BILINEAR)) for c in b.transpose(2,0,1)],2)
    img=.943*field+.034*spread(.0015,4)+.016*spread(.006,8)+.007*spread(.029,16) if name!='Titan' else .952*field+.032*spread(.0015,4)+.012*spread(.006,8)+.002*spread(.017,16)+.002*spread(.047,16)
    if not np.all(np.isfinite(img)) or img.min()<0:raise ValueError("Invalid radiance after optical model")
    y=img@np.array([.213,.715,.072],np.float32)
    img/=(1+y[:,:,None]**1.32)**(1/1.32)
    if name=="Titan":
        hot=np.clip((np.log10(1+y)-.75)/2.3,0,1)[:,:,None]
        img=img*(1.-hot)+hot
    img=np.where(img<.0031308,12.92*img,1.055*img**(1/2.4)-.055)
    img+=np.random.default_rng(9541).normal(0,.00155,(h,w,1)).astype('f')
    info=PngImagePlugin.PngInfo()
    info.add_text('Description',name+' | Solar Render. Simulated scene. See Viewpoints.md for assumptions.')
    Image.fromarray(np.uint8(np.clip(255*img+.5,0,255))).save(Path(path),pnginfo=info,compress_level=3)
    print(name, w,h,'black or near black',round(float((y<.00015).mean()),4),'clipped RGB',round(float((img.min(axis=2)>1).mean()),6),flush=True)
