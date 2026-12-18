import numpy as np,sys
from scipy.ndimage import gaussian_filter
from PIL import Image
w=int(sys.argv[1])
a=np.fromfile(sys.argv[2],dtype='f').reshape(-1,w,3)
if not np.isfinite(a).all():raise ValueError("Nonfinite radiance")
h=len(a)
def blur(scale,factor):
    m=a.reshape(h//factor,factor,w//factor,factor,3).mean(axis=(1,3))
    b=gaussian_filter(m,(w*scale/factor,w*scale/factor,0))
    return np.stack([np.asarray(Image.fromarray(c).resize((w,h),Image.Resampling.BILINEAR)) for c in b.transpose(2,0,1)],axis=2)
x=a*.957+.021*blur(.0015,2)+.014*blur(.008,8)+.008*blur(.034,16)
x*=float(sys.argv[3])
# Preserve dark material variations while compressing high red radiance.
x=x/(1+x**1.13)**(1/1.13)
x=np.maximum(0,(x-np.minimum(.017,x*.31)))
x=np.maximum(0,(x-.003)*1.012)
x=np.where(x<.0031308,12.92*x,1.055*x**(1/2.4)-.055)
x+=np.random.default_rng(42).normal(0,.002,(h,w,1))
im=Image.fromarray(np.uint8(np.clip(x*255+.5,0,255)))
if len(sys.argv)>5:im=im.resize((int(sys.argv[5]),int(sys.argv[5])*h//w),Image.Resampling.LANCZOS)
im.save(sys.argv[4])
