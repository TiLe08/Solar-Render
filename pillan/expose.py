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
# Ground scene uses optical blur and pixel integration before display mapping.
ground=len(sys.argv)>6 and sys.argv[6]=='photopic'
if ground:
    from PIL import ImageCms
    width=int(sys.argv[5])
    height=width*h//w
    x=.964*a+.022*blur(.00072,2)+.010*blur(.0044,8)+.004*blur(.017,16)
    del a
    def sensor(c):
        return np.asarray(Image.fromarray(c).resize((width,height),Image.Resampling.BILINEAR))
    x=np.stack([sensor(c) for c in x.transpose(2,0,1)],axis=2)*float(sys.argv[3])
    # Shared neutral shoulder. Retain the ratios of unsaturated midtones.
    Y=x@np.array([.2126,.7152,.0722],dtype='f')
    channel=x/(1+x**1.25)**.8
    hue=x/(1+np.maximum(Y,.2*x.max(axis=2))**1.25)[:,:,None]**.8
    blend=(.79*np.exp(-1.65*x.max(axis=2)))[:,:,None]
    x=channel+(hue-channel)*blend
    # Roll very bright patches toward white as the display runs out of gamut.
    x+=((1-np.exp(-np.maximum(0,Y-1.6)*.17))*.58)[:,:,None]*(1-x)
    x=np.maximum(0,x-.0007)
    x=np.where(x<.0031308,12.92*x,1.055*x**(1/2.4)-.055)
    x+=np.random.default_rng(42).normal(0,.0013,(height,width,1))
    im=Image.fromarray(np.uint8(np.clip(x*255+.5,0,255)))
    im.save(sys.argv[4],icc_profile=ImageCms.ImageCmsProfile(ImageCms.createProfile('sRGB')).tobytes())
    sys.exit(0)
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
