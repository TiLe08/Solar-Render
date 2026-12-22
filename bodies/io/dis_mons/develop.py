import sys,numpy as np
from PIL import Image
from scipy.ndimage import gaussian_filter
w=int(sys.argv[1])
a=np.fromfile(sys.argv[2],dtype='f').reshape(-1,w,4)
m=a[:,:,3]
print('mask',m.mean(), 'top',np.where(m>0.15)[0].min(), np.argmin(np.argmax(m>.15,axis=0)))
a=np.maximum(0,a[:,:,:3])
print('max',a.max())
# Relative intensity, fixed exposure, lens spread, smoothly rolled highlights
# Only the wide, low-energy point spread tails are band-limited.
# Preserve native samples in the 96.6 percent direct component.
h=a.shape[0]
def spread(sigma,step):
 if w%step or h%step or sigma<step:return gaussian_filter(a,(sigma,sigma,0))
 small=a.reshape(h//step,step,w//step,step,3).mean(axis=(1,3))
 blur=gaussian_filter(small,(sigma/step,sigma/step,0))
 return np.stack([np.asarray(Image.fromarray(blur[:,:,i]).resize((w,h),Image.Resampling.BILINEAR)) for i in range(3)],axis=2)
halo=spread(w*.003,4)*.026+spread(w*.012,8)*.008
a=.966*a+halo+.00019
a*=float(sys.argv[3])
x=a@np.array([.213,.715,.072],dtype='f')
y=x/(1+x**1.25)**.8
a*= (y/np.maximum(x,1e-8))[:,:,None]
a=np.where(a<.0031308,12.92*a,1.055*np.power(a,1/2.4)-.055)
a+=np.random.default_rng(42).normal(0,.0016,(*x.shape,1))
Image.fromarray(np.uint8(np.clip(a*255+.5,0,255))).save(sys.argv[4])
