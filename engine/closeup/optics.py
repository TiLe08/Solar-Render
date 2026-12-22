"""Finite energy diffraction approximation for high-contrast camera exposures."""
import numpy as np
from scipy.signal import fftconvolve

def aperture(field):
    h,w,_=field.shape
    excess=np.maximum(0,field-15)
    if excess.max()<=0:return field
    r=int(.205*w)
    y,x=(np.mgrid[-r:r+1,-r:r+1].astype('f')*(1000/w))
    s=np.hypot(x,y)
    # Approximate envelope of three diffraction axes for a hexagonal pupil.
    kernel=np.zeros_like(s)
    for angle in np.linspace(.22,.22+np.pi,3,endpoint=False):
        across=x*np.sin(angle)-y*np.cos(angle)
        kernel+=np.exp(-(across/(.37+.003*s))**2)/(1+(s/6)**1.89)
    kernel*=np.maximum(0,1-s/r*w/1000)**2
    kernel*=.003/kernel.sum()
    return field-.003*excess+np.maximum(0,fftconvolve(excess,kernel[:,:,None],mode="same",axes=(0,1)))
