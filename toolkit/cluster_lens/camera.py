"""Virtual space camera. Fraunhofer pupil, blur, count statistics and display."""
import numpy as np
from scipy import fft, ndimage, signal

BANDS=[950,720,510]

def psf(pixel,nm,diameter=2.4):
    # Resample polychromatic PSF at 3x detector sampling, integrate pixels.
    n=2048
    u=(np.arange(n,dtype='f')-n//2)/(n/7.)
    y,x=np.meshgrid(u,u,indexing='ij')
    rad=np.hypot(x,y)
    a=.305
    obstruction=np.minimum(abs(x*np.cos(a)+y*np.sin(a)),abs(y*np.cos(a)-x*np.sin(a)))
    pupil=((rad<.5)&(rad>.162)&(obstruction>.007)).astype('f')
    power=abs(fft.fftshift(fft.fft2(pupil)))**2
    m=min(280,round(6/pixel))*2+1
    t=(np.arange(3*m)-(3*m)//2)*pixel/3
    grid=np.array(np.meshgrid(t,t,indexing='ij'))
    p=np.zeros((3*m,3*m),'f')
    for f in np.linspace(.855,1.145,27):
        scale=206264.806*nm*1e-9*f/diameter/7
        p+=ndimage.map_coordinates(power,n//2+grid/scale,order=1)/scale**2
    p=ndimage.gaussian_filter(p,.012*3/pixel)
    p=p.reshape(m,3,m,3).sum((1,3))
    # Apodize the far wings to prevent square cutoffs on diffraction spikes.
    v=np.linspace(-1.,1.,m)
    edge=np.clip((np.hypot(v[:,None],v)-.78)/.22,0,1)
    p*=.5+.5*np.cos(np.pi*edge)
    return p/p.sum()

def expose(img,points,pixel,seed):
    h,w,_=img.shape
    rng=np.random.default_rng(seed)
    for x,y,f,c in points:
        u,v=(w-1)/2+x/pixel,(h-1)/2+y/pixel
        i,j=int(np.floor(u)),int(np.floor(v))
        if i<0 or j<0 or i+1>=w or j+1>=h: continue
        for k in (i,i+1):
            for l in (j,j+1):
                img[l,k]+=np.asarray(c)*f*(1-abs(u-k))*(1-abs(v-l))/pixel**2
    for i,nm in enumerate(BANDS):
        ker=psf(pixel,nm)
        print('convolving',nm,flush=True)
        # Double precision avoids false patterns near very bright stars.
        a=signal.oaconvolve(img[:,:,i].astype('d'),ker.astype('d'),mode='same')
        sky=[.158,.103,.071][i]
        gain=[6.1e6,8.2e6,6.6e6][i]*pixel**2
        noisy=(rng.poisson((a.clip(0)+sky)*gain)-sky*gain+rng.normal(0,2,a.shape))/gain
        img[:,:,i]=noisy

def develop(a):
    a=ndimage.gaussian_filter(a,(.76,.76,0))
    a=a*np.array([1.02,1.,1.16],'f')
    avg=a.mean(axis=-1,keepdims=True)
    a=avg+1.29*ndimage.gaussian_filter(a-avg,(.86,.86,0))
    a=np.arcsinh(np.maximum(a,-.007)*44)/6.03
    a+=np.array([.038,.044,.063],'f')
    return np.uint8(np.clip(a*255+.5,0,255))
