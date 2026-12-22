"""Finite-mass lens components. Angular coordinates in arcsec, +y down."""
from pathlib import Path
import ctypes
from functools import lru_cache
import numpy as np
from scipy.integrate import quad
from scipy.optimize import root
from scipy.ndimage import minimum_filter

C, AS = 299792.458, 180*3600/np.pi
G = 4.30091e-6  # kpc (km/s)^2/Msun

@lru_cache(None)
def chi(z):
    return C/70 * quad(lambda t: (.3*(1+t)**3+.7)**-.5, 0, z)[0]

class Lens:
    def __init__(self,z,zref,masses,tidal):
        self.z,self.zref=z,zref
        self.d=chi(z)/(1+z)
        self.beta_ref=1-chi(z)/chi(zref)
        self.kpc=self.d*1000/AS
        # input x,y [arcsec], core, cut [kpc], velocity parameter [km/s]
        self.m=np.array(masses,dtype='d',order='C')
        if self.m.ndim!=2 or self.m.shape[1]!=5 or not np.isfinite(self.m).all():
            raise ValueError('expected rows of five finite mass parameters')
        if not (zref>z>0 and np.all(self.m[:,2]>0) and
                np.all(self.m[:,3]>self.m[:,2]) and np.all(self.m[:,4]>0)):
            raise ValueError('invalid mass components or plane ordering')
        self.mass=np.pi/G*self.m[:,4]**2*(self.m[:,3]-self.m[:,2])
        self.m[:,2:4]/=self.kpc
        self.m[:,4]=4*np.pi*AS*(self.m[:,4]/C)**2*self.beta_ref
        k,g,h=tidal
        self.ext=np.array([[k+g,h],[h,k-g]],dtype='d')
    def scale(self,z):
        return max(0,1-chi(self.z)/chi(z))/self.beta_ref if z>self.z else 0.
    def terms(self,t):
        """Independent scalar evaluation of alpha, lens Jacobian and potential."""
        d=np.asarray(t)-self.m[:,:2]
        r2=np.sum(d*d,axis=1)
        alpha=self.ext@t
        jac=np.eye(2)-self.ext
        psi=.5*np.dot(t,alpha)
        for a,b in [(self.m[:,2],self.m[:,4]),(self.m[:,3],-self.m[:,4])]:
            u=np.sqrt(r2+a*a)
            f=b/(u+a)
            alpha=alpha+f@d
            jac-=np.eye(2)*f.sum()-d.T@((f/u/(u+a))[:,None]*d)
            psi+=b@(u-a-a*np.log((u+a)/(2*a)))
        return alpha,jac,psi
    def grid(self,w,h,pixel):
        f=ctypes.CDLL(str(Path(__file__).with_name('field.so'))).grid
        arr=np.ctypeslib.ndpointer(dtype='d',flags='C_CONTIGUOUS')
        f.argtypes=[ctypes.c_int,ctypes.c_int,ctypes.c_double,arr,ctypes.c_int,arr,arr,arr]
        f.restype=None
        a=np.empty((2,h,w),'d')
        f(w,h,pixel,self.m,len(self.m),self.ext.ravel()[[0,1,3]],*a)
        return a
    def solve(self,source,ds=.1,span=104):
        n=int(span/ds)//2*2+1
        a,b=self.grid(n,n,ds)
        v=(np.arange(n)-n//2)*ds
        u=v[None,:]-a-source[0]
        w=v[:,None]-b-source[1]
        r=u*u+w*w
        j,i=np.where((minimum_filter(r,3)==r)&(r<1.0))
        starts=list(zip(v[i],v[j]))+list(self.m[:,:2])
        images=[]
        for s in starts:
            sol=root(lambda t:t-self.terms(t)[0]-source,s,tol=1e-11)
            t=sol.x
            if np.linalg.norm(sol.fun)>1e-8 or any(np.linalg.norm(t-p[:2])<1e-5 for p in images):
                continue
            alpha,J,psi=self.terms(t)
            days=(1+self.z)*self.d/self.beta_ref*3.085677581e19/C/86400/AS**2
            images.append([*t,1/np.linalg.det(J),days*(.5*alpha@alpha-psi)])
        if not images:
            raise ValueError("No image roots found. Enlarge the search grid.")
        images=np.array(sorted(images,key=lambda p:-abs(p[2])))
        images[:,3]-=images[:,3].min()
        return images
    def critical(self,z,n=1201,pix=.1):
        a,b=self.grid(n,n,pix)*self.scale(z)
        xy,xx=np.gradient(a,pix)
        yy,yx=np.gradient(b,pix)
        eig=1-(xx+yy+np.hypot(xx-yy,xy+yx))/2
        return eig,np.sqrt(np.count_nonzero(eig<0)/np.pi)*pix

def population(config):
    rng=np.random.default_rng(config['seed'])
    galaxies=[]
    for x,y,lum,angle,q in config['giants']:
        galaxies.append([x,y,lum,angle,q])
    for j in range(config['members']):
        for _ in range(100):
            m=rng.choice(len(config['giants']),p=config.get('member_weights'))
            pos=config['giants'][m][:2]+rng.normal(size=2)*rng.uniform(10,38)
            if np.min(np.linalg.norm(np.array(galaxies)[:,:2]-pos,axis=1))>1.25: break
        lum=10**rng.uniform(-1.85,.29)
        galaxies.append([*pos,lum,rng.uniform(0,np.pi),rng.uniform(.43,.98)])
    masses=list(config['halos'])
    for j,(x,y,L,pa,q) in enumerate(galaxies):
        masses.append([x,y,.18*L**.5,32*L**.5,166*L**.25])
    return Lens(config['z_lens'],config['z_quasar'],masses,config['tidal']),galaxies
