"""Surface brightness in relative observed flux per square arcsecond."""
import numpy as np
from scipy.special import gamma, gammaincinv
from scipy.ndimage import map_coordinates

def sersic(r,n,q,re):
    b=gammaincinv(2*n,.5)
    return b**(2*n)/(2*np.pi*q*n*gamma(2*n)*re**2)*np.exp(-b*r**(1/n))

def flux(mag):
    return 10**(.4*(20-mag))

class Plane:
    """Cull source stamps against exact min/max of mapped ray tiles."""
    def __init__(self,img,x,y):
        self.img=img.reshape(-1,3)
        self.x,self.y=x.ravel(),y.ravel()
        h,w=x.shape
        self.t=32
        self.cols=w//self.t
        assert h%self.t==0 and w%self.t==0
        self.offset=(np.arange(self.t)[:,None]*w+np.arange(self.t)).ravel()
        self.w=w
        self.bounds=[]
        for z in [x,y]:
            u=z.reshape(h//self.t,self.t,w//self.t,self.t)
            self.bounds.extend([u.min((1,3)).ravel(),u.max((1,3)).ravel()])

    def rays(self,x,y,size):
        a,b,c,d=self.bounds
        tiles,=np.where((a<x+size)&(b>x-size)&(c<y+size)&(d>y-size))
        for t in range(0,len(tiles),300):
            j,i=divmod(tiles[t:t+300],self.cols)
            k=(((j*self.w+i)*self.t)[:,None]+self.offset).ravel()
            dx,dy=self.x[k]-x,self.y[k]-y
            m=dx*dx+dy*dy<size*size
            yield k[m],dx[m],dy[m]

    def galaxy(self,seed,x,y,re,q,pa,mag,rgb,kind='disk'):
        rng=np.random.default_rng(seed)
        cos,sin=np.cos(pa),np.sin(pa)
        total=flux(mag)
        color=np.array(rgb,'f')
        early=kind in ('spheroid','giant','envelope')
        n={'giant':4.5,'envelope':1.18,'spheroid':rng.uniform(2,4.2)}.get(kind,1.)
        size=re*(10 if early else 5.4)
        if not early:
            twist=rng.uniform(3.2,6.)*rng.choice([-1,1])
            arms=rng.choice([1,2,2,2,3,4])
            phi=rng.uniform(0,6.28)
            bulge=rng.uniform(.04,.28) if kind=='disk' else .035
            contrast=rng.uniform(.22,.96) if kind=='disk' else .22
            # Fixed texture and cloud positions in the source plane, shared by every image.
            noise=rng.standard_normal((256,256),dtype='f')
            clouds=[]
            for _ in range(36 if kind=='host' else 13):
                r=rng.gamma(2,.52)
                a=(rng.integers(arms)*2*np.pi+phi)/arms+twist*np.log(.46+r)+rng.normal(0,.29)
                clouds.append((r*np.cos(a),r*np.sin(a),rng.uniform(.025,.107),rng.uniform(.09,.89)))
        asym=rng.uniform(-.07,.07)
        for k,dx,dy in self.rays(x,y,size):
            a=(dx*cos+dy*sin)/re
            b=(dy*cos-dx*sin)/(q*re)
            r=np.hypot(a,b)
            if early:
                # Small centroid drift and isophote twist.
                r=np.hypot(a+.05*b*np.log1p(r),b+asym*r/(1+r))
                val=sersic(r,n,q,re)*total
                grad=np.clip(np.log(.16+r),-1.6,2.)*.065
                rgb=val[:,None]*color*(1+grad[:,None]*np.array([-.6,.15,1.3],'f'))
            else:
                f=0.
                for s,t in [(1.8,.47),(4.5,.32),(11,.24),(24,.17),(49,.14),(101,.1)]:
                    f+=t*map_coordinates(noise,[s*a+111,s*b+127],order=1,mode='wrap')
                angle=np.arctan2(b,a)+.16*f
                phase=arms*(angle-twist*np.log(.46+r))-phi
                structure=np.exp(contrast*np.cos(phase)+(.88 if kind=='disk' else 1.23)*f)
                dust=np.exp(-.6*(np.cos(phase+.75)+1)*np.exp(-r)*np.exp(.85*f))
                disk=sersic(r,1,q,re)*(1-bulge)*structure*.86
                for cx,cy,w,bri in clouds:
                    disk+=bri/(q*re**2)*np.exp(-.5*((a-cx)**2+(b-cy)**2)/w**2)
                center=sersic(np.hypot(a,b*q/.83)/.25,2,.83,.25*re)*bulge
                rgb=total*color*(disk[:,None]*dust[:,None]**np.array([.54,1.,1.65],'f')+
                      center[:,None]*np.array([1.54,1.,.61],'f'))
            taper=np.clip((1-np.hypot(dx,dy)/size)*5,0,1)
            self.img[k]+=rgb*taper[:,None]

def members(plane,gals,seed,n_giants=3):
    rng=np.random.default_rng(seed+93)
    # Extended intracluster starlight follows the main pair.
    for j,(x,y,L,pa,q) in enumerate(gals[:min(2,n_giants)]):
        plane.galaxy(seed+998+j,x,y,10+L,.57,pa,18.55+.45*j,[1.34,1.,.71],'envelope')
    for i,(x,y,L,pa,q) in enumerate(gals):
        giant=i<n_giants
        disk=not giant and rng.random()<.14 and q<.88
        mag=20.24-2.5*np.log10(L)
        re=(.66*L**.54 if not disk else .83*L**.31)*rng.uniform(.74,1.29)
        c=rng.uniform(.88,1.18)
        color=[1.60*c,1.,.54/c] if not disk else [1.12,1.,.84]
        plane.galaxy(seed+i,x,y,re,q,pa,mag,color,'giant' if giant else 'disk' if disk else 'spheroid')
        if giant:
            plane.galaxy(seed+500+i,x,y,re*4.6,.68,pa+.24,mag+.85,[1.34,1.,.67],'envelope')

def field(plane,z,seed,count):
    rng=np.random.default_rng(seed)
    for i in range(count):
        x,y=rng.uniform([-53,-44],[53,44])
        mag=29.04+np.log10(rng.uniform(.0028,1))/.338
        q=rng.uniform(.22,.96)
        early=rng.random()<.19
        re=.215*(flux(mag)/flux(25))**.21*rng.lognormal(0,.46)/(1+z*.13)
        c=rng.normal(.045,.32) if not early else rng.normal(.51,.17)
        blue=np.exp(-c)*np.exp(-max(z-3.1,0)*1.05)
        plane.galaxy(seed+i,x,y,re,q,rng.uniform(0,np.pi),mag,[np.exp(c),1,blue],
                     'spheroid' if early else 'disk' if z<1.6 else 'irregular')
