"""Steady ballistic dust distribution in vent-centric cylindrical coordinates.
Distances in km, time in seconds. No gas dynamics. Deterministic sampling.
"""
import math
import numpy as np

R=1821.6
G=.001796
MU=G*R*R
def vertical_speed(h):
    return math.sqrt(2*MU*(1/R-1/(R+h)))
def trajectories(speed,angle,dt=2.):
    x=np.zeros_like(speed);z=x+R
    u=speed*np.sin(angle);v=speed*np.cos(angle)
    for _ in range(round(1100/dt)):
        a=-MU/(x*x+z*z)**1.5
        u+=.5*dt*x*a;v+=.5*dt*z*a
        x+=dt*u;z+=dt*v
        a=-MU/(x*x+z*z)**1.5
        u+=.5*dt*x*a;v+=.5*dt*z*a
        keep=(x*x+z*z>=R**2)
        if not keep.any():break
        x,z,u,v=(b[keep] for b in (x,z,u,v))
        yield x,z-R

def density(height=140.):
    from scipy.ndimage import gaussian_filter
    rng=np.random.default_rng(970628)
    n=28000
    speed=vertical_speed(height)*np.clip(rng.normal(.973,.026,n),.82,1.012)
    angle=np.where(rng.random(n)<.34,rng.rayleigh(.052,n),rng.rayleigh(.265,n))
    angle=np.minimum(angle,1.15)
    data=np.zeros((400,704))
    for tick,(x,z) in enumerate(trajectories(speed,angle)):
        # Illustrative variations in launch rate over the previous minutes.
        age=2*(tick+1)
        rate=math.exp(.38*math.sin(age/12)+.26*math.sin(age/43)+.13*math.cos(age/4))
        j=np.rint((z+40)*2).astype(int);i=np.rint(x*2).astype(int)
        np.add.at(data,(j,i),rate)
    # Normalize each ring by its circumference and soften the finite vent.
    data/=np.maximum(np.arange(704),1.)
    data=gaussian_filter(data,(1.7,2.4))
    data/=np.sum(data[180])
    return data.astype('f')
if __name__=='__main__':
    density().tofile('plume.bin')
    print('Vertical speed in m/s',1000*vertical_speed(140))
