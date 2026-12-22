"""One fixed lunar orbit, two explicit CO2 columns. Distances in km."""
import sys
import json
from pathlib import Path
from math import *
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[3]))
from bodies.earth.devonian.epoch import angles, norm
from observations.sky import direction
from engine.framing import disk

R=6371.
D=9*R
HEIGHT=8.
RM=1737.4
# CO2 cross section near 532 nm and inverse fourth power approximation.
TAU=1e5/(9.81*.044)*6.02214e23*1.332e-30*(532/np.array([650,550,450]))**4
def column(base,temp,lapse):
    top=temp-HEIGHT*lapse
    p=base*(top/temp)**(9.81*44/(8.314*lapse))
    return dict(base_bar=base,base_K=temp,lapse_K_km=lapse,summit_K=top,
                summit_bar=p,scale_km=8.314*top/(44*9.81),tau=(TAU*p).tolist())
THIN=column(2.2,345,8)
DEEP=column(100,500,7)
def ray_table():
    """Concentric homogeneous shells, Bouguer invariant n r cos(h)."""
    r0=R+HEIGHT+.0016
    z=np.geomspace(.00001,140,1100)
    z=np.r_[0,z]
    mid=(z[:-1]+z[1:])*.5
    scale=THIN['scale_km']
    rho=np.exp(-mid/scale)
    eta=.00045*THIN['summit_bar']*273.15/THIN['summit_K']
    n=1+eta*rho
    angles=np.linspace(.05,16,600)
    b=r0*(1+eta)*np.cos(np.radians(angles[:,None]))
    s=b/n
    r=r0+z
    da=np.arccos(s/r[1:])-np.arccos(s/r[:-1])
    path=np.sqrt(r[1:]**2-s*s)-np.sqrt(r[:-1]**2-s*s)
    bend=np.rad2deg(da.sum(axis=1)+np.arcsin(b[:,0]/r[-1]))+angles-90
    return angles,angles-bend,path@rho/scale
APP,TRUE,AIR=ray_table()
def optical_test(h):
    """Approximate straight chord through the thick column, ignoring ducting."""
    r=R+HEIGHT
    d=np.linspace(0,2000,20001)
    z=np.sqrt(r*r+d*d+2*r*d*sin(radians(h)))-r
    mass=np.trapezoid(np.exp(-z/DEEP['scale_km']),d)/DEEP['scale_km']
    return dict(airmass=mass,transmission=np.exp(-mass*np.array(DEEP['tau'])).tolist())

def scenario(hour, width=3840):
    # Circular, near equatorial satellite. Equinox, Earth fixed at one orbital phase.
    lat=-18.
    s,p,L,i,node=map(radians,[hour,lat,170.5,10,90])
    E=np.array([-sin(s),cos(s),0])
    N=np.array([-sin(p)*cos(s),-sin(p)*sin(s),cos(p)])
    up=np.cross(E,N)
    enu=np.array([E,N,up])
    b=atan(tan(i)*sin(L-node))
    m=D*(enu@[cos(b)*cos(L),cos(b)*sin(L),sin(b)])
    solar=enu[:,0]*149597871
    site=np.array([0,0,R+HEIGHT+.0016])
    r=float(np.linalg.norm(m-site))
    moon=norm(m-site)
    light=norm(solar-m)
    sun=norm(solar-site)
    az,h=angles(moon)
    a,z=angles(sun)
    diam=degrees(2*asin(RM/r))
    if h-diam/2 < TRUE[0] or h+diam/2 > TRUE[-1]:
        raise ValueError("Disk outside the atmospheric model")
    apparent=np.interp(h,TRUE,APP)
    mass=np.interp(h,TRUE,AIR)
    camera=dict(az=65.25,el=-5.85,hfov=42.)
    height=round(width*.7)
    frame=disk(dict(az=az,el=apparent,diameter=diam),camera,width,height)
    def local(v):
        return [float(v @ direction(camera['az']+90,0)),float(v @ direction(camera['az'],0)),float(v[2])]
    return dict(width=width,height=height,lat=lat,hour=hour,epoch_Myr_after_formation=1.,
        datum_height_km=HEIGHT,eye_height_m=1.6,orbit_RE=D/R,RA_deg=170.5,inclination_deg=10,node_deg=90,
        distance_km=D,range_km=r,diameter=diam,az=az,geometric_el=h,apparent_el=apparent,
        vertical_diameter=np.interp(h+diam/2,TRUE,APP)-np.interp(h-diam/2,TRUE,APP),
        sun_az=a,sun_el=z,phase=degrees(acos(-moon@light)),fraction=float((1-moon@light)/2),
        eclipse_clearance_deg=degrees(acos(-norm(m)@light)-asin((R+RM)/D))-.27,
        airmass=mass,transmission=np.exp(-mass*np.array(THIN['tau'])).tolist(),
        deep_straight_chord=optical_test(h),deep_vertical_transmission=np.exp(-np.array(DEEP['tau'])).tolist(),
        camera=camera,frame=frame,moon=local(moon),light=local(light),sun=local(sun),
        thin=THIN,deep=DEEP,sky_model='Hypothetical equinox, spherical Earth, no historical ephemeris')

def gap(e, profile):
    """Solve cos(radius) = d.dot(moon) for geometric lower limb at each azimuth."""
    az,h=profile.T
    diff=np.radians(az+e['camera']['az']-e['az'])
    x=np.cos(diff)*cos(radians(e['geometric_el']))
    y=sin(radians(e['geometric_el']))
    q=cos(radians(e['diameter']/2))/np.hypot(x,y)
    mask=q<=1
    if not mask.any():raise ValueError("No matching terrain bearings")
    lower=np.degrees(np.arctan2(y,x[mask])-np.arccos(q[mask]))
    gaps=np.interp(lower,TRUE,APP)-h[mask]
    i=gaps.argmin()
    return dict(clearance_deg=float(gaps[i]),samples=int(len(gaps)),
                closest_az=float(az[mask][i]+e['camera']['az']),skyline_el=float(h[mask][i]))

def choose(profile,width):
    # Search stations on a latitude circle at a single frozen instant.
    lo,hi=92.30,95.3
    for _ in range(24):
        m=(lo+hi)/2
        if gap(scenario(m,width),profile)['clearance_deg']<.052:lo=m
        else:hi=m
    e=scenario(hi,width)
    e.update(gap(e,profile))
    if not (.0519<=e['clearance_deg']<.0521 and e['eclipse_clearance_deg']>0
            and e['frame']['frame_margin_deg']>0):raise ValueError(e)
    return e

if __name__=='__main__':
    data=choose(np.loadtxt(sys.argv[1]),3840) if len(sys.argv)>1 else scenario(92.65)
    print(json.dumps(data,indent=2))
