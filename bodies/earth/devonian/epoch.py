"""One physically possible sky. No calendar extrapolation to deep time."""
import sys, json
from pathlib import Path
from math import *
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[3]))
from engine import framing
from observations.sky import direction
def norm(v): return v/np.linalg.norm(v)
def refr(h):
    return 1.02/60/tan(radians(h+10.3/(h+5.11)))
def atmosphere(h):
    m=1/(sin(radians(h))+.50572*(6.07995+h)**-1.6364)
    return m,np.exp(-m*np.array([.069,.113,.209]))
def angles(d):
    return degrees(atan2(d[0],d[1]))%360,degrees(asin(d[2]))
def scenario(width=4200,height=2800, longitude=165.47, hour=89.5, lat=-32, distance=370000):
    # Sun at vernal equinox. Local sidereal angle equals solar hour angle.
    s,p,e,i,node=map(radians,[hour,lat,22.36,5.15,112])
    E=np.array([-sin(s),cos(s),0])
    N=np.array([-sin(p)*cos(s),-sin(p)*sin(s),cos(p)])
    U=np.cross(E,N)
    enu=np.array([E,N,U]) @ np.array([[1,0,0],[0,cos(e),-sin(e)],[0,sin(e),cos(e)]])
    L=radians(longitude)
    b=atan(tan(i)*sin(L-node))
    geo=enu @ [cos(b)*cos(L),cos(b)*sin(L),sin(b)]
    observer=np.array([0,0,6371.0016])
    m=geo*distance
    moon=norm(m-observer)
    r=float(np.linalg.norm(m-observer))
    solar=enu[:,0]*149597871
    sun=norm(solar-observer)
    light=norm(solar-m)
    tilt=radians(-1.54)
    pole=enu @ [sin(tilt)*sin(node),-sin(tilt)*cos(node),cos(tilt)]
    az,h=angles(moon)
    a,z=angles(sun)
    diam=degrees(2*asin(1737.4/r))
    cam=dict(az=66.395,el=-1.38,hfov=54.)
    def local(v):
        return [float(v @ direction(cam['az']+90,0)),float(v @ direction(cam['az'],0)),float(v[2])]
    H=h+refr(h)
    frame=framing.disk(dict(az=az,el=H,diameter=diam),cam,width,height)
    pa=lambda v:degrees(atan2(v@direction(az+90,0),v@direction(az,h+90)))
    air,tr=atmosphere(H)
    return dict(model="Bellvale analogue, 386 Ma. Hypothetical equinox evening, spherical Earth. No historical ephemeris.",
        width=width,height=height,lat=lat,hour=hour,lunar_longitude=longitude,lunar_latitude=degrees(b),node=112.,
        distance_km=distance,range_km=r,diameter=diam,az=az,geometric_el=h,apparent_el=H,
        vertical_diameter=diam+refr(h+diam/2)-refr(h-diam/2),sun_az=a,sun_el=z,sun_app_el=z+refr(z),
        phase=degrees(acos(-moon@light)),fraction=float((1-moon@light)/2),
        pole_clockwise_from_up=pa(pole),sun_clockwise_from_up=pa(light),airmass=air,transmission=tr.tolist(),
        camera=cam,frame=frame,local_axes='right, forward horizontal, up',sun=local(direction(a,z+refr(z))),
        apparent=local(direction(az,H)),moon=local(moon),light=local(light),pole=local(pole),subearth=local(-geo))
if __name__=='__main__': print(json.dumps(scenario(),indent=2))
