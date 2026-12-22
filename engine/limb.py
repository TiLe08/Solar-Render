"""Finite-distance apparent limb of an oblate body and central vertical clearance."""
from math import radians, degrees, sqrt, atan2
import numpy as np
from observations.sky import direction,unit

def lower_radius(center, pole, distance, radii, up):
    """Angle in degrees down the local vertical great circle to the tangent ray."""
    center=unit(np.asarray(center))
    pole=unit(np.asarray(pole))
    up=np.asarray(up)
    down=center*(up@center)-up
    if np.linalg.norm(down)<1.e-10:
        raise ValueError('Undefined vertical at zenith or nadir')
    down=unit(down)
    a,b=radii
    if not distance>a>=b>0:
        raise ValueError('Expected an exterior observer and positive oblate radii')
    f=(a/b)**2-1
    # In the vertical section d = center + t*down. Solve ray/spheroid
    # discriminant = 0 for t = tan(angle), selecting the positive root.
    A=1+f*(center@pole)**2
    B=f*(center@pole)*(down@pole)
    C=1+f*(down@pole)**2
    k=(distance/a)**2*(A*C-B*B)-C
    if k<=0:
        raise ValueError('Limb exceeds the forward hemisphere')
    return degrees(atan2(B+sqrt(B*B+k*A), k))

def radius_for(p):
    return lower_radius(direction(p['az'],p['el']),p['pole_enu'],p['distance_km'],p['radii_km'],[0.,0.,1.])

def altaz(v):
    x,y,z=v
    return degrees(atan2(z,np.hypot(x,y))),degrees(atan2(x,y))%360

def silhouette(p, pitch, hfov, w, h):
    """Top and bottom pixel y for each column of a centered-azimuth oblate disk.
    Independent conic projection. Values are NaN outside its horizontal span.
    """
    center=direction(p['az'],p['el'])
    pole=np.asarray(p['pole_enu'])
    a,b=p['radii_km']
    metric=np.eye(3)+np.outer(pole,pole)*((a/b)**2-1)
    origin=-center*p['distance_km']
    v=metric@origin
    conic=np.outer(v,v)-(origin@v-a*a)*metric
    focal=w/(2*np.tan(radians(hfov/2)))
    right=direction(p['az']+90,0)
    forward=direction(p['az'],pitch)
    up=direction(p['az'],pitch+90)
    q=forward+np.outer((np.arange(w)+.5-w/2)/focal,right)
    A=up@conic@up
    B=q@(conic@up)
    C=((q@conic)*q).sum(axis=1)
    root=np.sqrt(np.where(B*B>=A*C,B*B-A*C,np.nan))
    if A>=0 or forward@center<=0:
        raise ValueError('Expected disk in front of camera')
    return h/2-focal*(-B-root)/A,h/2-focal*(-B+root)/A

def oblate_margins(p, camera, width, height):
    """Exact support-plane tests for the modeled finite-range spheroid.
    Signed margins measure clearance along the inward plane normals in km.
    """
    az,el=camera['az'],camera['el']
    forward=direction(az,el)
    right=direction(az+90,0)
    up=direction(az,el+90)
    tx=np.tan(radians(camera['hfov']/2))
    ty=tx*height/width
    planes=dict(left=unit(tx*forward+right),right=unit(tx*forward-right),
                bottom=unit(ty*forward+up),top=unit(ty*forward-up),
                horizon=np.array([0.,0.,1.]))
    pole=unit(np.asarray(p['pole_enu']))
    a,b=p['radii_km']
    center=direction(p['az'],p['el'])*p['distance_km']
    out={}
    for name,n in planes.items():
        extent=sqrt(a*a+(b*b-a*a)*(pole@n)**2)
        out[name]=float(center@n-extent)
    vertical=None if abs(p['el'])>=89.999999 else p['el']-radius_for(p)
    return dict(plane_clearance_km=out,full_disk_clear=all(x>0 for x in out.values()),
                central_lower_limb_elevation_deg=vertical)
