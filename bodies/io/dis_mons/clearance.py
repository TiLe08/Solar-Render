"""Solve a new observing site with a prescribed clear gap, using apparent JPL directions."""
import argparse, json
from pathlib import Path
import numpy as np
from scipy.optimize import root
from observations.sky import direction, orient, table
from engine.limb import lower_radius, radius_for, altaz
from math import cos, sin, radians, sqrt

when="2024-02-03T17:49Z"
peak=[70.4,38.8]
a=1829400.;b=1815700.
def matrix(lat,lon):
 l,q=map(radians,(lat,lon))
 z=np.array([cos(l)*cos(q),cos(l)*sin(q),sin(l)])
 x=np.array([-sin(q),cos(q),0])
 return np.stack((x,np.cross(z,x),z))
def pos(lat,lon,h):
 z=matrix(lat,lon)[2]
 w=z*np.array([a*a,a*a,b*b])
 return w/sqrt(w@z)+z*h

def solve(gap,online=False):
    if not (0<=gap<=1.6):
        raise ValueError('Gap must be between 0 and 1.6 degrees for this scene')
    summit=pos(*peak,5000.)
    cam=[70.8497212,40.0163612]
    for i in range(5):
        m=matrix(*cam)
        origin=pos(*cam,1.6)
        p=table(501,599,*cam,1.6,when,online)
        sun=table(501,10,*cam,1.6,when,online)
        orient(p,sun,599)
        target=origin+m.T@direction(p['az'],p['el'])*p['distance_km']*1000
        pole=m.T@p['pole_enu']
        def error(coords):
            axes=matrix(*coords)
            site=pos(*coords,1.6)
            c=axes@(target-site)
            r=lower_radius(c,axes@pole,np.linalg.norm(c)/1000,p['radii_km'],[0,0,1])
            el,az=altaz(c)
            h,bearing=altaz(axes@(summit-site))
            return [(az-bearing+180)%360-180,el-r-h-gap]
        err=np.linalg.norm(error(cam))
        print('Site',cam,'residual (deg)',err,flush=True)
        if err<2e-6:break
        guess=[71.9,43.2] if i==0 else cam
        result=root(error,guess,tol=1e-10)
        if np.linalg.norm(error(result.x))>1.e-6:raise ValueError('Unable to find site')
        cam=[round(float(v),7) for v in result.x]
    else: raise ValueError('Horizons recheck did not converge')
    ray=m@(summit-origin)
    elev,bearing=altaz(ray)
    limb=p['el']-radius_for(p)
    g=dict(lat=cam[0],east=cam[1],summit=peak,height=5000,utc=when,sun=sun,jupiter=p,
           ray=ray.tolist(),moons={},gap_requested_deg=gap,gap_deg=limb-elev,
           bearing_error_deg=(bearing-p['az']+180)%360-180,lower_limb_deg=limb,peak_elevation_deg=elev,
           height_sensitivity_deg={str(k):limb-altaz(m@(pos(*peak,k)-origin))[0] for k in (4000,5000,6000,7000)})
    print('Camera',cam,'Jupiter',p['az'],p['el'],'peak',elev,'gap',limb-elev,'range',np.hypot(*ray[:2]),flush=True)
    for target in [502,503,504,505,514,515,516]:
        g['moons'][str(target)]=table(501,target,*cam,1.6,when,online)
    return g
if __name__=='__main__':
    args=argparse.ArgumentParser()
    args.add_argument('--gap',type=float,default=.85)
    args.add_argument('--online',action='store_true')
    opt=args.parse_args()
    Path('sky.json').write_text(json.dumps(solve(opt.gap,opt.online),indent=2))
