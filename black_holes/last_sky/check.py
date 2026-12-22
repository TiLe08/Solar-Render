"""Cross-check the null orbit integration with a first integral on the interior branch."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
import subprocess
from pathlib import Path
from math import sin,cos,sqrt,acos,atan,pi,degrees
def integral(r,n):
    if r>2:raise ValueError('Direct interior rays only')
    def travel(b):
        return quad(lambda u:b/sqrt(1+b*b*u*u*(2*u-1)),0,1/r,points=[1/3,1],epsabs=1e-10,epsrel=1e-10)[0]
    b=brentq(lambda b:travel(b)-n*pi,0,sqrt(27)-.0001)
    return degrees(brentq(lambda a:r*sin(a)-b*(1-sqrt(2/r)*cos(a)),.0001,pi))
radii=[2.,1.5,1.,.5,.1,.05,.012]
for line in subprocess.check_output(['./check',*map(str,radii)],text=True).splitlines():
    r,c,p1,p2=map(float,line.split())
    assert abs(r*sin(c*pi/180)-sqrt(27)*(1-sqrt(2/r)*cos(c*pi/180)))<1e-9
    errors=[abs(p-integral(r,n)) for n,p in enumerate([p1,p2],start=1)]
    print(r,round(c,7),round(p1,7),round(p2,7),'errors in degrees',*errors)
    assert max(errors)<.002
