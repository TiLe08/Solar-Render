from observations.sky import *
import scipy.optimize as so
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
summit=pos(*peak,5000.)
cam=peak
for j in range(4):
 m=matrix(*cam)
 p=table(501,599,*cam,1.6,when,False)
 u=direction(p['az'],p['el'])
 s=m.T@u
 print('Trial',cam,p['az'],p['el'],flush=True)
 def delta(x):
    v=unit(summit-pos(*x,1.6))
    return m[:2]@(v-s)
 nextpos=so.root(delta,np.array([70.85,39.97]),tol=1e-11).x
 residual=degrees(asin(np.linalg.norm(np.cross(s,unit(summit-pos(*cam,1.6))))))
 print(residual,flush=True)
 if residual<1e-6 and np.dot(unit(summit-pos(*cam,1.6)),s)>0:break
 cam=[round(float(i),7) for i in nextpos]
print('Range',matrix(*cam)@(summit-pos(*cam,1.6)),flush=True)
q=table(501,10,*cam,1.6,when,False)
orient(p,q,599)
g=dict(lat=cam[0],east=cam[1],summit=peak,height=5000,utc=when,sun=q,jupiter=p,alignment_deg=residual,ray=(matrix(*cam)@(summit-pos(*cam,1.6))).tolist(),moons={})
print(json.dumps(g,indent=2),flush=True)
for target in [502,503,504,505,514,515,516]:
 try:
  moon=table(501,target,*cam,1.6,when,False)
  print(target,moon['az'],moon['el'],moon['diameter'],flush=True)
  g['moons'][str(target)]=moon
 except Exception as e: raise RuntimeError('Missing required satellite table') from e
Path('sky.json').write_text(json.dumps(g,indent=2))
