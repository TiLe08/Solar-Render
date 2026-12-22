import numpy as np, json, glob
from PIL import Image
from scipy.ndimage import gaussian_filter,map_coordinates
from observations import sky
from math import *
g=json.load(open('sky.json'))
p=g['jupiter']
W=3600;H=1800
# HST OPAL phase-corrected reflectance proxy maps. Stored first row north.
a=np.stack([np.fromfile('a_f'+f+'_v1_globalmap.fits',dtype='>f4',offset=2880).reshape(H,W)*k for f,k in [('631n',.00352),('502n',.00353),('467m',.00343)]],axis=2)
# Remove embedded satellite transit in cycle 30 rotation A by replacing from local belt.
y,x=np.mgrid[0:H,0:W]
mask=(x-317)**2+(y-1079)**2<32**2
a[mask]=a[y[mask],x[mask]+76]
a=np.maximum(.02,np.minimum(1.05,np.nan_to_num(a)))
a.astype('f').tofile('opal.raw')
# Local sample from NASA JPL PIA26484. Shape extraction uses shadow on the west side.
im=np.array(Image.open('26484.jpg'))[1280:1930,820:1860].astype(float)
gr=im.mean(axis=2)
prof=[]
for i in range(330,476):
 y=np.arange(310,515)
 j=y[gr[y,i]<37]
 groups=np.split(j,np.where(np.diff(j)>4)[0]+1)
 if len(j):
  j=max(groups,key=len)
  if len(j)>3:prof.append((i,j[0],j[-1],len(j)))
prof=np.array(prof)
# Normalize to Ravine et al.'s preliminary 5 km. Approximate relative heights
# from projected shadow length, including first-order curvature.
i=prof[:,0]
zl=prof[:,2]-prof[:,1]
zl=gaussian_filter(zl.astype(float),.8)
zl/=zl.max()
profile=zl*(1+.14*(1-zl))
peak=i[np.argmax(profile)]
print('anchor',peak,prof[np.argmax(profile)])
profile=np.interp(np.arange(330,476),i,profile,left=0,right=0)
print(profile[::6])
np.savetxt('shadow.csv',prof,fmt='%i',delimiter=',',header='crop column,near edge,far edge,shadow pixels')
profile.astype('f').tofile('profile.raw')
# Use illuminated mountain and plains pixels for palette and large-scale variation.
# Approximate transformation from local east,north to PIA pixels using PJ57 viewing geometry.
# Avoid casting illumination in map twice. Interpolate through shadowed pixels.
v=np.clip((gr-40)/30,0,1)
clr=gaussian_filter(im*v[:,:,None],(5,5,0))/np.maximum(.00001,gaussian_filter(v,5))[:,:,None]
clr[gaussian_filter(v,5)<.05]=[110,91,92]
# Convert displayed tones to approximate relative reflectances with partial color correction.
tile=clr[100:550,200:650]
tile=(tile/np.array([107,94,96]))**1.25
tile=np.clip(tile,.6,1.42)
tile.astype('f').tofile('juno.raw')
def vec(p):return sky.direction(p['az'],p['el']).tolist()
with open('geom.in','w') as f:
 def store(*args):print(*args,file=f)
 store(p['az'],p['el'],*g['ray'],*vec(g['sun']),*p['solar_enu'],*p['pole_enu'],p['distance_km'],p['sub_lon'],peak)
 store(len(g['moons']))
 for k,m in g['moons'].items():
  sky.orient(m,g['sun'],int(k))
  store(int(k),*vec(m),*m['solar_enu'],radians(m['diameter']/2),m['au']*149597870.7)
