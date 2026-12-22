"""Regional color constraints, not ground-truth material identification."""
from pathlib import Path
import numpy as np
from PIL import Image
import hashlib

OBSERVER=np.loadtxt(Path(__file__).with_name('observer.csv'),delimiter=',')
NM=OBSERVER[:,0]
W=OBSERVER[:,1:]
# Approximate 20 nm samples from Trumbo et al., Fig. 1. Relative reflectivity,
# spatially averaged on Io, not a local Pillan spectrum. Endpoints held constant.
YELLOW=[.171,.269,.374,.492,.588,.680,.766,.840,.872,.878,.890,.911,.942,.960,.981,.991,1.,1.001,1.006,1.005,1.002]
RED=[.064,.123,.225,.338,.445,.556,.629,.665,.658,.656,.684,.727,.793,.847,.906,.950,.969,.981,.993,.998,.991]
REGION='https://assets.science.nasa.gov/content/dam/science/psd/photojournal/pia/pia02/pia02501/PIA02501.jpg'
DIGEST='b2f67881fb5815e9732a19425b49716b4bb739945476c5308aa29aafb3727882'


def measure(path):
    if hashlib.sha256(path.read_bytes()).hexdigest()!=DIGEST:
        raise ValueError('Unexpected PIA02501 revision')
    im=np.asarray(Image.open(path).convert('RGB'))
    y,x=np.ogrid[:im.shape[0],:im.shape[1]]
    radius=np.hypot(x-561,y-134)
    return [np.median(im[(radius>=i)&(radius<j)],axis=0).tolist() for i,j in [(0,10),(10,22),(22,32)]]


def emission(t,diameter):
    ratio=np.expm1(14387770./(5772*NM))/np.expm1(14387770./(np.asarray(t)[...,None]*NM))
    rgb=ratio@W
    # Compress colors outside sRGB toward gray at constant photopic luminance.
    luma=rgb@np.array([.2126,.7152,.0722])
    excess=np.maximum(0.,-rgb.min(axis=-1))
    mapped=(rgb+excess[...,None])*(luma/(luma+excess))[...,None]
    return .94*mapped/np.sin(np.radians(diameter*.5))**2


def palette():
    # September 19 middle panel, center and annuli, in enhanced display values.
    # This JPEG is not linear reflectance. Use its subdued hue as a weak prior.
    core,rim,outer=np.array([[103.,109.,74.],[133.,134.,70.],[148.,146.,72.]])
    def unit(v):
        return v/(v@np.array([.2126,.7152,.0722]))
    yellow,red=[unit(np.interp(NM,np.arange(380,781,20),s)@W) for s in (YELLOW,RED)]
    dark=.80*unit((core/core[1])**1.25)+.2*yellow
    dust=.52*unit(((rim+outer)/(rim+outer)[1])**1.5)+.48*yellow
    # Absolute scales and coverage are hypotheses, recorded in the sidecar.
    return dict(basalt=.052*(.84+.16*dark),ash=.10*dark,
                dust=.188*dust,bedrock=.256*(.69*yellow+.31*red),stain=.132*red)


if __name__=='__main__':
    import sys
    print(measure(Path(sys.argv[1])))
