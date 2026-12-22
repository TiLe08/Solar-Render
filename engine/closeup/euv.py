"""One-channel telescope intensity to a gold display palette."""
import numpy as np
from scipy.ndimage import gaussian_filter
def gold(field):
    q=field[:,:,0]
    q=.924*q+.064*gaussian_filter(q,.002*field.shape[1])+.012*gaussian_filter(q,.009*field.shape[1])
    v=np.clip(np.arcsinh(6*q)/4.3,0,1.7)
    return np.stack((v**1.29*2.12,v**1.75*1.29,v**3.25*.54),axis=2)
