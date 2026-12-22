from bodies.io.pillan.materials import emission
import numpy as np
rgb=emission(np.exp(np.linspace(np.log(600),np.log(300000),4097)),180.)
(rgb/(rgb@np.array([.2126,.7152,.0722]))[:,None]).astype('d').tofile('color.dat')
