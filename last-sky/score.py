"""An original electronic score for a 13 second descent."""
import numpy as np
from scipy.signal import butter,sosfilt,fftconvolve
from scipy.io.wavfile import write
sr=48000
rng=np.random.default_rng(5764)
t=np.arange(round(13.8*sr))/sr
def ramp(t):
    x=np.clip(t,0,1)
    return x*x*(3-2*x)
def noise(lo,hi):
    a=sosfilt(butter(3,[lo,hi],fs=sr,btype='bandpass',output='sos'),rng.normal(size=t.size))
    return a/a.std()
def osc(f):
    return np.sin((2*np.pi/sr)*np.cumsum(np.broadcast_to(f,t.shape))+rng.uniform(-np.pi,np.pi))
def widetime(x):
    return np.exp(-x*x)
# Subharmonics narrow into a single high harmonic
rise=ramp((t-6.25)/6.89)
low=ramp(t/2.5)*(.24+.43*widetime((t-6.25)/1.44)+.26*rise)
base=low*(osc(46.25-.87*rise)*.59+.24*osc(92.5-2*rise)+.21*osc(69.296+.46*rise)+.08*noise(37,89))
def channel():
    spread=rng.uniform(-.003,.003)
    wave=base.copy()
    # beating partials of a bowed glass sound
    for i,(f,amp,p,dur) in enumerate([(138.59,.097,3.8,4.3),(184.997,.059,3,4.2),(277.183,.037,5.3,3.6),(370,.023,1.5,3.9),(554.36,.017,6.14,2.1),(220,.063,9,3.7),(329.628,.036,10.6,2.6),(493.88,.038,11.9,2.1),(466.16,.031,12.7,1.3),(932.33,.012,12.85,1.1)]):
        for j in range(3):
            bend=rng.uniform(-.0022,.0022)
            v=f*(1+spread+bend+.00053*osc(.27)+.0004*osc(4)+.011*rise**8)
            wave+=osc(v)*widetime((t-p)/dur)*amp*(.58+.21*osc(.16))
    # broadband swells and a falling bass note under the last image
    wave+=noise(215,1520)*(.005*widetime((t-6.3)/1.27)+.008*rise)
    wave+=noise(64,182)*(.018*widetime((t-6.1)/1.5)+.028*rise**2)
    wave+=osc(92.5*2**(-1.6*rise))*.19*rise
    wave+=osc(741+26*rise+156*rise**16)*.029*rise**4
    for i in range(4):
        wave+=osc(115.625*(i+1)*2**(3.34*rise+.008*osc(.2)))*(.022/(i+1))*rise
    # filtered diffuse tail
    rv=noise(180,2300)*np.exp(-t*1.93)*ramp(t/.08)
    rv=rv[:sr*3]
    tail=fftconvolve(wave,rv)[:len(t)]
    return (wave+.048*tail/np.std(tail))*ramp(t/1.26)*ramp((13-t)/.032)
sound=np.stack([channel(),channel()],axis=1)
sound=.82*np.tanh(sound*1.64)
print(sound.max(),np.sqrt(np.mean(sound**2)))
write('score.wav',sr,(sound*32767).astype(np.int16))
