import subprocess,os,math
from pathlib import Path
FPS=30
n=390
def ramp(x):
    x=min(1.,max(0.,x))
    return x*x*(3-2*x)
def camera(t):
    r=.012+8.0*(1.-t)**2.12
    s=ramp((t-.555)/.36)
    fov=226.-65*s
    pitch=s*90
    e=(1.34-.39*ramp(t/.57))*(1-.80*ramp((t-.69)/.315))
    return f'{r},{pitch},{fov},{e}'
frames=[camera(i/(n-1)) for i in range(n)]
print(next(i for i,f in enumerate(frames) if float(f.split(',')[0])<2)/FPS,flush=True)
args=['./infall','3456','1536','864','1','226',*frames]
with open('video.log','w') as log:
    p=subprocess.Popen(args,stdout=subprocess.PIPE,stderr=log,env={**os.environ,'DEVELOP':'1','OMP_NUM_THREADS':'8'})
    subprocess.run(['ffmpeg','-loglevel','error','-y','-f','rawvideo','-pix_fmt','rgb24','-s','1536x864','-r',str(FPS),'-i','-','-vf','scale=out_color_matrix=bt709:out_range=tv,format=yuv420p,tpad=stop=24:stop_mode=add:color=black','-colorspace','bt709','-color_primaries','bt709','-color_trc','bt709','-c:v','libx264','-preset','veryfast','-threads','4','-crf','15','-movflags','+faststart','-metadata','title=The Last Sky','silent.mp4'],stdin=p.stdout,check=True)
    if p.wait():raise RuntimeError('Render failed')
