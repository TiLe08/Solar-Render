"""Generate the finder chart for the supplied nine-image example."""
from pathlib import Path
import sys
import json
import numpy as np
from PIL import Image
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle

base=Path(sys.argv[1])
meta=json.loads(base.with_suffix('.json').read_text())
image=np.asarray(Image.open(base.with_suffix('.png')))
cyan='#7fe7ff'
white='#f3f7fa'
gray='#a1b6c8'
gold='#ffcb88'
fig=plt.figure(figsize=(24,13.5),dpi=110,facecolor='#0a111c')
ax=fig.add_axes([0,0,.72,1])
ax.imshow(image,extent=(0,1728,1350,0),interpolation='lanczos')
ax.set_axis_off()
offset=dict(A=(14,-74),B=(-38,-51),C=(-59,27),D=(37,-52),E=(3,-60),
            F=(-35,-49),G=(35,56),H=(-22,61),I=(-26,57))
for r in meta['images']:
    x=(r['x_px']+.5)*1728/image.shape[1]
    y=(r['y_px']+.5)*1350/image.shape[0]
    dx,dy=offset[r['id']]
    color=cyan if r['mu']>0 else gold
    ax.add_patch(Circle((x,y),16,fill=False,lw=1.1,color=color))
    ax.annotate(r['id'],(x,y),xytext=(x+dx,y+dy),fontsize=17,fontweight='bold',
                ha='center',va='center',color=color,
                arrowprops=dict(arrowstyle='-',lw=1.25,color=color,shrinkB=13,shrinkA=3))
ax.plot([49,49,49+1728*10/94,49+1728*10/94],[1283,1294,1294,1283],lw=1.35,color=white)
ax.text(49,1272,'10 arcseconds',fontsize=14,color=white)
panel=fig.add_axes([.741,.044,.238,.91])
panel.set(xlim=(0,1),ylim=(0,1))
panel.set_axis_off()
def label(x,y,t,size=15,c=white,weight='normal',ha='left',font='DejaVu Sans'):
    panel.text(x,y,t,color=c,fontsize=size,weight=weight,ha=ha,va='center',fontfamily=font)
def rule(y):
    panel.plot([0,1],[y,y],color='#2a3a4b',lw=1)
label(0,.989,'STRONG LENSING   /   SIMULATION',12,cyan,'bold')
label(0,.923,'One quasar,',32,white,'bold')
label(0,.87,'nine images',32,white,'bold')
label(0,.802,'Lens  z = 0.447     •     Source  z = 2.805',14,gray)
rule(.762)
for x,t,ha in [(0,'Image','left'),(.55,'Magnification','right'),(1,'Delay (days)','right')]:
    label(x,.73,t,14,gray,'bold',ha)
for j,r in enumerate(sorted(meta['images'],key=lambda t:t['delay_days'])):
    y=.682-j*.048
    color=cyan if r['mu']>0 else gold
    label(.025,y,r['id'],17,color,'bold')
    label(.55,y,f"{abs(r['mu']):.1f}×",16,white,'normal','right','DejaVu Sans Mono')
    label(1,y,f"{r['delay_days']:,.1f}",16,white,'normal','right','DejaVu Sans Mono')
rule(.258)
label(0,.221,'Direct parity',14,cyan,'bold')
label(.51,.221,'Mirror reversed',14,gold,'bold')
label(0,.161,'Light from one flare would arrive first at F',13.5,white)
label(0,.129,'and last at G, about 21.6 years later.',13.5,white)
label(0,.058,'The blue arcs passing through the labeled',13.5,gray)
label(0,.026,'points are images of the quasar’s host.',13.5,gray)
fig.savefig(str(base)+'-Guide.png',dpi=110)
