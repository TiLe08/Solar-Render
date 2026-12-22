"""Run from the root with python -m galaxies.cluster_lens.render."""
from pathlib import Path
import argparse
import json
import numpy as np
from PIL import Image
from .model import population
from .light import Plane,field,members,flux
from .camera import expose,develop,BANDS

def render(cfg,width,out,linear=False):
    lens,galaxies=population(cfg)
    seed=cfg['seed']
    images=lens.solve(cfg['quasar'])
    print('quasar solutions',images,flush=True)
    w,h=width,round(width*.78125/32)*32
    pixel=cfg['width_arcsec']/w
    img=np.zeros((h,w,3),'f')
    ax,ay=lens.grid(w,h,pixel).astype('f')
    x=(np.arange(w,dtype='f')-(w-1)/2)*pixel
    y=(np.arange(h,dtype='f')-(h-1)/2)*pixel
    layers=[(0,90),(.78,385),(1.32,462),(1.94,506),(2.38,431),
            (cfg['z_quasar'],329),(3.55,306),(4.1,233)]
    extras=sorted({a[0] for a in cfg['arcs']}-{z for z,_ in layers})
    layers.extend((z,0) for z in extras)
    painted=set()
    for i,(z,num) in enumerate(layers):
        print('source layer',z,flush=True)
        s=lens.scale(z)
        p=Plane(img,x[None,:]-s*ax,y[:,None]-s*ay)
        field(p,z,seed+2000*(i+1),num)
        if i==0:
            members(p,galaxies,seed,len(cfg['giants']))
            for j,obj in enumerate(cfg['nearby']):
                p.galaxy(217+j,*obj)
        if i==5:
            p.galaxy(seed+763,*cfg['quasar'],*cfg['host'],'host')
        for j,(layer,*params) in enumerate(cfg['arcs']):
            if layer==z and j not in painted:
                painted.add(j)
                p.galaxy(seed+221+j,*params)
    del ax,ay,p
    points=[(x,y,flux(m),c) for x,y,m,c in cfg['stars']]
    info=[]
    for i,(x,y,mu,delay) in enumerate(images):
        mag=cfg['quasar_mag']-2.5*np.log10(abs(mu))
        points.append((x,y,flux(mag),[.77,1.,1.21]))
        info.append(dict(id=chr(65+i),x_arcsec=x,y_arcsec=y,mu=mu,delay_days=delay,
                    mag=mag,x_px=(w-1)/2+x/pixel,y_px=(h-1)/2+y/pixel,
                    residual_arcsec=np.linalg.norm([x,y]-lens.terms([x,y])[0]-cfg['quasar'])))
    if linear:
        np.save(str(out)+'-extended.npy',img)
    expose(img,points,pixel,seed+811)
    if linear:
        np.save(str(out)+'-exposure.npy',img)
    Image.fromarray(develop(img)).save(str(out)+'.png')
    result=dict(description='Synthetic supercluster core. No observed quasar alignment implied.',
        references=['https://arxiv.org/abs/1102.4617','https://doi.org/10.3847/1538-4365/ab5f13',
                    'https://arxiv.org/abs/1609.08848'],
        assumptions=['One thin lens plus uniform external tide. Flat LCDM, H0=70, Om=0.3.',
                     'Synthetic halo and galaxy catalog. Static source. No microlensing or foreground extinction.',
                     'Illustrative observed colors, effective space camera, channel stretch.'],
        scene=cfg,size_px=[w,h],pixel_arcsec=pixel,RGB_nm=BANDS,
        origin='image center, x right y down, zero-based pixel centers',
        kpc_per_arcsec=lens.kpc,component_total_Msun=lens.mass.sum(),
        area_radius_z2_arcsec=lens.critical(2)[1],images=info)
    Path(str(out)+'.json').write_text(json.dumps(result,indent=2)+'\n')

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--scene',default='galaxies/cluster_lens/scenes/supercluster.json')
    ap.add_argument('--width',type=int,default=2048)
    ap.add_argument('--out',type=Path,default=Path('quasar'))
    ap.add_argument('--linear',action='store_true')
    args=ap.parse_args()
    if args.width%32 or not 640<=args.width<=8192:
        ap.error('width must be a multiple of 32 between 640 and 8192')
    args.out.parent.mkdir(parents=True,exist_ok=True)
    render(json.loads(Path(args.scene).read_text()),args.width,args.out,args.linear)
