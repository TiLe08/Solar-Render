"""Render individual studies, a full set, or alternate cameras."""
import argparse, json, os, subprocess, sys, tempfile
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from engine.closeup.film import develop

ROOT = Path(__file__).resolve().parent
def compile_engine():
    out = ROOT/'build'
    out.mkdir(exist_ok=True)
    exe = out/'expedition'
    folders = [ROOT, ROOT.parent, *(ROOT.parents[1]/'bodies'/b for b in ('enceladus','titan','sun'))]
    files = [p for d in folders for p in d.glob('*') if p.suffix in ('.hpp','.cpp')]
    if not exe.exists() or any(p.stat().st_mtime_ns>exe.stat().st_mtime_ns for p in files):
        with tempfile.TemporaryDirectory(dir=out) as d:
            target=Path(d)/'expedition'
            subprocess.run(['g++','-std=c++17','-O3','-march=native','-fopenmp',str(ROOT/'expedition.cpp'),'-o',str(target)],check=True)
            os.replace(target,exe)
    return exe

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('scenes',nargs='*')
    parser.add_argument('--width',type=int,default=800)
    parser.add_argument('--spp',type=int)
    parser.add_argument('--depth',type=int)
    parser.add_argument('--out',type=Path,default=ROOT/'proofs')
    parser.add_argument('--settings',type=Path,default=ROOT/'views.json')
    parser.add_argument('--linear',action='store_true')
    args=parser.parse_args()
    w=args.width
    if w%8 or not 320<=w<=5120:parser.error('Use a multiple of 8 between 320 and 5120.')
    plans=json.loads(args.settings.read_text())
    known={'Pluto','Miranda','Enceladus','Titan','Sun'}
    for name in args.scenes or list(plans):
        if name not in known or name not in plans:
            parser.error('Unknown scene '+name)
        key,pitch,roll,fov,ev,samples,level=plans[name]
        if (type(key)!=int or not 0<=key<2**31 or type(samples)!=int or type(level)!=int
            or not np.isfinite([pitch,roll,fov,ev]).all() or abs(pitch)>90 or abs(roll)>360):
            parser.error('Check settings for '+name)
    exe=compile_engine()
    args.out.mkdir(exist_ok=True,parents=True)
    for name in args.scenes or list(plans):
        key,pitch,roll,fov,ev,samples,level=plans[name]
        spp=args.spp if args.spp is not None else (samples if w>1200 else 1)
        depth=args.depth if args.depth is not None else (level if w>1200 else min(10,level))
        if not (1<=spp<=32 and (name in ('Titan','Sun') or 8<=depth<=12) and 0<fov<140 and ev>0):
            raise ValueError('Check camera parameters')
        with tempfile.TemporaryFile() as raw:
            subprocess.run([exe,name,*map(str,(w,spp,key,pitch,roll,fov,depth))],stdout=raw,check=True)
            raw.seek(0)
            a=np.fromfile(raw,dtype='f').reshape(w*5//8,w,3)
        if args.linear:np.save(args.out/(name+'.npy'),a)
        develop(args.out/(name+'.png'),a,ev,name)
        (args.out/(name+'.json')).write_text(json.dumps(dict(scene=name,width=w,height=w*5//8,samples=spp,grid_depth=depth,seed=key,pitch_deg=pitch,roll_deg=roll,hfov_deg=fov,exposure=ev),indent=2))
if __name__=='__main__':main()
