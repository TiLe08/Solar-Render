"""Solar Render | one concise result per job. See AGENTS.md for examples."""
import argparse
import contextlib
import hashlib
import importlib.util
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time

from engine.bundle import ROOT, digest, inventory
from engine import studies

SURFACES = ('hili','mahilani','apollo17','mars','io','europa','enceladus','pluto')
NAMES = {'neptune':899,'earth':399,'jupiter':599,'saturn':699,'charon':901}
FLYBYS = {'flyby':'bodies/neptune/scenes/from-triton.json','artemis':'bodies/moon/scenes/artemis.json',
          'voyager':'bodies/triton/scenes/voyager.json'}
QUALITY = {'preview':(640,1),'standard':(1200,4),'final':(1920,9)}


def read(path):
    return json.loads(path.read_text(encoding='utf-8'))


def write(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False)+'\n', encoding='utf-8')


def doctor():
    missing=[n for n in ('PIL','numpy') if importlib.util.find_spec(n) is None]
    if not shutil.which('g++'):
        missing.append('g++')
    else:
        with tempfile.TemporaryDirectory() as folder:
            p=subprocess.run(['g++','-std=c++17','-fopenmp','-x','c++','-','-o',folder+'/probe'],
                             capture_output=True,text=True,input='#include <omp.h>\nint main(){return omp_get_max_threads()<1;}')
            if p.returncode:
                missing.append('C++17/OpenMP')
    if missing:
        raise ValueError('Missing '+', '.join(missing)+'. See README.md setup.')
    names=inventory()
    if (ROOT/'SHA256SUMS').exists():
        for row in (ROOT/'SHA256SUMS').read_text().splitlines():
            sha,rel=row.split('  ',1)
            if rel not in names or digest(ROOT/rel)!=sha:
                raise ValueError('Distribution changed: '+rel)
    from engine import run
    for name in SURFACES:
        surface_plan(preset(name),False)
    extras=sorted({d for k in studies.NOTES for d in studies.missing(k)})
    print(f'OK | {len(names)} files | {len(SURFACES)} surface presets | optional missing: {", ".join(extras) or "none"}')


def preset(name):
    if name in ('hili','mahilani','apollo17'):
        return dict(site=name)
    return read(ROOT/'bodies'/name/'scenes/default.json')


def surface_plan(p, online):
    from engine import run
    run.validate(p)
    g=run.geometry(p,online)
    cam=run.resolved_camera(g,p)
    if g['sun']['el']<=0:
        raise ValueError('Night illumination unsupported. Check site and epoch.')
    name=p.get('pack',p.get('site'))
    if name=='auto':
        name=run.terrain.fetch(g,online)
    path=ROOT/'data'/(name+'.npz') if name else None
    tile,sp,sources,dem=run.grid(g,path)
    if (p.get('strict') or 'survey_m' in p) and not dem:
        raise ValueError('DEM required. This location has no elevation raster.')
    if 'survey_m' in p:
        run.survey_check(g,p,tile,sp)
    rasters={}
    if path:
        import numpy as np
        with np.load(path,allow_pickle=False) as pack:
            for k in ('dem','rgb'):
                if k in pack:
                    ppd=float(pack[k+'_grid'][2])
                    rasters[k]=dict(pixels_per_degree=ppd,
                                    nominal_north_spacing_m=float(np.pi*g['radius']/(180*ppd)))
    sky=run.framing.report(g,cam,p.get('width',640),p.get('height',512))
    return dict(scene=p,camera=cam,geometry=g,framing=sky,dem=dem,rasters=rasters,
                pack_sha256=digest(path) if path else None,grid_spacing_m=sp,sources=sources)


def plan(args):
    name=args.name
    quality=args.quality
    width,spp=QUALITY[quality]
    model=read(args.file) if args.file else None
    if args.file and not isinstance(model,dict):
        raise ValueError('Expected one JSON object. Use run.py for batches.')
    if name in studies.NOTES:
        if any((args.size,args.target,args.strict,args.linear,args.view,quality=='standard')):
            raise ValueError('Studies have dedicated settings. Use preview or final and see '+studies.guide(name))
        if args.file and name not in {*studies.EXPEDITION,'stellar','cluster'}:
            raise ValueError('This study uses a fixed scenario. See '+studies.guide(name))
        return dict(study=name,quality=quality,guide=studies.guide(name),scope=studies.NOTES[name],
                    requires_network=name in studies.NETWORK,inputs=model,missing=studies.missing(name))
    if name in ('flyby','artemis','voyager'):
        if name!='flyby' and args.file:
            raise ValueError('Use flyby --file to supply a new geometry.')
        from engine import flyby
        if any((args.size,args.target,args.view,args.strict,args.linear)):
            raise ValueError('Use flyby JSON for geometry and map settings. Choose resolution with --quality.')
        spec=model if args.file else read(ROOT/FLYBYS[name])
        return dict(spec=spec,observer=flyby.resolve(spec,args.online),width=width)
    if name=='survey':
        if args.file:
            raise ValueError('Use surface --file for a custom survey.')
        p=read(ROOT/'bodies/moon/scenes/apollo-survey.json')
    elif name in SURFACES:
        if args.file:
            raise ValueError('Use surface --file for a custom scene.')
        p=preset(name)
    elif name=='surface' and args.file:
        p=model
    else:
        raise ValueError('Choose a recipe with list, or use surface --file PATH.')
    if args.target:
        if args.file or name=='survey':
            raise ValueError('Use compose in the scene JSON for custom framing.')
        p.pop('camera',None)
        p['compose']=dict(target=NAMES[args.target],view=args.view or 'landscape')
    elif args.view:
        raise ValueError('Supply --target for this view.')
    if args.size:
        p['width'],p['height']=args.size
    p.setdefault('width',width)
    p.setdefault('height',round(p['width']*.8))
    p.setdefault('spp',spp)
    p.setdefault('profile','photo')
    if args.strict or name=='survey':
        p['strict']=True
    if args.linear:
        p['linear']=True
    return surface_plan(p,args.online)


def summary(p):
    if 'study' in p:
        return f"{p['scope']} | {p['guide']} | network={p['requires_network']} | missing={p['missing']}"
    if 'observer' in p:
        m=p['observer']
        return f"{m['observer']} | {p['spec']['utc']} | phase {m['phase_deg']:.3f}° | {m['distance_km']:.1f} km | "+('mapped' if 'map' in p['spec'] else 'uniform albedo')
    g,cam=p['geometry'],p['camera']
    sky=', '.join(f"{t['id']} {t['state']}" for t in p['framing']['targets'])
    terrain=f"DEM ~{p['rasters']['dem']['nominal_north_spacing_m']:.0f} m" if p['dem'] else 'synthetic relief'
    return (f"{g['utc']} | Sun {g['sun']['el']:.1f}° | {terrain} | "
            f"az/el/fov {cam['az']:.1f}/{cam['el']:.1f}/{cam['hfov']:.1f}°"+(' | '+sky if sky else ''))


def check_pixels(path):
    import numpy as np
    from PIL import Image
    with Image.open(path) as im:
        if im.format!='PNG':
            raise ValueError('Expected PNG')
        a=np.asarray(im.convert('RGB'))
    peak=a.max(axis=2)
    return dict(width=a.shape[1],height=a.shape[0],dark=float((peak<=3).mean()),
                saturated=float((peak==255).mean()),peak=int(peak.max()))


def review(p, stats, meta):
    warnings=[]
    for name,stat in stats.items():
        if stat['saturated']>.02:
            warnings.append(name+' >2% at channel maximum')
        if stat['dark']>.995:
            warnings.append(name+' >99.5% near black')
    if 'scene' in p:
        target=p['scene'].get('compose')
        audit=meta['audit']
        if target:
            hit=next(t for t in audit['targets'] if t['id']==target['target'])
            if hit['blocked_fraction']:
                warnings.append('target occluded')
            if hit['sunlit_pixel_equivalent']<4:
                warnings.append('target under four sunlit pixels')
            if target['view']=='landscape' and audit['ground_fraction']<.02:
                warnings.append('under 2% foreground')
        if p['scene'].get('survey_m') and audit['ground_fraction']!=1:
            warnings.append('ground coverage incomplete')
    if 'observer' in p and not p['observer']['disk_fits']:
        warnings.append('disk may be cropped')
    return warnings


def verify(folder, expected=None):
    report=read(folder/'report.json')
    if expected and report['key']!=expected:
        raise ValueError('Different scene or source revision. Choose another --out directory.')
    if not report['images'] or not set(report['images']).issubset(report['files']):
        raise ValueError('Invalid image manifest')
    for rel,sha in report['files'].items():
        f=folder/rel
        if Path(rel).name!=rel or f.is_symlink() or digest(f)!=sha:
            raise ValueError('Checksum mismatch: '+rel)
    for name,stats in report['images'].items():
        if check_pixels(folder/name)!=stats:
            raise ValueError('Image statistics mismatch')
    return report


def run_job(args,p):
    from importlib.metadata import version
    files=inventory()
    inputs={k:digest(ROOT/k) for k in files if not k.endswith('.md') and not k.startswith('tests/')}
    versions={k:version(k) for k in ('numpy','Pillow','scipy') if importlib.util.find_spec('PIL' if k=='Pillow' else k)}
    signature=dict(plan=p,name=args.name,quality=args.quality,files=inputs,versions=versions)
    key=hashlib.sha256(json.dumps(signature,sort_keys=True,allow_nan=False).encode()).hexdigest()
    folder=args.out or Path('results')/(args.name+'-'+key[:12])
    cached=(folder/'report.json').exists()
    if cached:
        report=verify(folder,key)
    else:
        folder.parent.mkdir(parents=True,exist_ok=True)
        if folder.exists() and any(folder.iterdir()):
            raise ValueError('Output directory not empty. Choose another --out.')
        start=time.monotonic()
        with tempfile.TemporaryDirectory(dir=folder.parent) as temp:
            stage=Path(temp).resolve()
            meta={}
            with (stage/'engine.log').open('w+') as log, contextlib.redirect_stdout(log):
                try:
                    if 'scene' in p:
                        from engine import run
                        png,=run.run(p['scene'],stage)
                        meta=read(png.with_suffix('.json'))
                        png.rename(stage/'image.png')
                        png.with_suffix('.json').rename(stage/'image.json')
                        if png.with_suffix('.npy').exists():
                            png.with_suffix('.npy').rename(stage/'image.npy')
                        for file in ('contact.jpg','batch.json'):
                            (stage/file).unlink()
                    elif 'observer' in p:
                        from engine import flyby
                        meta=flyby.render(p['spec'],p['observer'],p['width'],args.quality=='final',stage)
                        write(stage/'flyby.json',meta)
                    else:
                        studies.render(args.name,args.quality=='final',stage,log,files,args.online,p['inputs'])
                except (RuntimeError,subprocess.CalledProcessError) as e:
                    log.flush()
                    log.seek(0)
                    tail=log.read()[-500:]
                    raise ValueError(f'Engine failed: {tail}') from e
            stats={f.name:check_pixels(f) for f in sorted(stage.glob('*.png'))}
            if not stats:
                raise ValueError('No images produced')
            write(stage/'plan.json',p)
            warnings=review(p,stats,meta)
            report=dict(key=key,summary=summary(p),images=stats,review=warnings,
                        elapsed_s=round(time.monotonic()-start,2),versions=versions,
                        toolkit_sha256=hashlib.sha256(json.dumps(inputs,sort_keys=True).encode()).hexdigest(),
                        files={f.name:digest(f) for f in stage.iterdir() if f.is_file()})
            write(stage/'report.json',report)
            verify(stage,key)
            stage.rename(folder)
    status='cached' if cached else 'rendered'
    if args.json:
        print(json.dumps(report,separators=(',',':')))
    else:
        print(status,'|',report['summary'])
        print(' '.join(str(folder/k) for k in report['images']))
        if report['review']:
            print('REVIEW | '+' | '.join(report['review']))
    return 2 if report['review'] else 0


def main():
    q=argparse.ArgumentParser(description=__doc__)
    q.add_argument('command',nargs='?',default='list')
    q.add_argument('argument',nargs='?')
    q.add_argument('--file',type=Path)
    q.add_argument('--quality',choices=QUALITY,default='preview')
    q.add_argument('--final',action='store_true')
    q.add_argument('--plan',action='store_true')
    q.add_argument('--target',choices=NAMES)
    q.add_argument('--view',choices=['landscape','detail'])
    q.add_argument('--size',nargs=2,type=int,metavar=('W','H'))
    q.add_argument('--out',type=Path)
    for flag in ('strict','online','json','linear'):
        q.add_argument('--'+flag,action='store_true')
    a=q.parse_args()
    if a.command=='list':
        print('Surface |',' '.join(SURFACES),'| survey | surface --file JOB.json | flyby | voyager | artemis [online first run]')
        for k,v in studies.NOTES.items():
            print(k,'|',v,'[online]' if k in studies.NETWORK else '')
        return 0
    if a.command=='doctor':
        doctor()
        return 0
    if a.command=='verify':
        if not a.argument:
            q.error('verify requires a result directory or image')
        path=Path(a.argument)
        if path.suffix=='.png':
            if path.name not in read(path.parent/'report.json')['images']:
                raise ValueError('Image not in manifest')
            path=path.parent
        report=verify(path)
        print('checksums OK |',report['summary'], '| review',report['review'])
        return 2 if report['review'] else 0
    if a.command in ('plan','render'):
        a.plan |= a.command=='plan'
        a.name=a.argument or 'surface'
    elif a.argument:
        q.error('Unexpected argument '+a.argument)
    else:
        a.name=a.command
    if a.final:
        a.quality='final'
    p=plan(a)
    if a.plan:
        print(json.dumps(p,separators=(',',':')) if a.json else summary(p))
        return 0
    return run_job(a,p)


if __name__=='__main__':
    try:
        sys.exit(main())
    except (ValueError,TypeError,KeyError,IndexError,OSError,ImportError,RuntimeError,StopIteration) as error:
        sys.exit(f'Solar Render | {error}')
