"""Solar Render | one concise result per job. See AGENTS.md for examples."""
import argparse
import contextlib
import hashlib
import importlib.util
import json
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import tempfile
import time

from engine.bundle import ROOT, digest, inventory
from engine import setup,studies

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
        raise ValueError('Missing '+', '.join(missing)+'. Run: python solar.py setup')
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


def camera_settings(args):
    photo={k:v for k,v in (('shutter_s',args.shutter),('fstop',args.fstop),('iso',args.iso)) if v is not None}
    if args.track:photo['track']=True
    return photo


def placements(texts):
    models=[]
    for text in texts or []:
        name,*rest=text.split(',')
        try:
            numbers=[float(x) for x in rest]
        except ValueError:
            numbers=[0]
        if len(numbers)==1 or len(numbers)>4:
            raise ValueError('Use --model NAME to have it placed, or --model NAME,EAST,NORTH[,HEADING[,SCALE]] in meters and degrees')
        models.append(dict(name=name,**dict(zip(('east','north','az','scale'),numbers))))
    return models


def visit(args):
    """A scene on any body in bodies/, from the place options on the command line."""
    from engine import place
    p=place.scene(args.name,args.at,args.utc,args.look,args.also or (),args.view or 'landscape',args.lens,placements(args.model),args.online,args.plume or ())
    from observations import atlas,worlds
    if args.aurora:
        raise ValueError('Aurora is set up for Earth landscapes only')
    if args.weather=='real':
        raise ValueError('Recorded weather exists for Earth only. Use clear, a file from library/weather, or settings in a scene file')
    if args.weather or not worlds.find(args.name) and 'air' in atlas.body(args.name):
        p['weather']=args.weather or 'clear'
    if args.stops is not None:p['stops']=args.stops
    photo=camera_settings(args)
    if photo:p['photo']=photo
    return p


def advice(p, online):
    """Where or when the requested target would be visible."""
    from observations import scout
    out=[]
    for label,args in (('from this site',(p['utc'],60.,p.get('lat'),p.get('east'))),('at this minute',(p['utc'],.005))):
        try:
            best=scout.search(p['body'],p['compose']['target'],*args,sun_el=(.3,80),steps=2 if len(args)==2 else 240,online=online)[0]
            out.append(f"Visible {label} at {best['utc']} lat {best['lat']:g} east {best['east']:g}, {best['target_el']} deg high.")
        except (ValueError,KeyError):
            pass
    return ' '.join(out)


def surface_plan(p, online):
    from engine import run
    run.validate(p)
    g=run.geometry(p,online)
    try:
        cam=run.resolved_camera(g,p)
    except ValueError as why:
        if 'clear local horizontal' not in str(why):
            raise
        raise ValueError(f"{why} {advice(p,online)}") from why
    known=run.atlas.bodies()
    air=known.get(g['body'],{}).get('atmosphere')
    bodies=g.get('targets',[g['planet']] if g['planet'] else [])
    for t in bodies:
        t.setdefault('id',g['parent'])
        # Fetch now what the renderer will need, so that rendering itself runs offline.
        run.chart_for(t,cam,p.get('width',640),air,online)
        run.neighbor(g,t,0,online)
    heaven=run.night_sky(g,p,air,online,cam)
    light=run.lighting.resolve(g,{},air,heaven and heaven['ambient'])
    ground=None
    from observations import orbits
    notes=orbits.doubts([g['body'],*(t['id'] for t in bodies)],g['utc'])
    if p.get('terrain')=='auto':
        p['terrain']='real'
        try:
            run.atlas.terrain(known[g['body']],run.terrain.map_lat(g),g['east'],g['radius'],None,online)
        except ValueError as why:
            if 'no data' not in str(why):
                raise
            del p['terrain']
            notes.append('no elevation data at this site, synthetic relief')
    if p.get('terrain')=='real':
        if g['body'] not in known:
            raise ValueError('No elevation source is registered for this body')
        found=run.atlas.terrain(known[g['body']],run.terrain.map_lat(g),g['east'],g['radius'],None,online)
        if not found:
            raise ValueError('No elevation source for this body. Leave out terrain')
        ground=found[1]
    _,placed=run.meshes.place(p.get('models',[]))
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
    if ground:
        dem,sources=True,ground['sources']
    sky=run.framing.report(g,cam,p.get('width',640),p.get('height',512))
    return dict(scene=p,camera=cam,geometry=g,framing=sky,dem=dem,light=light,notes=notes,terrain=ground,models=placed,rasters=rasters,
                pack_sha256=digest(path) if path else None,grid_spacing_m=sp,sources=sources)


def landscape_plan(args, model):
    """Present-day Earth has its own renderer, with air, weather and plants."""
    from engine import landscape
    if set(camera_settings(args))-{'shutter_s'}:
        raise ValueError('Long exposures and fixed camera settings do not work for Earth landscapes yet. Use --stops')
    if args.target or args.strict or args.also or args.plume:
        raise ValueError('An Earth landscape takes --at, --utc, --look sun, moon, milky-way or a comet, --view, --lens, --model, --aurora and --stops')
    if model is not None:
        p=dict(model)
    else:
        p=landscape.scene(args.at,args.utc,args.look,args.view or 'landscape',args.lens,placements(args.model),args.stops,args.weather or 'real',args.aurora)
    if args.shutter is not None:
        if 'aurora' not in p:
            raise ValueError('Earth --shutter integrates aurora motion only. Add --aurora or use --stops')
        p['aurora_seconds']=args.shutter
    width,spp=landscape.QUALITY[args.quality]
    if args.size:
        p['width'],p['height']=args.size
    p.setdefault('width',width)
    p.setdefault('height',round(p['width']*(.625 if 'world' in p else .8)))
    p.setdefault('spp',spp)
    if args.linear:
        p['linear']=True
    return landscape.plan(p,args.online)


def plan(args):
    name=args.name
    quality=args.quality
    width,spp=QUALITY[quality]
    model=read(args.file) if args.file else None
    if isinstance(model,dict) and 'landscape' in model or name=='earth' and not args.file:
        return landscape_plan(args,model)
    from engine import flight
    if name=='hover' or isinstance(model,dict) and 'hover' in model:
        return hover_plan(args,model)
    if isinstance(model,dict) and 'flight' in model or not args.file and flight.flies(name):
        return flight_plan(args,model)
    if args.file and not isinstance(model,dict):
        raise ValueError('Expected one JSON object. Use run.py for batches.')
    placing=any((args.at,args.aurora,args.plume,args.utc,args.look,args.lens,args.model,args.also,args.stops is not None,camera_settings(args)))
    if not placing and name in studies.NOTES:
        if any((args.size,args.target,args.strict,args.linear,args.view,quality=='standard')):
            raise ValueError('Studies have dedicated settings. Use preview or final and see '+studies.guide(name))
        if args.file and name not in {*studies.EXPEDITION,'stellar','cluster'}:
            raise ValueError('This study uses a fixed scenario. See '+studies.guide(name))
        return dict(study=name,quality=quality,guide=studies.guide(name),scope=studies.NOTES[name],
                    requires_network=name in studies.NETWORK,inputs=model,missing=studies.missing(name))
    if not placing and name in ('flyby','artemis','voyager'):
        if name!='flyby' and args.file:
            raise ValueError('Use flyby --file to supply a new geometry.')
        from engine import flyby
        if any((args.size,args.target,args.view,args.strict,args.linear)):
            raise ValueError('Use flyby JSON for geometry and map settings. Choose resolution with --quality.')
        spec=model if args.file else read(ROOT/FLYBYS[name])
        return dict(spec=spec,observer=flyby.resolve(spec,args.online),width=width)
    from observations import atlas,worlds
    if placing or (name not in (*SURFACES,'survey','surface') and (name in {k for d in atlas.bodies().values() for k in (d['key'],*d.get('aliases',[]))} or worlds.find(name))):
        if args.file or args.target:
            raise ValueError('Use --look with a body name. Scene files hold their own place')
        p=visit(args)
        args.view=None
    elif name=='survey':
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
        from engine import guide
        raise ValueError(f"Nothing here is called {name}. {guide.nearest(name)}")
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


def flight_plan(args,model):
    """A camera inside the air of a world without ground."""
    from engine import flight
    if any((args.look,args.also,args.model,args.aurora,args.plume,args.view,args.target,args.strict,args.linear,camera_settings(args))):
        raise ValueError('A flight takes --at, --utc, --altitude, --lens, --weather, --stops, --real-light and --size. See guides/flights.md')
    p=dict(model or dict(flight=args.name))
    if args.at:
        if len(args.at)!=2:
            raise ValueError('Use --at LAT EAST')
        p['lat'],p['east']=map(float,args.at)
    if args.utc:
        p['utc']=args.utc
        p.pop('light',None)
        p.pop('light_distance_au',None)
    if args.altitude is not None:
        p['height_km']=args.altitude
    if args.lens:
        p['camera']=dict(zip(('az','el','hfov'),args.lens))
    if args.weather:
        p['weather']=args.weather
    if args.stops is not None:
        p['stops']=args.stops
    if args.real_light:
        p['real_light']=True
    if args.size:
        p['width'],p['height']=args.size
    p.setdefault('width',1920 if args.quality=='final' else 960)
    p.setdefault('height',round(p['width']*9/16))
    p['quality']=args.quality
    return dict(flight=flight.resolve(p,args.online),asked=p)


def hover_plan(args,model):
    """A camera in space beside an asteroid and its moons."""
    from engine import hover
    if any((args.look,args.also,args.model,args.aurora,args.plume,args.view,args.target,args.strict,args.linear,args.weather,camera_settings(args))):
        raise ValueError('hover takes a body, --beside MOON, --utc, --tilt, --turn, --zoom, --stops and --size, or --at LAT EAST with --altitude KM and --lens')
    if not model and not args.argument:
        raise ValueError('Use: hover BODY, such as hover kleopatra --beside cleoselene')
    p=dict(model or dict(hover=args.argument))
    for k,v in (('utc',args.utc),('beside',args.beside),('tilt',args.tilt),('turn',args.turn),('stops',args.stops),('roll',args.roll),('what_if',args.what_if),('stretch',args.stretch),('altitude_km',args.altitude),('lens',args.lens),('at',args.at and [float(x) for x in args.at])):
        if v is not None:
            p[k]=v
    if args.zoom!=1:
        p['zoom']=args.zoom
    if args.size:
        p['width'],p['height']=args.size
    p.setdefault('width',1920 if args.quality=='final' else 960)
    p.setdefault('height',round(p['width']*.625))
    return dict(hover=hover.resolve(p,args.online),asked=p,quality=args.quality,notes=[])


def summary(p):
    if 'expedition' in p:
        q=p['expedition']
        w,h=q['size']
        return f"{q['title']} | fictional | {q['command']} | {w}x{h}"
    if 'telescope_galaxy' in p:
        return f"{p['telescope_galaxy']} | {p['telescope']} | idealized diffraction"
    if 'hover' in p:
        from engine import hover
        return hover.summary(p['hover'])
    if 'flight' in p:
        from engine import flight
        return flight.summary(p['flight'])
    if 'landscape' in p:
        from engine import landscape
        return landscape.summary(p)
    if 'study' in p:
        return f"{p['scope']} | {p['guide']} | network={p['requires_network']} | missing={p['missing']}"
    if 'observer' in p:
        m=p['observer']
        return f"{m['observer']} | {p['spec']['utc']} | phase {m['phase_deg']:.3f}° | {m['distance_km']:.1f} km | "+('mapped' if 'map' in p['spec'] else 'uniform albedo')
    g,cam=p['geometry'],p['camera']
    lit={t.get('id'):t.get('lit') for t in g.get('targets') or [g['planet'] or {}]}
    sky=', '.join(f"{t['id']} {t['state']}"+(f", {lit[t['id']]:.0%} lit" if lit.get(t['id']) is not None else '') for t in p['framing']['targets'])
    if p['terrain']:
        terrain=f"{p['terrain']['kind']} ~{p['terrain']['spacing_m']:g} m"
    else:
        terrain=f"DEM ~{p['rasters']['dem']['nominal_north_spacing_m']:.0f} m" if p['dem'] else 'synthetic relief'
    if p['light']['kind']!='sun':
        terrain+=' | light: '+p['light']['kind']
    return (f"{g['utc']} | Sun {g['sun']['el']:.1f}° | {terrain} | "
            f"az/el/fov {cam['az']:.1f}/{cam['el']:.1f}/{cam['hfov']:.1f}°"+(' | '+sky if sky else ''))


def starlight(meta):
    if not meta.get('stars'):
        return ''
    n=meta['stars']['bright_enough_in_frame']
    return f' | {n} stars bright enough to show' if n else ' | exposure too short for stars, as in a real photo. --stops 11 shows them over a burnt-out ground'


def exposure_note(meta):
    """The settings of a real camera, for a reader who has one."""
    p=meta.get('photo')
    if not p:
        return ''
    t=p['shutter_s']
    time=f'1/{1/t:.0f} s' if t<.3 else f'{t:.3g} s' if t<120 else f'{t/60:.3g} min' if t<7200 else f'{t/3600:.3g} h'
    turn=p['sky_turns_deg']
    return f" | {time}, f/{p['fstop']:g}, ISO {float(f"{p['iso']:.2g}"):.6g}"+(f', sky turns {turn:.2g} deg' if turn else ', tracked' if p['track'] else '')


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
    if 'expedition' in p:
        command=p['expedition'].get('command')
        if command in ('zeel braid','zeel rush') and 'audit' in meta:
            if meta['audit']['water_fraction'] < .01:
                warnings.append('river occupies less than 1% of the view')
            if meta['audit']['leaf_fraction'] < .002:
                warnings.append('foreground vegetation is barely visible')
        if command in ('zeel ice','zeel vent','zeel veil') and meta.get('audit',{}).get('water_fraction',1)<.005:
            warnings.append('lake or pool is barely visible')
        if command=='zeel moor' and meta.get('audit',{}).get('leaf_fraction',1)<.03:
            warnings.append('grass covers less than 3% of the image')
        if meta['contrast_levels'] < 8:
            warnings.append('very little contrast, check --stops')
        if list(p['expedition']['size']) != [stats['image.png'][k] for k in ('width','height')]:
            warnings.append('unexpected image dimensions')
    if 'landscape' in p:
        from engine import landscape
        warnings+=landscape.review(p,meta)
    if 'scene' in p:
        target=p['scene'].get('compose')
        audit=meta['audit']
        if target:
            hit=next(t for t in audit['targets'] if t['id']==target['target'])
            if hit['blocked_fraction']:
                warnings.append('target occluded')
            if hit['sunlit_pixel_equivalent']<4 and target['target'] not in p['light'].get('eclipsed_by',[]):
                warnings.append('target under four sunlit pixels')
            if target['view']=='landscape' and audit['ground_fraction']<.02:
                warnings.append('under 2% foreground')
        warnings+=p['notes']
        if p['camera']['hfov']>110:
            warnings.append('very wide lens stretches the picture. A site with the target lower in the sky looks more natural')
        if p['scene'].get('survey_m') and audit['ground_fraction']!=1:
            warnings.append('ground coverage incomplete')
    if 'hover' in p:
        warnings+=p['hover']['doubts']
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


def flight_inputs(q):
    """The resolved plan records weather and geometry. Hash only its rendering dependencies."""
    from engine import flight, skies
    if q.get('mist'):
        return sorted(['solar.py','engine/flight.py','engine/mist.py','engine/mist/mist.cpp','engine/aerosol.py','observations/worlds.py',
                       'library/minerals.json','library/worlds/'+q['flight'].rsplit('-',1)[0]+'.json'])
    d=flight.world(q['flight'])
    key=d['key']
    files=['solar.py','engine/flight.py','engine/landscape.py','engine/skies.py','engine/lighting.py',
           'engine/aerosol.py','engine/grown.py','observations/worlds.py','observations/atlas.py']
    files += [str(f.relative_to(ROOT)) for f in (ROOT/'engine/weather').glob('*.[ch]pp')]
    files.append('library/worlds/'+key.rsplit('-',1)[0]+'.json' if d.get('locked') else 'bodies/'+key+'/body.json')
    if 'absorber' in d['air']:
        files.append('library/gases/'+d['air']['absorber']['gas']+'.json')
    types={c['type'] for c in q['weather'].get('clouds',[])}
    files += ['library/clouds/'+name+'.json' for name in types]
    forms={skies.kind(name)['form'] for name in types}
    if forms.intersection({'heaps','storm'}):
        files += [str(f.relative_to(ROOT)) for f in (ROOT/'library/clouds/grown').glob('*.cloud')]
    return sorted(files)


def run_job(args,p):
    from importlib.metadata import version
    if 'expedition' in p:
        # Everything else, including preset values, is in the resolved plan.
        files=['solar.py','engine/expedition.py','engine/spectrum.py']
        if p['expedition'].get('renderer') == 'landscape':
            files = ['solar.py','engine/expedition.py','engine/zeel.py','engine/landscape.py',
                     'engine/lights.hpp','engine/skies.py','engine/grown.py','observations/earth.py',
                     'observations/sky.py','observations/weather.py']
            files += [f for f in inventory() if f.startswith(('engine/earth/', 'engine/weather/', 'engine/rock/'))]
            if 'aurora_seconds' in p['expedition']:
                files+=['engine/aurora.py','engine/aurora.cpp','engine/lights.py','library/auroras/curtains.json']
            files += ['library/clouds/'+cloud['type']+'.json' for cloud in p['expedition']['weather']['clouds']]
        elif 'volume' in p['expedition']:
            files+=['engine/dust.py','engine/astro/kernels.py']
        elif 'telescope' in p['expedition']:
            files+=['engine/nursery.py','engine/telescope.py']
        else:
            files+=['engine/highlands.cpp','engine/aurora.py']
            if 'aurora_seconds' in p['expedition']:
                files+=['engine/aurora.cpp','library/auroras/curtains.json']
    elif 'flight' in p:
        files=flight_inputs(p['flight'])
    else:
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
                    if 'expedition' in p:
                        from engine import expedition
                        meta=expedition.draw(p['expedition'],stage/'image.png')
                        write(stage/'image.json',meta)
                        (stage/'notes.md').write_text(expedition.caption(meta,args.repeat),encoding='utf-8')
                    elif 'telescope_galaxy' in p:
                        from galaxies import portrait
                        _,meta=portrait.render(p['telescope_galaxy'],p['tilt'],p['turn'],p['size'],p['zoom'],
                                               p['stops'],p['samples'],stage/'image.png',linear=p['linear'],telescope=p['telescope'])
                        (stage/'notes.md').write_text(meta['title']+'\n\n'+meta['telescope']['model']+'\n\nSee image.json for data sources and assumptions.\n', encoding='utf-8')
                    elif 'scene' in p:
                        from engine import run
                        png,=run.run(p['scene'],stage)
                        meta=read(png.with_suffix('.json'))
                        png.rename(stage/'image.png')
                        png.with_suffix('.json').rename(stage/'image.json')
                        if png.with_suffix('.npy').exists():
                            png.with_suffix('.npy').rename(stage/'image.npy')
                        for file in ('contact.jpg','batch.json'):
                            (stage/file).unlink()
                    elif 'landscape' in p:
                        from engine import landscape
                        meta=landscape.draw(p,stage/'image.png',args.online)
                        write(stage/'image.json',meta)
                    elif 'hover' in p:
                        from engine import hover
                        meta=hover.draw(p['hover'],stage/'image.png',p['quality'],args.online)
                        write(stage/'image.json',meta)
                    elif 'flight' in p:
                        from engine import flight
                        meta=flight.draw(p['flight'],stage/'image.png',p['flight']['quality'],args.online)
                        write(stage/'image.json',meta)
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
            report=dict(key=key,summary=summary(p)+exposure_note(meta)+starlight(meta),images=stats,review=warnings,
                        elapsed_s=round(time.monotonic()-start,2),versions=versions,
                        toolkit_sha256=hashlib.sha256(json.dumps(inputs,sort_keys=True).encode()).hexdigest(),
                        files={f.name:digest(f) for f in stage.iterdir() if f.is_file()})
            if 'scene' in p or 'landscape' in p:
                from engine import guide
                text=guide.notes(p,meta,report,args.repeat) if 'scene' in p else guide.earth_notes(meta,report,args.repeat)
                (stage/'notes.md').write_text(text,encoding='utf-8')
                report['files']['notes.md']=digest(stage/'notes.md')
            if 'hover' in p:
                from engine import hover
                (stage/'notes.md').write_text(hover.notes(p['hover'],meta,report,args.repeat),encoding='utf-8')
                report['files']['notes.md']=digest(stage/'notes.md')
            if 'flight' in p:
                from engine import flight
                (stage/'notes.md').write_text(flight.notes(p['flight'],meta,report,args.repeat),encoding='utf-8')
                report['files']['notes.md']=digest(stage/'notes.md')
            write(stage/'report.json',report)
            verify(stage,key)
            stage.rename(folder)
    status='cached' if cached else 'rendered'
    if args.json:
        print(json.dumps(report,separators=(',',':')))
    else:
        print(status,'|',report['summary'])
        print(' '.join(str(folder/k) for k in report['images']),'| caption and sources:' if 'notes.md' in report['files'] else '',folder/'notes.md' if 'notes.md' in report['files'] else '')
        if report['review']:
            print('REVIEW | '+' | '.join(report['review']))
    return 2 if report['review'] else 0


def parser():
    q=argparse.ArgumentParser(description=__doc__)
    q.add_argument('command',nargs='?',default='list')
    q.add_argument('argument',nargs='?')
    q.add_argument('extra',nargs='?')
    q.add_argument('--file',type=Path)
    q.add_argument('--quality',choices=QUALITY,default='preview')
    q.add_argument('--final',action='store_true')
    q.add_argument('--plan',action='store_true')
    q.add_argument('--target',choices=NAMES)
    q.add_argument('--view',choices=['landscape','detail'])
    q.add_argument('--at',nargs='+',metavar='LAT EAST',help='coordinates or a named place')
    q.add_argument('--utc',help='like 2027-05-01T10:34Z')
    q.add_argument('--look',metavar='BODY',help='sky object to frame')
    q.add_argument('--also',nargs='+',metavar='BODY',help='more sky objects to draw')
    q.add_argument('--lens',nargs=3,type=float,metavar=('AZ','EL','HFOV'),help='aim the camera by hand')
    q.add_argument('--model',action='append',metavar='NAME,EAST,NORTH,AZ',help='stand a library model on the ground')
    q.add_argument('--weather',metavar='NAME',help='real, clear, or a file from library/weather such as thunderstorm')
    q.add_argument('--aurora',metavar='NAME[,KP]',help='Earth: aurora from library/auroras, such as curtains or substorm,6')
    q.add_argument('--plume',action='append',metavar='NAME',help='Io, Enceladus: a plume from library/plumes, such as prometheus')
    q.add_argument('--real-light',action='store_true',help='flights inside giant planets: two more pictures in true brightness, for a camera set for a sunny day on Earth and for an adapted eye')
    q.add_argument('--altitude',type=float,metavar='KM',help='flights inside giant planets: height above the level of 1 bar, negative below it')
    q.add_argument('--stops',type=float,help='expose longer (+) or shorter (-) than automatic, in factors of two')
    q.add_argument('--shutter',type=float,metavar='SECONDS',help='how long the shutter stays open. Stars leave trails as the ground turns')
    q.add_argument('--fstop',type=float,help='aperture, 2.8 if left out')
    q.add_argument('--iso',type=float,help='sensitivity. Left out, it is chosen for a well exposed picture')
    q.add_argument('--track',action='store_true',help='let the camera follow the stars during a long exposure')
    q.add_argument('--save',type=Path,metavar='JOB.json',help='write the resolved scene for editing')
    q.add_argument('--beside',metavar='MOON',help='hover: the camera floats beyond this moon and looks past it at the asteroid')
    q.add_argument('--orders',type=int,help='dust: number of scattering orders, 1 to 8, default 4')
    q.add_argument('--telescope',choices=('jwst','hst','roman'),help='galaxy or nursery: ideal diffraction on linear RGB')
    q.add_argument('--tilt',type=float,help='galaxy, blackhole, hover: 0 from above, 90 edge-on. Left out with --turn: as seen from Earth')
    q.add_argument('--what-if',metavar='NAME',help='hover: a speculative look from body.json, such as bare-metal or metal-compounds for psyche. The picture is labeled')
    q.add_argument('--stretch',type=float,metavar='TIMES',help='hover: make colors this much stronger, as space agencies do to tell materials apart. The picture says so')
    q.add_argument('--roll',type=float,metavar='DEGREES',help='hover: turn the picture to the left')
    q.add_argument('--zoom',type=float,default=1.,help='galaxy, blackhole, hover: closer')
    q.add_argument('--length',type=float,metavar='METERS',help='adopt: real length of the model')
    q.add_argument('--turn',type=float,metavar='DEGREES',help='galaxy, blackhole, hover: walk around it. adopt: turn the model so that its front points to +y')
    q.add_argument('--days',type=float,default=180.)
    q.add_argument('--size',nargs=2,type=int,metavar=('W','H'))
    q.add_argument('--out',type=Path)
    for flag in ('strict','online','json','linear'):
        q.add_argument('--'+flag,action='store_true')
    return q


def expand(words):
    """Put the options of a tested shot in place of its name."""
    if words and (ROOT/'library/shots.json').exists():
        for s in read(ROOT/'library/shots.json'):
            if s['name']==words[0]:
                return shlex.split(s['run'])+words[1:]
    return words


def main(words=None):
    q=parser()
    words=expand(sys.argv[1:] if words is None else words)
    # `find` takes free text, so it does not go through the option parser.
    if words[:1]==['find']:
        from engine import guide
        for kind,name,_,about,run in guide.find(' '.join(words[1:])):
            print(f'{kind:5} {name} | {about} | {run}')
        return 0
    a=q.parse_args(words)
    if a.orders is not None and a.command!='dust':
        q.error('--orders applies to dust only')
    if a.telescope and a.command not in ('galaxy','nursery'):
        q.error('--telescope is available on galaxy and nursery')
    kept=[w for i,w in enumerate(words) if w!='--out' and (not i or words[i-1]!='--out')]
    a.repeat='python solar.py '+shlex.join([w for i,w in enumerate(kept) if w!='--online' or w not in kept[:i]])
    if a.command=='viewer':
        print(ROOT/'engine/astro/Kerr.html','| open locally in a WebGPU browser')
        return 0
    if a.command in ('zeel','nursery','dust'):
        from engine import expedition
        if a.final:
            a.quality='final'
        a.name=a.command+'-'+(a.argument or {'zeel':'braid','dust':'rift','nursery':a.telescope or 'jwst'}[a.command])
        p=expedition.plan(a)
        if a.plan:
            print(json.dumps(p,separators=(',',':')) if a.json else summary(p))
            return 0
        return run_job(a,p)
    if a.command=='setup':
        setup.install()
        doctor()
        print('Ready. Try: python solar.py shots')
        return 0
    if a.command=='shots':
        from engine import guide
        for s in guide.shots():
            print(f"{s['name']} | {s['title']}")
        print('Run one with python solar.py NAME. Add --plan to see numbers, --final for full quality, or any option to change it')
        return 0
    if a.command=='adopt':
        from engine import adopt
        if not a.argument or not a.extra:
            raise ValueError('Use: adopt FILE.glb NAME --length METERS')
        print(adopt.adopt(a.argument,a.extra,a.length,a.turn or 0.))
        print(f'Fill in the TODO lines of library/models/{a.extra}/model.json, then: python solar.py check {a.extra}')
        return 0
    if a.command=='list':
        from observations import atlas,worlds
        from engine import models
        print('Not sure? python solar.py find WORDS | python solar.py shots')
        print('Any place |',' '.join(d['key'] for d in atlas.bodies().values() if 'ground' in d or d['key']=='earth'),'| '+' '.join(f'{k}-{p}' for k,s in worlds.systems().items() for p in s['planets']))
        print('  python solar.py phobos --at 30 300 --utc 2027-05-01T10:34Z --look mars --online')
        print('Whole galaxies | python solar.py galaxy m51 --tilt 60 --turn 30 | names: python solar.py galaxy')
        print('Black holes | python solar.py blackhole m87 | names: python solar.py blackhole')
        print('Asteroids from space | python solar.py hover kleopatra --beside cleoselene')
        print('Models |',' '.join(sorted(p.parent.name for p in models.LIBRARY.glob('*/model.json'))),'| add --model NAME')
        print('Surface presets |',' '.join(SURFACES),'| survey | surface --file JOB.json | flyby | voyager | artemis [online first run]')
        for k,v in studies.NOTES.items():
            print(k,'|',v,'[online]' if k in studies.NETWORK else '')
        return 0
    if a.command in ('library','check'):
        from engine import library
        problems=library.check(a.argument)
        return 1 if problems else 0
    if a.command=='new':
        from engine import library
        print('Edit',library.new(a.argument,a.extra),'then run: python solar.py check',a.extra,'| guide: CONTRIBUTING.md')
        return 0
    if a.command=='places':
        from observations import atlas
        for d in ([atlas.body(a.argument)] if a.argument else atlas.bodies().values()):
            if 'places' in d:
                print(d['key'],'|',' '.join(f'{k}({v[0]:g},{v[1]:g})' for k,v in d['places'].items()))
        return 0
    if a.command=='scout':
        from observations import atlas,scout
        from engine import place
        from datetime import datetime,timezone
        if a.argument=='earth' and not a.look:
            from engine import landscape
            if not a.at:
                raise ValueError('Use: scout earth --at LAT EAST --online. It finds free views within 900 m')
            for r in landscape.viewpoints(*place.site(atlas.body('earth'),a.at),a.online):
                print(f"--at {r['lat']:.5f} {r['east']:.5f} | {r['elevation_m']} m high, {r['away_m']} m away | best view toward {r['az']} deg | score {r['score']:.1f}")
            return 0
        if not a.argument or not a.look:
            raise ValueError('Use: scout BODY --look TARGET [--at LAT EAST] [--utc START] [--days N] --online')
        d,t=atlas.body(a.argument),atlas.body(a.look)
        start=a.utc or place.begin(d)
        for r in place.suggest(d,t,start,place.site(d,a.at) if a.at else None,a.online,a.days)[:6]:
            print(f"--at {r['lat']:.5f} {r['east']:.5f} --utc {r['utc']} | Sun {r['sun_el']} deg | {t['name']} {r['target_el']} deg high, {r['diameter_deg']} deg wide, {r['lit']:.0%} lit")
        return 0
    if a.command=='galaxy':
        from observations import galaxy
        if not a.argument:
            for k,g in galaxy.galaxies().items():
                print(k,'|',g['title'],'| from telescope images' if 'maps' in g else '| model')
            return 0
        from galaxies import portrait
        size,samples=(tuple(a.size) if a.size else (2400,1800) if a.final else (1000,750)),9 if a.final else 4
        if a.telescope and (a.out is None or a.out.suffix!='.png' or a.plan):
            a.name='galaxy-'+a.argument+'-'+a.telescope
            if a.argument not in galaxy.galaxies():
                raise ValueError('Unknown galaxy '+a.argument)
            if a.final or a.quality=='final':
                a.quality='final'
                size,samples=tuple(a.size or (2400,1800)),9
            p=dict(telescope_galaxy=a.argument,tilt=a.tilt,turn=a.turn,size=size,zoom=a.zoom,
                   stops=a.stops or 0.,samples=samples,linear=a.linear,telescope=a.telescope)
            if a.plan:
                print(json.dumps(p) if a.json else summary(p))
                return 0
            return run_job(a,p)
        path,note=portrait.render(a.argument,a.tilt,a.turn,size,a.zoom,a.stops or 0.,samples,a.out,linear=a.linear,telescope=a.telescope)
        print(f"{path} | {note['title']} | tilt {note['tilt_deg']} turn {note['turn_deg']} | {note['parsecs_per_pixel']} pc per pixel | {note['seconds']} s")
        return 0
    if a.command=='blackhole':
        from black_holes.portrait import portrait
        if not a.argument:
            for k,h in portrait.holes().items():
                print(k,'|',h['title'])
            return 0
        size,samples=(tuple(a.size) if a.size else (2400,1600) if a.final else (900,600)),3 if a.final else 2
        path,note=portrait.render(a.argument,a.tilt,a.turn,size,a.zoom,a.stops or 0.,samples,a.out)
        print(f"{path} | {note['title']} | tilt {note['tilt_deg']} turn {note['turn_deg']} | {note['width_km']:.3g} km wide | {note['seconds']} s")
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
    elif a.argument and a.command!='hover':
        q.error('Unexpected argument '+a.argument)
    else:
        a.name=a.command
    if a.final:
        a.quality='final'
    p=plan(a)
    if a.save:
        write(a.save,p['landscape'] if 'landscape' in p else p['asked'] if 'asked' in p else p['scene'])
    if a.plan:
        print(json.dumps(p,separators=(',',':')) if a.json else summary(p))
        return 0
    return run_job(a,p)


if __name__=='__main__':
    setup.enter()
    try:
        sys.exit(main())
    except (ValueError,TypeError,KeyError,IndexError,OSError,ImportError,RuntimeError,StopIteration) as error:
        sys.exit(f'Solar Render | {error}')
