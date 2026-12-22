"""One-prompt and JSON batch driver. Python 3.10+ and a C++17/OpenMP compiler."""
from engine.view import *
from observations import worlds
import argparse,sys,traceback
from PIL import ImageDraw

SOURCES=tuple('engine/'+n for n in ('run.py','rock/landforms.hpp','view.py','render.cpp','fragments.hpp','mesh.hpp','globe.hpp','framing.py','lighting.py','models.py','limb.py','imaging.py','rubble.py','skies.py','aerosol.py','weather/layer.hpp','lights.hpp','lights.py','comet.py','plume.py','plume.cpp','aurora.py','weather/sky.cpp','weather/heaven.hpp','weather/low.hpp','weather/clouds.hpp','weather/air.hpp','weather/core.hpp','surface.py','ground.hpp','rock/basics.hpp','rock/erosion.hpp','rock/craters.hpp','rock/relief.hpp','rock/pyramid.hpp','rock/stones.hpp'))+tuple(
    'observations/'+n for n in ('atlas.py','clouds.py','orbits.py','worlds.py','stars.py','zodiacal.py','comets.py','galaxy.py','ephemeris.py','raster.py','shape.py','sky.py','terrain.py','prepare.py'))

def parse(text):
    s=text.strip()
    if s.startswith(('[','{')):return json.loads(s)
    names=[k for k in [*SITES,'europa','io','enceladus','mars','pluto'] if re.search(r'\b'+k.replace('17',r'\s*17')+r'\b',s,re.I)]
    if len(names)!=1:raise ValueError('Specify one preset, or paste the scene JSON described in guides/ground-scenes.md.')
    name=names[0]
    plan=({'site':name} if name in SITES else json.loads((ROOT/'bodies'/name/'scenes/default.json').read_text()))
    date=re.search(r'\b(\d{4}-\d\d-\d\d[T ]\d\d:\d\dZ)\b',s)
    if date:plan['utc']=date[1].replace(' ','T')
    elif re.search(r'\b(?:1[5-9]|2[0-9])\d{2}\b',s):
        year=re.search(r'\b(?:1[5-9]|2[0-9])\d{2}\b',s)[0]
        if year!=plan.get('utc',SITES.get(name,[None,'0000'])[-1])[:4]:raise ValueError('Use an exact UTC timestamp like 2025-01-02T00:00Z.')
    if re.search(r'\b(?:measured|actual|real)\s+(?:dem|elevations?|topography)\b',s,re.I):plan['strict']=True
    for key in ('station','frame','seed','count'):
        m=re.search(r'\b'+key+r'\s*=?\s*(\d+)\b',s,re.I)
        if m:plan[key]=int(m[1])
    plan['prompt']=s
    print('Preset match only. Check the resolved settings. Free prose does not create new features.',file=sys.stderr,flush=True)
    return plan

def checked(obj,keys):
    if not isinstance(obj,dict):raise ValueError('Expected JSON object')
    extras=set(obj)-set(keys.split())
    if extras:raise ValueError('Unknown settings: '+str(sorted(extras)))

def number(v,lo,hi):
    if type(v) not in [float,int] or not lo<=v<=hi:raise ValueError(f'Expected {lo} to {hi}, got {v!r}')

def rgb(v):
    if type(v)!=list or len(v)!=3:raise ValueError('Use three linear RGB channels')
    for x in v:number(x,0,1)

def validate(p):
    checked(p,'name site utc station frame body lat east targets camera width height spp seed prompt features pack material roughness fragment_density albedo haze sky_rgb exposure strict linear notes compose profile survey_m terrain craters boulders models world stars stops photo weather air surface plumes comets')
    if 'surface' in p:surface.check(p['surface'])
    if not isinstance(p.get('plumes',[]),list) or not isinstance(p.get('comets',[]),list):raise ValueError('plumes and comets are lists of names')
    for k in p.get('plumes',[]):plume.check(k,p.get('body'))
    if set(p.get('comets',[]))-set(comets.comets()):raise ValueError('comets lists names from library/comets')
    if p.get('profile','classic') not in ('classic','photo'):
        raise ValueError('Choose classic or photo profile')
    if 'compose' in p:
        c=p['compose']
        checked(c,'target view')
        if type(c.get('target'))!=int or c['target']<=0 or c.get('view') not in ('landscape','detail'):
            raise ValueError('compose requires target ID and landscape or detail view')
        if 'camera' in p or 'frame' in p:
            raise ValueError('Use compose or a manual camera/frame, never both')
    if 'survey_m' in p:
        number(p['survey_m'],10,20000)
        if ('compose' in p or 'frame' in p or p.get('targets') or p.get('features')
                or p.get('roughness',0) or p.get('fragment_density',0)):
            raise ValueError('Survey mode requires DEM only, no sky targets or added relief.')
        if p.get('camera',{}).get('el',0)>=0:
            raise ValueError('Survey camera must point down into the mapped terrain.')
    if 'site' in p:
        if p['site'] not in SITES or any(k in p for k in ('lat','east','body','targets')):raise ValueError('Use a preset site OR explicit location.')
    else:
        if 'station' in p:raise ValueError('No station for custom coordinates')
        number(p['lat'],-90,90);number(p['east'],-360,360)
        if 'world' in p:
            if 'body' in p or 'targets' in p or 'terrain' in p:raise ValueError('A world scene has no body, targets or measured terrain')
        elif type(p['body'])!=int or p['body']<=0:raise ValueError('Use a numeric Horizons body ID')
        if 'utc' not in p:raise ValueError('Custom sites require utc')
    if 'pack' in p and (not isinstance(p['pack'],str) or not re.fullmatch('[a-zA-Z0-9_-]+',p['pack'])):
        raise ValueError('Use a data pack basename.')
    for field in ('name','prompt','notes'):
        if field in p and not isinstance(p[field],str):raise ValueError('Expected text for '+field)
    for field in ('features','targets'):
        if field in p and not isinstance(p[field],list):raise ValueError('Expected list for '+field)
    if 'utc' in p:datetime.strptime(p['utc'],'%Y-%m-%dT%H:%MZ')
    if p.get('site') in ('hili','mahilani') and p.get('utc',SITES[p['site']][-1])!=SITES[p['site']][-1] and 'features' not in p:
        raise ValueError('Activity outside the preset epoch is uncertain. Set features to [] or explicitly specify a hypothetical plume.')
    for key,lo,hi in [('frame',0,3),('station',0,5),('width',64,8192),('height',64,8192),('spp',1,64),('seed',0,2**32-1)]:
        if key in p:
            if type(p[key])!=int:raise ValueError('Expected integer '+key)
            number(p[key],lo,hi)
    for k in ['linear','strict','stars']:
        if k in p and type(p[k])!=bool:raise ValueError('Expected boolean '+k)
    if p.get('material','rock') not in ('rock','ice'):raise ValueError('Supported materials are rock and ice')
    for key in ('sky_rgb','albedo'):
        if key in p:rgb(p[key])
    for key,lo,hi in [('roughness',0,2),('fragment_density',0,4),('craters',0,1),('boulders',0,4),('haze',0,4),('stops',-20,20)]:
        if key in p:number(p[key],lo,hi)
    if 'photo' in p:
        checked(p['photo'],'shutter_s fstop iso track')
        for key,lo,hi in [('shutter_s',1e-6,86400*30),('fstop',.5,128),('iso',.001,1e8)]:
            if key in p['photo']:number(p['photo'][key],lo,hi)
        if type(p['photo'].get('track',False))!=bool:raise ValueError('Expected boolean track')
    if 'air' in p:skies.check_air(p['air'])
    if 'weather' in p:skies.check_weather(p['weather'])
    if p.get('exposure')!='auto' and 'exposure' in p:number(p['exposure'],.0001,1e6)
    if p.get('terrain','real') not in ('real','auto'):raise ValueError('terrain accepts real or auto. Leave it out for synthetic relief')
    if 'terrain' in p and ('pack' in p or 'survey_m' in p):raise ValueError('Use terrain or a local pack, never both')
    if not isinstance(p.get('models',[]),list):raise ValueError('Expected list for models')
    for m in p.get('models',[]):
        checked(m,'name east north up az scale')
        for key,lo,hi in [('east',-5000,5000),('north',-5000,5000),('up',-100,1000),('az',-360,360),('scale',.001,1000)]:
            if key in m:number(m[key],lo,hi)
    cam=p.get('camera',{});checked(cam,'az el hfov')
    for key,lo,hi in [('az',-360,360),('el',-90,90),('hfov',1,145)]:
        if key in cam:number(cam[key],lo,hi)
    if p.get('site')=='apollo17' and p.get('station',0)!=0:
        raise ValueError('Apollo 17 supports station 0')
    ids=set()
    for t in p.get('targets',[]):
        checked(t,'id color rings')
        if type(t['id'])!=int or t['id']<=0 or t['id'] in [10,p.get('body')]:raise ValueError('Invalid sky target')
        if t['id'] in ids:raise ValueError('Duplicate target ID')
        ids.add(t['id'])
        if 'color' in t:rgb(t['color'])
        if 'rings' in t:
            a,b,c=t['rings'];number(a,0,1e7);number(b,a,1e7);number(c,0,1)
    for f in p.get('features',[]):
        checked(f,'type east north height radius length az density')
        if f['type'] not in ('crater','hill','plume','ridge'):raise ValueError('Unsupported feature type '+str(f['type']))
        for key in ('east','north'):number(f[key],-39000,39000)
        for key in ('radius','height'):number(f[key],.01,40000)
        number(f.get('az',0),-360,360);number(f.get('length',1),.01,200000);number(f.get('density',1),0,100)

def expand(plan,default):
    jobs=[]
    for item in (plan if isinstance(plan,list) else [plan]):
        p={**default,**item}
        count=p.pop('count',1)
        if type(count)!=int or not 1<=count<=96:raise ValueError('Use count 1 to 96')
        if count>1 and ('station' in p or 'frame' in p or 'camera' in p):raise ValueError('Use count for an automatic preset sweep, or submit a list of individual poses.')
        if count>1 and p.get('site') not in ('hili','mahilani','apollo17'):raise ValueError('Custom locations use a list of explicit cameras.')
        if count>(4 if p.get('site')=='apollo17' else 24):raise ValueError('Up to 24 different plume views or 4 lunar views per sweep.')
        for i in range(count):
            job=dict(p)
            if count>1:job.update(station=i%6 if p['site']!='apollo17' else 0,frame=i//6 if p['site']!='apollo17' else i)
            validate(job);jobs.append(job)
    if not jobs:raise ValueError('Empty batch')
    return jobs

def sheet(paths,out):
    if not paths:return
    n=min(4,len(paths));canvas=Image.new('RGB',(n*338,((len(paths)+n-1)//n)*284),'#11171d')
    drawtext=ImageDraw.Draw(canvas)
    for i,path in enumerate(paths):
        x=i%n*338;y=i//n*284
        with Image.open(path) as im:
            im.thumbnail((322,244));canvas.paste(im,(x+(338-im.width)//2,y+(252-im.height)//2))
        drawtext.text((x+12,y+255),path.stem,fill='#cddced')
    canvas.save(out/'contact.jpg',quality=92)

def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def geometry(p, online):
    g=worlds.geometry(p) if 'world' in p else solution(p['site'],p.get('station',0),p.get('utc'),online) if 'site' in p else custom(p,online)
    if 'survey_m' in p:
        # Keep the solar ephemeris origin explicit. No distant body is drawn.
        g.update(planet=None, targets=[], survey_height_above_ground_m=p['survey_m'])
    return g


def inspect_sky(plan, defaults, online=False):
    """Resolve sky positions without building the renderer or loading terrain."""
    for p in expand(plan, defaults):
        g = geometry(p, online)
        cam = resolved_camera(g, p)
        yield dict(site=p.get('name',g['site']), station=g['station'], utc=g['utc'],
                   camera=cam, sun_elevation=g['sun']['el'],
                   framing=framing.report(g,cam,p['width'],p['height']))


def run(plan,out,online=False,strict=False,defaults=None,resolve=False):
    jobs=expand(plan,defaults or dict(width=960,height=768,spp=2))
    if resolve:print(json.dumps(jobs,indent=2));return
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    version={n:digest(ROOT/n) for n in SOURCES}
    work=ROOT/'.build';work.mkdir(exist_ok=True)
    exe=build(work);paths=[];log=[]
    for i,p in enumerate(jobs,1):
        p['strict']=strict or 'survey_m' in p or p.get('strict',False)
        start=time.monotonic()
        try:
            g=geometry(p, online)
            if p.get('pack')=='auto':
                p['pack']=terrain.fetch(g,online)
            if p['strict'] and not (p.get('pack') or g['site']=='apollo17'):raise ValueError('Measured DEM required. No checked elevation pack at this site.')
            pack=p.get('pack',g['site'])
            if not re.fullmatch('[a-zA-Z0-9_-]+',pack):raise ValueError('Invalid pack name')
            fp=ROOT/'data'/(pack+'.npz')
            if fp.exists() and pack!='custom':
                p['pack']=pack
            key=hashlib.sha256(json.dumps([p,g,version,digest(fp) if fp.exists() else None],sort_keys=True).encode()).hexdigest()[:12]
            name=re.sub('[^a-zA-Z0-9_-]','_',p.get('name',g['site']))[:32]
            file=out/f'{i:03}-{name}-{key}.png';meta=file.with_suffix('.json')
            previous={}
            if meta.exists():
                try:previous=json.loads(meta.read_text())
                except ValueError:pass
            linear_file=file.with_suffix('.npy')
            linear_ok=not p.get('linear') or (linear_file.exists() and previous.get('linear_sha256')==digest(linear_file))
            if file.exists() and linear_ok and previous.get('png_sha256')==digest(file) and previous.get('settings')==p and 'audit' in previous:
                state='cached'
            else:
                print(f'[{i}/{len(jobs)}] {name}  {g["utc"]}   Sun {g["sun"]["el"]:.2f} deg',flush=True)
                info=draw(g,p,exe,file,online)
                if p.get('linear'):info['linear_sha256']=digest(linear_file)
                if fp.exists():info['pack_sha256']=digest(fp)
                info.update(png_sha256=digest(file),code_sha256=version)
                tmp=meta.with_suffix('.tmp');tmp.write_text(json.dumps(info,indent=2));tmp.replace(meta)
                state='rendered'
            paths.append(file)
            row=dict(file=file.name,status=state,seconds=round(time.monotonic()-start,3))
        except Exception as e:
            row=dict(job=i,error=str(e),status='error',request=p)
        log.append(row);print(row,flush=True)
        (out/'batch.json').write_text(json.dumps(log,indent=2))
    sheet(paths,out)
    if len(paths)!=len(jobs):raise RuntimeError('Some scenes failed. See batch.json. Successful scenes are retained.')
    return paths

def main():
    q=argparse.ArgumentParser(description=__doc__)
    group=q.add_mutually_exclusive_group(required=True)
    group.add_argument('--prompt');group.add_argument('--file',type=Path)
    q.add_argument('--online',action='store_true');q.add_argument('--strict',action='store_true')
    q.add_argument('--resolve',action='store_true');q.add_argument('--out',default='results')
    q.add_argument('--inspect-sky',action='store_true',
                   help='Check disk framing before rendering, without DEM lookups.')
    q.add_argument('--width',type=int,default=960);q.add_argument('--height',type=int)
    q.add_argument('--spp',type=int,default=2)
    a=q.parse_args()
    plan=parse(a.prompt) if a.prompt else json.loads(a.file.read_text())
    defaults = dict(width=a.width,height=a.height or round(a.width*.8),spp=a.spp)
    if a.inspect_sky:
        print(json.dumps(list(inspect_sky(plan, defaults, a.online)), indent=2))
    else:
        run(plan,a.out,a.online,a.strict,defaults,a.resolve)
if __name__=='__main__':main()
