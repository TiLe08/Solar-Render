"""One registry for the bundled scene-specific engines. Commands are fixed in code."""
import ctypes
import urllib.request
from bundle import digest
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
EXPEDITION = {'jets':'Enceladus', 'miranda':'Miranda', 'titan':'Titan',
              'glacier':'Pluto', 'solar-euv':'Sun'}
PILLAN = {'pillan':'floor', 'pillan-near':'near', 'pillan-wide':'render'}
EARTH = {'devonian':(1200,2,3840,14), 'hadean':(1280,3,3840,8),
         'zanclean':(1280,3,3840,7)}
NETWORK = {*PILLAN, 'dis-mons'}
NOTES = {
    'jets':'Enceladus polar curtains | illustrative fracture paths',
    'miranda':'Miranda canyon and Uranus | hypothetical fault system',
    'titan':'Titan occultation | assumed aerosol column',
    'glacier':'Pluto glacier | synthetic terrain',
    'solar-euv':'Solar arcade | false-color EUV',
    'devonian':'Givetian dusk | assumed orbit, terrain and vegetation',
    'hadean':'Early Earth summit | two hypothetical atmospheres',
    'zanclean':'Noto Canyon flood | surveyed controls, modeled flow',
    'pillan':'Pillan ground views | hypothetical lava falls',
    'pillan-wide':'Pillan overview and plume | hypothetical flow',
    'pillan-near':'Pillan close-up | hypothetical flow',
    'dis-mons':'Jupiter above Io | two inferred mountain profiles',
    'last-sky':'Black hole infall | synthetic galaxy',
    'stellar':'TIC 147346546 | candidate lens, hypothetical viewpoint',
    'cluster':'Quasar and cluster | synthetic mass and light distributions',
}


def guide(name):
    if name in EXPEDITION:
        return 'expedition/Viewpoints.md'
    directory = {'stellar':'lensing', 'cluster':'toolkit/cluster_lens', 'dis-mons':'dis_mons'}.get(name,name)
    return ('pillan' if name in PILLAN else directory)+'/README.md'


def missing(name):
    deps = []
    if name not in {'stellar','devonian','zanclean'} and not importlib.util.find_spec('scipy'):
        deps.append('scipy')
    if name in EARTH:
        try:
            ctypes.CDLL('libembree4.so.4')
        except OSError:
            deps.append('libembree4.so.4')
    if name=='last-sky' and not shutil.which('convert'):
        deps.append('ImageMagick convert')
    return deps


def science_inputs(name, online, work):
    """Reuse pinned public mission files across isolated runs and quality changes."""
    if name in PILLAN:
        from pillan.model import URL,HASH
        assets={'Galileo.jpg':dict(url=URL, sha256=HASH)}
        subdir={'floor':'ground','near':'near','render':'pillan'}[PILLAN[name]]
    elif name=='dis-mons':
        assets=json.loads((ROOT/'dis_mons/sources.json').read_text())
        subdir='dis-mons'
    else:
        return
    cache=ROOT/'.build/inputs'
    cache.mkdir(parents=True,exist_ok=True)
    target=work/'.build'/subdir
    target.mkdir(parents=True,exist_ok=True)
    for filename,source in assets.items():
        dest=cache/filename
        if not dest.exists():
            if not online:
                raise ValueError(f'{name} needs {filename}. Use --online once.')
            with tempfile.TemporaryDirectory(dir=cache) as tmp:
                path=Path(tmp)/filename
                with urllib.request.urlopen(source['url'],timeout=150) as response:
                    path.write_bytes(response.read(40000000))
                if digest(path)!=source['sha256']:
                    raise ValueError('Upstream product changed '+filename)
                os.replace(path,dest)
        if digest(dest)!=source['sha256']:
            raise ValueError('Check cached mission file '+filename)
        shutil.copyfile(dest,target/filename)


def render(name, final, out, log, files, online=False, model=None):
    """Run in isolation so scripts with fixed output names cannot overwrite other jobs."""
    if missing(name):
        raise ValueError('Missing '+', '.join(missing(name)))
    quality='final' if final else 'preview'
    python=sys.executable
    env=dict(os.environ, PATH=str(Path(python).parent)+os.pathsep+os.environ.get('PATH',''),
             OPENBLAS_NUM_THREADS='1')
    with tempfile.TemporaryDirectory() as work:
        root=Path(work).resolve()
        science_inputs(name,online,root)
        for rel in files:
            dest=root/rel
            dest.parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(ROOT/rel,dest)
        def execute(*args, folder='.'):
            subprocess.run(list(map(str,args)), cwd=root/folder, stdout=log,
                           stderr=subprocess.STDOUT, env=env, check=True)
        if model is not None:
            (root/'input.json').write_text(json.dumps(model))
        if name in EXPEDITION:
            settings=['--settings','input.json'] if model is not None else []
            width=(3840 if name=='jets' else 2560) if final else 640
            execute(python,'expedition/render.py',EXPEDITION[name],'--width',width,'--out',out,*settings)
        elif name=='stellar':
            options=['--model','input.json'] if model is not None else []
            execute(python,'-m','lensing.render','stills' if final else 'preview','--out',out,*options)
        elif name=='cluster':
            execute('bash','toolkit/cluster_lens/build.sh')
            options=['--scene','input.json'] if model is not None else []
            execute(python,'-m','toolkit.cluster_lens.render','--width',4096 if final else 640,
                    '--out',out/'cluster',*options)
            execute(python,'-m','toolkit.cluster_lens.check',out/'cluster.json')
        elif name in EARTH:
            execute('sh','build.sh',folder=name)
            w, spp = EARTH[name][2:] if final else EARTH[name][:2]
            script = 'drive.py' if name=='zanclean' else 'make.py'
            execute(python,script,name,w,spp,folder=name)
            if name!='zanclean':
                execute(python,'audit.py',name,folder=name)
            for path in (root/name).glob(name+'*'):
                if path.suffix in ('.png','.json','.txt'):
                    shutil.copyfile(path,out/path.name)
        elif name=='last-sky':
            execute('bash','last-sky/make.sh','still' if final else 'preview')
            png='The-Last-Sky.png' if final else 'preview.png'
            shutil.copyfile(root/'last-sky'/png,out/'last-sky.png')
            shutil.copyfile(root/'last-sky/model.json',out/'last-sky.json')
        else:
            if name in PILLAN:
                execute('bash','pillan/'+PILLAN[name]+'.sh',quality)
            elif name=='dis-mons':
                execute('bash','dis_mons/above.sh','both',quality,'0.85')
            else:
                raise ValueError('Unknown study')
            for path in (root/'results').glob('*/*'):
                if path.suffix in ('.png','.json','.csv'):
                    shutil.copyfile(path,out/path.name)
