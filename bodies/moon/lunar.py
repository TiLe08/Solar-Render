"""NASA SVS 4720 global relief and color inputs with a pinned local cache."""
import os
import subprocess
import tempfile
import urllib.request
from pathlib import Path

import numpy as np
from PIL import Image, PngImagePlugin

from engine import imaging
from engine.bundle import ROOT, digest
from observations.prepare import SVS

FILES={
    'ldem_16_uint.tif':'45a2b32d56e81ed30db07fead8abc842b249b6511219d9ca2c53f81bc2dc5d62',
    'lroc_color_poles_4k.tif':'918649a7f8ed2f1329b2cd95bb0d25483befdcb60ae1a66db681a637cc21344f',
}
CACHE=ROOT/'.build/maps'


def prepare(online):
    CACHE.mkdir(parents=True,exist_ok=True)
    for name,expected in FILES.items():
        dest=CACHE/name
        if not dest.exists():
            if not online:
                raise ValueError('Missing lunar maps. Use --online once to cache NASA LOLA and LROC (46 MB).')
            with tempfile.TemporaryDirectory(dir=CACHE) as folder:
                tmp=Path(folder)/name
                with urllib.request.urlopen(SVS+name,timeout=120) as raw:
                    tmp.write_bytes(raw.read(48000000))
                if digest(tmp)!=expected:
                    raise ValueError('Unexpected NASA map revision '+name)
                os.replace(tmp,dest)
        if digest(dest)!=expected:
            raise ValueError('Map checksum mismatch '+name)
    return [dict(url=SVS+n,sha256=s) for n,s in FILES.items()]


def render(spec,model,width,final,out,direction,light,right,up,scale):
    with Image.open(CACHE/'ldem_16_uint.tif') as im:
        dem=np.asarray(im,dtype='f')*.0005-10
    with Image.open(CACHE/'lroc_color_poles_4k.tif') as im:
        rgb=np.asarray(im,dtype='f')/255
    rgb=np.where(rgb<=.04045,rgb/12.92,((rgb+.055)/1.055)**2.4)
    if dem.shape!=(2880,5760) or rgb.shape!=(2048,4096,3):
        raise ValueError('Lunar input size changed')
    key=''.join(digest(ROOT/p)[:10] for p in ['engine/globe.cpp','engine/render.cpp','engine/fragments.hpp'])
    exe=ROOT/'.build'/('globe-'+key)
    if not exe.exists():
        with tempfile.TemporaryDirectory(dir=ROOT/'.build') as d:
            tmp=Path(d)/'app'
            subprocess.run(['g++','-std=c++17','-O3','-fopenmp',ROOT/'engine/globe.cpp','-o',tmp],check=True)
            os.replace(tmp,exe)
    side=2 if final else 1
    inputs=[width,side,1737.4,*(direction*model['distance_km']),*light,*right,*up,scale,5760,4096]
    with tempfile.TemporaryFile() as raw:
        raw.write((' '.join(map(str,inputs))+'\n').encode())
        dem.tofile(raw)
        rgb.astype('f',copy=False).tofile(raw)
        raw.seek(0)
        data=subprocess.check_output([exe],stdin=raw)
    frame=np.frombuffer(data,'f').reshape(width,width,3)
    if not np.isfinite(frame).all():
        raise ValueError('Invalid lunar image')
    info=PngImagePlugin.PngInfo()
    info.add_text('Description','Reconstruction | NASA SVS, LROC and LOLA | JPL Horizons')
    Image.fromarray(imaging.develop(frame*spec.get('exposure',1),72)).save(out/'flyby.png',pnginfo=info)
    return dict(observer=model, settings=spec, samples=side*side, elevation_datum_km=1737.4,
                nominal_grid_km=1737.4*np.pi/(180*16),
                assumptions='Apparent subpoints, north up. Assumed surface scattering, point Sun, no Earthshine. '
                'SVS white-balanced mosaic with polar fill, no instrument attitude or passband calibration.')
