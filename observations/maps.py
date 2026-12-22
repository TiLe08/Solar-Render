"""Register an already projected, north-up, planetocentric mission raster."""
import argparse
import json
from pathlib import Path
import re
import numpy as np
from PIL import Image
from engine.bundle import ROOT, digest


def convert(recipe, source):
    required={'body','kind','grid','url','sha256','encoding','product','epoch'}
    if set(recipe)-required-{'scale','offset','nodata'} or required-set(recipe):
        raise ValueError('Expected '+', '.join(sorted(required))+' and optional scale, offset, nodata')
    if digest(source)!=recipe['sha256']:
        raise ValueError('Source file checksum mismatch')
    if type(recipe['body'])!=int or recipe['body']<=0:
        raise ValueError('Use a numeric target ID')
    for key in ('url','product','epoch'):
        if not isinstance(recipe[key],str) or not recipe[key].strip():
            raise ValueError('Supply source '+key)
    west,north,ppd=recipe['grid']
    if not np.isfinite([west,north,ppd]).all() or not -90<north<=90 or ppd<=0:
        raise ValueError('Expected west edge in east degrees, north edge and pixels per degree')
    if source.suffix=='.npy':
        raw=np.load(source,allow_pickle=False)
    else:
        with Image.open(source) as im:
            if im.mode not in ('L','RGB','I','F','I;16','I;16B'):
                raise ValueError('Supply one scalar band or RGB without masks or palettes')
            raw=np.asarray(im)
    if not np.all(np.isfinite(raw)) or ('nodata' in recipe and (raw==recipe['nodata']).any()):
        raise ValueError('Nodata present. Supply a valid contiguous crop.')
    kind=recipe['kind']
    if raw.ndim not in (2,3) or min(raw.shape[:2])<2:
        raise ValueError('Check raster shape')
    h,w=raw.shape[:2]
    if w/ppd>360.000001 or north-h/ppd < -90.000001:
        raise ValueError('Grid extends outside the planet')
    values=raw.astype('f')*recipe.get('scale',1)+recipe.get('offset',0)
    if not np.all(np.isfinite(values)):
        raise ValueError('Non-finite scaled data')
    if kind=='dem':
        if raw.ndim!=2 or recipe['encoding']!='meters' or abs(values).max()>40000:
            raise ValueError('Expected one elevation channel scaled to meters')
    elif kind=='albedo':
        if raw.shape!=(h,2*h,3) or north!=90 or abs(180*ppd-h)>1e-6:
            raise ValueError('Expected full globe 2:1, north-up RGB')
        if recipe['encoding']=='srgb':
            values=np.where(values<.04045,values/12.92,((np.maximum(values,0)+.055)/1.055)**2.4)
        elif recipe['encoding']!='linear':
            raise ValueError('Use linear or srgb')
        if values.min()<0 or values.max()>1:
            raise ValueError('Scale global color to [0,1]')
    elif kind=='rgb':
        if raw.shape!=(h,w,3) or recipe['encoding']!='relative' or values.min()<=0 or values.max()>255:
            raise ValueError('Use relative RGB from 1 through 255')
    else:
        raise ValueError('Use dem, rgb or albedo')
    return {kind:values,kind+'_grid':recipe['grid']}


def register(name, manifests):
    if not re.fullmatch('user_[a-zA-Z0-9_-]+',name):
        raise ValueError('Use a name starting with user_')
    records=[]
    data={}
    for path in manifests:
        record=json.loads(path.read_text())
        source=path.parent/record.pop('file')
        if record['kind'] in data:
            raise ValueError('Duplicate layer')
        data.update(convert(record,source))
        records.append(record)
    bodies={r['body'] for r in records}
    if len(bodies)!=1:
        raise ValueError('Each pack covers one body')
    out=ROOT/'data'/(name+'.npz')
    with out.open('xb') as f:
        np.savez_compressed(f,body=bodies.pop(),sources=json.dumps(records),**data)
    return out


if __name__=='__main__':
    q=argparse.ArgumentParser(description=__doc__)
    q.add_argument('name')
    q.add_argument('manifests',type=Path,nargs='+')
    a=q.parse_args()
    print(register(a.name,a.manifests))
