"""Rebuild small, georeferenced site packs from NASA source files."""
from pathlib import Path
import numpy as np
from PIL import Image
import hashlib, json, sys, io, urllib.request, time
ROOT=Path(__file__).resolve().parents[1]
SVS='https://assets.science.nasa.gov/content/dam/science/cds/svs/a000000/a004700/a004720/'
PIA='https://assets.science.nasa.gov/content/dam/science/psd/photojournal/pia/pia18/pia18668/PIA18668.jpg'

def download(url,interval=None):
    req=urllib.request.Request(url)
    if interval:
        req.add_header('Range','bytes=%d-%d'%interval)
    with urllib.request.urlopen(req,timeout=120) as r:
        if interval and not r.headers.get('Content-Range','').startswith('bytes %d-%d/'%interval):
            raise ValueError(f'Unexpected strip {interval} {r.status} {r.headers}')
        return r.read()

def build(local=False):
    Image.MAX_IMAGE_PIXELS=110000000
    def read(path,url,interval=None):
        data=Path(path).read_bytes() if local else download(url,interval)
        sources.append(dict(url=url,byte_range=interval,sha256=hashlib.sha256(data).hexdigest()))
        return data
    sources=[]
    im=Image.open(io.BytesIO(read('full.jpg',PIA)))
    assert im.size==(14138,7069)
    for name,lat,lon in [('hili',-57,35),('mahilani',-50.5,-.5)]:
        w,h=im.size
        x=round(w*(lon+180)/360)-240
        y=round(h*(90-lat)/180)-128
        tile=np.array(im.crop((x,y,x+480,y+256)))
        # Remove the engraved one-pixel graticule and adjacent JPEG ringing.
        for axis,start in [(1,x),(0,y)]:
            v=tile.swapaxes(0,axis)
            for i in range(1,12):
                j=round(i*w/12)-start
                if 4<j<len(v)-4:
                    for k in range(-3,4):
                        v[j+k]=v[j-4]*(.5-k/8)+v[j+4]*(.5+k/8)
        np.savez_compressed(ROOT/'data'/f'{name}.npz',rgb=tile,
            rgb_grid=[180*x/h-180,90-180*y/h,h/180],sources=json.dumps(sources))
    sources=[]
    # SVS LOLA TIFF uncompressed little-endian uint16, one scanline per strip.
    url=SVS+'ldem_64_uint.tif'
    head=read('moon.tif',url,(0,4095))
    tail=read('tail.bin',url,(530841608,530934145))
    assert head[:8]==bytes.fromhex('49492a000800a41f')
    import struct
    tags={t:(ty,n,val) for t,ty,n,val in struct.iter_unpack('<HHII',tail[2:2+12*int.from_bytes(tail[:2],'little')])}
    assert (tags[256][-1],tags[257][-1],tags[258][-1],tags[259][-1],tags[278][-1])==(23040,11520,16,1,1)
    offsets=np.frombuffer(tail,dtype='<u4',offset=tags[273][-1]-530841608,count=11520)
    assert np.all(offsets==8+46080*np.arange(11520))
    strip=read('apollo.bin',url,(198000000,212999999))
    y,x=4310,13350
    z=np.ndarray((290,280),dtype='<u2',buffer=strip,offset=8+y*46080+x*2-198000000,strides=(46080,2))
    im=Image.open(io.BytesIO(read('lroc.tif',SVS+'lroc_color_poles_4k.tif')))
    assert im.size==(4096,2048)
    np.savez_compressed(ROOT/'data'/'apollo17.npz',rgb=np.array(im.crop((2360,756,2440,836))),
      rgb_grid=[2360*360/4096-180,90-756*360/4096,4096/360],dem=z.astype('f')*.5-10000,
      dem_grid=[x/64-180,90-y/64,64],sources=json.dumps(sources))
if __name__=='__main__': build('--local' in sys.argv)
