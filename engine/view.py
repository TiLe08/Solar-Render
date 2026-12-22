"""Scene validation, registration, provenance and rendering."""
from observations.sky import *
from observations import terrain
from engine import framing
from engine import imaging
import subprocess,os,tempfile,shutil
from PIL import Image,ImageFilter,PngImagePlugin

def grid(g,path):
    n=513
    spacing=min(155,g['radius']*.08/(n//2))
    tile=np.ones((n,n,4),'f');tile[:,:,0]=0
    if not path:return tile,spacing,[],False
    with np.load(path,allow_pickle=False) as pack:
        known={'hili':801,'mahilani':801,'apollo17':301}
        if int(pack['body'] if 'body' in pack else known.get(path.stem,0))!=g['body']:raise ValueError('Pack is for a different body or lacks a body ID')
        if not {'dem','rgb'}.intersection(pack.files):raise ValueError('Pack must have DEM or RGB data')
        y,x=np.mgrid[-256:257,-256:257]*spacing/g['radius']
        lat=radians(terrain.map_lat(g))
        z=np.sqrt(1-x*x-y*y)
        l=np.degrees(np.arcsin(z*sin(lat)+y*cos(lat)))
        b=g['east']+np.degrees(np.arctan2(x,z*cos(lat)-y*sin(lat)))
        for key in ('rgb','dem'):
            if key not in pack: continue
            data=pack[key].astype('d')
            if (data.ndim!=(3 if key=='rgb' else 2) or min(data.shape[:2])<2
                    or (key=='rgb' and data.shape[2]!=3)):
                raise ValueError('Check raster dimensions')
            west,north,ppd=pack[key+'_grid']
            if not np.isfinite([west,north,ppd]).all() or ppd<=0:
                raise ValueError('Invalid raster georeferencing')
            i=((b-west+180)%360-180)*ppd-.5
            if data.shape[1]/ppd>=359.999:
                i=(b-west)%360*ppd-.5
                data=np.concatenate((data[:,-1:],data,data[:,:1]),axis=1);i+=1
            j=(north-l)*ppd-.5
            if i.min()<0 or j.min()<0 or i.max()>=data.shape[1]-1 or j.max()>=data.shape[0]-1:
                raise ValueError(f'{key} coverage is smaller than the rendered patch, or projection is incorrect')
            u,v=i.astype(int),j.astype(int);a=i-u;c=j-v
            if key=='rgb':a=a[...,None];c=c[...,None]
            vals=(data[v,u]*(1-a)+data[v,u+1]*a)*(1-c)+(data[v+1,u]*(1-a)+data[v+1,u+1]*a)*c
            if not np.all(np.isfinite(data)):raise ValueError('Nodata inside patch')
            if key=='rgb':
                if vals.min()<=0 or vals.max()>255:raise ValueError('Check RGB tile range / nodata')
                tile[:,:,1:]=vals/np.mean(data)
            else:
                if abs(vals).max()>40000:raise ValueError('Check DEM datum, units, nodata')
                tile[:,:,0]=vals
        return tile,spacing,json.loads(str(pack['sources'])),'dem' in pack

def camera(g,frame):
    k=g['site'];i=g['station']
    if k=='hili':
        az=[322,321,329,312,319,333][i];el=[6,10,6,9,6,13][i];fov=[69,74,73,71,72,78][i]
    elif k=='mahilani':az=356 if i!=3 else 334;el=15;fov=82 if i!=3 else 93
    elif k=='apollo17':az=239;el=19;fov=87
    else:az=0;el=5;fov=74
    if frame==1:az+=7;el-=6;fov+=13
    if frame==2:
        if g['vent_xy_m']:
            x,y=g['vent_xy_m'];az=degrees(atan2(x,y));el=degrees(atan2(8000,hypot(x,y)))*.5;fov=el*3+13
        else:az+=42;fov=60;el=5
    if frame==3:
        if g['planet']:
            az=g['planet']['az']+[0,3,-4,0,-6,5][i];el=g['planet']['el']-[.6,4,0,0,2,7][i]
            fov=max(12,g['planet']['diameter']*[3,4,3.8,1.55,5,5.5][i])
        else:az+=90;el=4;fov=46
    return dict(az=az%360,el=el,hfov=fov)

def build(work):
    src=ROOT/'engine/render.cpp'
    digest=hashlib.sha256(src.read_bytes()+(ROOT/'engine/fragments.hpp').read_bytes()).hexdigest()[:16]
    exe=work/('renderer-'+digest)
    if not exe.exists():
        subprocess.run(['g++','-std=c++17','-O3','-fopenmp',str(src),'-o',str(exe)],check=True)
    return exe

def resolved_camera(g, params):
    if 'compose' in params:
        return framing.compose(g, params['compose'], params['width'], params['height'])
    cam = camera(g, params.get('frame', 0))
    cam.update(params.get('camera', {}))
    return cam


def survey_check(g, p, tile, spacing):
    """Bound the most oblique corner against the lowest terrain in the patch."""
    cam=resolved_camera(g,p)
    tx=tan(radians(cam['hfov']/2))
    ty=tx*p['height']/p['width']
    angle=radians(cam['el'])
    down=(-sin(angle)-ty*cos(angle))/sqrt(1+tx*tx+ty*ty)
    extent=spacing*(len(tile)//2-2)
    drop=float(tile[len(tile)//2,len(tile)//2,0])-float(tile[:,:,0].min())
    depth=p['survey_m']+drop+extent**2/(2*g['radius'])
    if down<=0 or depth/down>=extent*.94:
        raise ValueError('Survey rays may leave the DEM patch. Look down more, narrow hfov or fly lower.')
    return dict(max_range_bound_m=depth/down, patch_radius_m=extent,
                local_sun_parallax_bound_arcsec=degrees(asin(p['survey_m']/(g['sun']['au']*149597870700.)))*3600)


def draw(g,params,exe,out):
    k=g['site'];triton=g['body']==801
    name=params.get('pack') or (k if k in SITES else None)
    if name and not re.fullmatch('[a-zA-Z0-9_-]+',name):raise ValueError('Pack must be a basename')
    tile,sp,sources,dem=grid(g,ROOT/'data'/(name+'.npz') if name else None)
    if params.get('strict') and not dem:raise ValueError('Measured DEM required. No checked elevation pack at this site.')
    cam=resolved_camera(g,params)
    w,h=params['width'],params['height'];spp=params['spp'];seed=params.get('seed',84)
    material=params.get('material','ice' if triton else 'rock')
    base=params.get('albedo',[.79,.766,.75] if material=='ice' else [.17,.158,.15])
    haze=params.get('haze',.23 if triton else 0)
    rough=params.get('roughness',1 if triton else .79)
    exposure=params.get('exposure',.69 if material=='ice' else 3.4)
    vent=g['vent_xy_m']
    extras=[dict(type='plume',east=vent[0],north=vent[1],radius=445,height=8000,az=270,length=110000,density=.51)] if vent else []
    feats=params.get('features',extras)
    survey=None
    if 'survey_m' in params:
        if not dem:raise ValueError('Survey requires DEM')
        survey=survey_check(g,params,tile,sp)
        feats=[]
        rough=0
    def vec(p):return direction(p['az'],p['el']).tolist()
    values=[w,h,spp,seed,cam['az'],cam['el'],cam['hfov'],len(tile),sp,g['radius'],rough,haze,exposure,int(material=='rock'),
          *([-v for v in vent] if vent else [0,0]),*base,*params.get('sky_rgb',[.56,.69,.89]),*vec(g['sun']),g['sun']['diameter']]
    bodies=g.get('targets',[g['planet']] if g['planet'] else [])
    values.append(len(bodies))
    models=[]
    for p in sorted(bodies,key=lambda x:-x['distance_km']):
        num=p.get('id',g['parent'])
        rgb=p.get('color',{899:[.345,.552,.652],399:[.035,.13,.29],699:[.78,.65,.45],599:[.73,.63,.54]}.get(num,[.5,.49,.48]))
        rings=p.get('rings',{899:[41000,63000,.003],699:[74500,137000,.72]}.get(num,[0,0,0]))
        models.append(dict(id=num,linear_rgb=rgb,rings=rings))
        values.extend([num,*vec(p),*p['solar_enu'],*p['pole_enu'],*rgb,p['distance_km'],*p['radii_km'],*rings])
    values.append(len(feats))
    for f in feats:
        values.extend([['plume','crater','hill','ridge'].index(f['type']),f['east'],f['north'],f['radius'],f['height'],
                       f.get('az',270),f.get('length',10000),f.get('density',1)])
    density=params.get('fragment_density',(.27 if material=='ice' else 1.)*min(rough,1.))
    values.extend([density,params.get('survey_m',1.6)])
    with tempfile.TemporaryDirectory() as d:
        path=Path(d)/'ground';tile.tofile(path);raw=Path(d)/'rgb'
        subprocess.run([str(exe),str(path),str(raw),str(path.parent/'stats')],input=' '.join(map(str,values)),text=True,check=True)
        a=np.fromfile(raw,dtype='f').reshape(h,w,3)
        if not np.isfinite(a).all():raise ValueError('Non-finite output')
        profile=params.get('profile','classic')
        rgb=imaging.develop(a, seed, profile)
        audit=imaging.audit(path.parent/'stats',w*h,spp)
    if survey is not None and audit['ground_fraction']!=1:
        raise ValueError('Incomplete terrain coverage in survey render')
    if params.get('linear'):np.save(out.with_suffix('.npy'),a)
    im=Image.fromarray(rgb)
    info=PngImagePlugin.PngInfo();info.add(b'sRGB',b'\x00');info.add_text('Description','Scientific visualization / modeled appearance. See paired JSON for evidence and assumptions.')
    im.save(out,pnginfo=info)
    return dict(geometry=g,camera=cam,audit=audit,survey=survey,profile=profile,
                lighting='Uniform solar disk samples' if spp>1 else 'Central solar ray',
                settings=params,features=feats,source_files=sources,measured_dem=dem,
                framing=framing.report(g,cam,w,h),sky_models=models,pack=name,grid_center_height_m=float(tile[len(tile)//2,len(tile)//2,0]),
                terrain_sources={'hili':'https://planetarynames.wr.usgs.gov/Feature/2504','mahilani':'https://planetarynames.wr.usgs.gov/Feature/3590','apollo17':'https://svs.gsfc.nasa.gov/4720/'}.get(k),
                grid_spacing_m=sp,fragment_density=density,albedo=base,haze=haze,roughness=rough,exposure=exposure,seed=seed,
                caveats=['Fragment sizes, shapes, locations and deposits are synthetic.',
                         'Simulated camera, colors, scattering, clouds, ring visibility and subpixel surface.',
                         'Raster relief only. Ground-site solar direction used at camera height.' if survey else ('DEM plus synthetic detail' if dem else 'No measured elevations. Synthetic relief.'),
                         'Surface map only modulates relative color.' if np.ptp(tile[:,:,1:])>0 else 'No surface image map.',
                         'Feature morphologies are illustrative. No confirmation of activity at other epochs.'])
