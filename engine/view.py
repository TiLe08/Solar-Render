"""Scene validation, registration, provenance and rendering."""
from observations.sky import *
from observations import terrain
from engine import framing,rubble
from engine import imaging
from engine import lighting,lights,plume,skies,surface,models as meshes
from observations import atlas,clouds,comets,stars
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
    parts=[src,*(ROOT/'engine'/n for n in ('fragments.hpp','mesh.hpp','globe.hpp','ground.hpp','lights.hpp','weather/layer.hpp')),*sorted((ROOT/'engine/rock').glob('*.hpp'))]
    digest=hashlib.sha256(b''.join(p.read_bytes() for p in parts)).hexdigest()[:16]
    exe=work/('renderer-'+digest)
    if not exe.exists():
        # Build aside and rename, so that jobs started together never run a half-written file.
        with tempfile.TemporaryDirectory(dir=work) as d:
            subprocess.run(['g++','-std=c++17','-O3','-fopenmp',str(src),'-o',d+'/renderer'],check=True)
            os.replace(d+'/renderer',exe)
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


def chart_for(p,cam,width,air,online):
    """Surface map of a sky object at the resolution this lens can show."""
    info=atlas.bodies().get(p['id'])
    if air or not info or 'color' in p:return None,None
    return atlas.disk(info,p['diameter']/cam['hfov']*width*(1 if cam['hfov']<90 else .7)*pi,online)


def night_sky(g,params,air,online,cam=None):
    if not params.get('stars') or air:return None
    try:return stars.sky(g,online,cam,params.get('width',1000))
    except ValueError as why:print('Stars left out:',why)


def neighbor(g,p,index,online,pixel=None):
    """Plate model of a small body that hangs close overhead, as triangles in local meters."""
    from observations import ephemeris,orbits,relief,shape
    d=orbits.small().get(p['id'],{})
    if 'shape' not in d or 'body' not in g or 'eye_kpc' in g:return None
    made='relief' in d['shape']
    # Below some ten pixels nobody can tell its shape from a globe.
    if p['diameter']<(1 if not made or not pixel else 8*degrees(pixel)):return None
    if made and pixel:v,t,source=shape.fine(d,p['distance_km']*pixel*1.1,online)
    else:v,t,source=shape.coarse(d,online)
    e=ephemeris.shared(online);et=ephemeris.seconds(g['utc'])
    pos,enu=ephemeris.stand(g['body'],e.radii(g['body']),g['lat'],g['east'],0.,online)
    far=e.state(p['id'],et)[0]-e.state(g['body'],et)[0]
    q=((v@e.frame(p['id'],et)+far)@e.frame(g['body'],et).T-pos)@enu.T*1000
    corner=relief.normals(q,t);f=q[t]
    corner=corner[t];strewn=0;tone=np.zeros(0)
    if pixel and 'blocks' in d['shape']:
        near=np.linalg.norm(q,axis=1).min()
        pole=np.array([0,0,1.])@e.frame(p['id'],et)@e.frame(g['body'],et).T@enu.T
        more,turned,tone,strewn=rubble.strew(q,t,d['shape']['blocks'],np.zeros(3),pole,max(4.,2.5*near*pixel))
        f=np.concatenate((f,more));corner=np.concatenate((corner,turned))
    m=len(f);color=p.get('color') or d['disk']['color']
    rows=np.empty((m,15),'f');rows[:,:9]=f.reshape(m,9);rows[:,9:]=[*color,0,1e9,index]
    if made:  # Shaded by the law of the ground, so its color is that of the ground too.
        rows[:,9:12]=np.multiply.outer(relief.shade(v,t,d['shape']['relief']),p.get('color') or d['ground']['albedo']);rows[:,12]=2
    rows[len(t):,9:12]*=tone[:,None];rows[len(t):,12]=1  # Marks blocks, which carry no smaller stones.
    skin=np.zeros((m,16),'f');skin[:,:9]=corner.reshape(m,9);skin[:,15]=-1
    return rows,skin,dict(name=d['name'],triangles=m,modeled_blocks=strewn,blocks_credit=d['shape'].get('blocks',{}).get('credit'),credit=d['shape']['credit'],url=source['url'],sha256=source['sha256'],
                          **(dict(relief='The whole shape is invented' if 'invented' in d['shape'] else 'Craters and hills smaller than the shape model are invented') if made else {}))


def draw(g,params,exe,out,online=False):
    k=g['site'];triton=g['body']==801
    name=params.get('pack') or (k if k in SITES else None)
    if name and not re.fullmatch('[a-zA-Z0-9_-]+',name):raise ValueError('Pack must be a basename')
    tile,sp,sources,dem=grid(g,ROOT/'data'/(name+'.npz') if name else None)
    if params.get('strict') and not dem:raise ValueError('Measured DEM required. No checked elevation pack at this site.')
    cam=resolved_camera(g,params)
    w,h=params['width'],params['height'];spp=params['spp'];seed=params.get('seed',84)
    known=atlas.bodies()
    own=known.get(g['body'],{})
    air=own.get('atmosphere')
    material=params.get('material','ice' if triton else 'rock')
    base=params.get('albedo',[.79,.766,.75] if material=='ice' else [.17,.158,.15])
    haze=params.get('haze',.23 if triton else 0)
    rough=params.get('roughness',1 if triton else .79)
    exposure=params.get('exposure',.69 if material=='ice' else 3.4)
    automatic='exposure' not in params or exposure=='auto'
    if exposure=='auto':exposure=own.get('ground',{}).get('exposure',3.4)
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
    bodies=g.get('targets',[g['planet']] if g['planet'] else [])
    for p in bodies:p.setdefault('id',g['parent'])
    mean={p['id']:p.get('color') or known.get(p['id'],{}).get('disk',{}).get('color') or ([.25,.29,.36] if p['id']==399 else [.4]*3) for p in bodies}
    heaven=night_sky(g,params,air,online,cam)
    light=lighting.resolve(g,mean,air,heaven and heaven['ambient'])
    breathing=params.get('air',own.get('air')) if 'weather' in params else None
    if 'weather' in params and not breathing:raise ValueError('This world has no air on record. Add air to the scene or to its body.json, or leave out weather')
    if breathing:
        # A computed sky: gas, dust and clouds. The Sun lights it from below the horizon too.
        folder=tempfile.TemporaryDirectory();s=direction(g['sun']['az'],g['sun']['el']).tolist()
        heavens=skies.compute(folder.name,breathing,g['radius'],[(s,light['share'])] if g['sun']['el']>-12 else [],{k:cam[k] for k in ('az','el','hfov')},w,h,base,params['weather'],params.get('star_k',0),2.,spp,seed)
        light=dict(light,kind='sun',beam=heavens['beam'],direction=s,diameter=g['sun']['diameter'])
    if automatic and light['kind']!='diffuse sky':
        # Expose for the light there is, as a camera would. Full Sun keeps the old value.
        # Under starlight alone the sky outshines the ground, so expose for the Milky Way.
        if light['kind']=='starlight':exposure=.055/heaven['bright']
        elif breathing:exposure=min(1e12,exposure*.6/max(1e-12,.6*max(light['beam'])*max(0,light['direction'][2])+max(heavens['sky_light']))**.95)
        else:exposure=min(1e12,exposure/max(max(light['beam']),1e-12)**.97)
    if breathing and automatic:
        # A camera that looks toward the Sun closes its shutter sooner, so that the glow keeps its color.
        glow=skies.picture(folder.name)[...,:3]@np.array([.2126,.7152,.0722])
        exposure=min(exposure,1.7/max(1e-12,float(np.percentile(glow,96))))
    smoke=plume.paint(params['plumes'],g,cam,w,h,seed) if params.get('plumes') else None
    if smoke and automatic:
        # A sunlit plume over dark ground is the subject, so it must not burn out.
        exposure=min(exposure,1.1/max(1e-12,float(np.percentile(smoke[0].max(2),98))))
    if 'surface' in params and automatic:exposure*=.66  # This ground is lit from all sides, so it needs less.
    exposure*=2**params.get('stops',0)
    exposure,photo=lighting.photograph(params.get('photo',{}),g,exposure) if 'photo' in params else (exposure,None)
    drift=np.zeros(3)
    if photo and heaven and not photo['track']:
        drift=stars.turning(g,online)*photo['shutter_s']
    if photo:
        photo.update(sky_turns_deg=float(np.degrees(np.linalg.norm(drift))),
                     note='Stars and Milky Way move during the exposure. Sun, planets and shadows stand at its middle.' if drift.any() else
                     'Sky as if the camera followed the stars, ground as if it stood still. Photographers join two exposures for this.' if photo['track'] else 'Nothing moves.')
    levels,ground=None,None
    if params.get('terrain')=='real':
        found=atlas.terrain(own,terrain.map_lat(g),g['east'],g['radius'],None,online)
        if not found:raise ValueError('No elevation source for this body. Leave out terrain, or add one to its body.json.')
        levels,ground=found
        sources,dem,sp=ground['sources'],True,levels[0][0]
    values=[w,h,spp,seed,cam['az'],cam['el'],cam['hfov'],len(tile),sp,g['radius'],rough,haze,exposure,int(material=='rock'),
          *([-v for v in vent] if vent else [0,0]),*base,*params.get('sky_rgb',[.56,.69,.89]),*vec(g['sun']),g['sun']['diameter']]
    values.append(len(bodies))
    models=[]
    for p in sorted(bodies,key=lambda x:-x['distance_km']):
        num=p.get('id',g['parent'])
        rgb=p.get('color',{899:[.345,.552,.652],399:[.035,.13,.29],699:[.78,.65,.45],599:[.73,.63,.54]}.get(num) or known.get(num,{}).get('disk',{}).get('color') or [.5,.49,.48])
        rings=p.get('rings',{899:[41000,63000,.003],699:[74500,137000,.72]}.get(num) or known.get(num,{}).get('disk',{}).get('rings',[0,0,0]))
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
        if breathing:os.replace(Path(folder.name)/'air',Path(d)/'air');folder.cleanup()
        def out3(v):return [float(x) for x in v]
        values+=[*out3(light['beam']),*out3(light['direction']),light['diameter'],params.get('craters',0),
                 int(bool(air) or light['kind']=='starlight'),*out3(air['sky_rgb'] if air else [0,0,0]),air['sight_m'] if air else 1e30]
        for m,p in zip(models,sorted(bodies,key=lambda x:-x['distance_km'])):
            info=known.get(m['id'])
            chart,source=chart_for(p,cam,w,air,online)
            q=radians(p.get('sub_east',0))
            # Longitude zero in local axes, from the pole and the direction back to the viewer.
            pole=np.array(p['pole_enu']);back=-direction(p['az'],p['el'])
            meridian=back-pole*(back@pole);size=np.linalg.norm(meridian)
            meridian=meridian/size if size>1e-9 else unit(np.cross(pole,[.3,.5,.8]))
            prime=meridian*cos(q)-np.cross(pole,meridian)*sin(q)
            band=info['disk'].get('atmosphere_limb',0) if info and 'color' not in p else (1 if m['id'] in (399,599,699,799,899) else .3)
            if chart is not None:chart.astype('f').tofile(path.parent/f"disk{m['id']}")
            m.update(map=source)
            values+=[band,*out3(prime),*(chart.shape[1::-1] if chart is not None else (0,0))]
        values.append(len(levels or []))
        for i,(step,cells) in enumerate(levels or []):
            cells.astype('f').tofile(path.parent/f'level{i}');values+=[len(cells),float(step)]
        rows,placed=meshes.place(params.get('models',[]))
        dressed=meshes.dress(params['models'],rows) if len(rows) else None
        for i,p in enumerate(sorted(bodies,key=lambda x:-x['distance_km'])):
            close=neighbor(g,p,i,online,radians(cam['hfov'])/w)
            if close:
                skin=dressed[1] if dressed else np.tile(np.array([0.]*15+[-1],'f'),(len(rows),1))
                dressed=np.concatenate((dressed[0] if dressed else rows,close[0])),np.concatenate((skin,close[1])),dressed[2] if dressed else []
                placed.append(close[2])
        if dressed:rows=dressed[0]
        rows.tofile(path.parent/'mesh');values.append(len(rows))
        if len(rows):
            values.append(len(dressed[2]) if dressed else -1)
            if dressed:
                dressed[1].tofile(path.parent/'skin')
                for i,im in enumerate(dressed[2]):
                    im.tofile(path.parent/f'image{i}');values+=[im.shape[1],im.shape[0]]
        values.append(params.get('boulders',0))
        earth=next((p for p in bodies if p.get('id')==399 and 'color' not in p),None) if not air else None
        cover,weather=clouds.chart(g['utc'],earth['diameter']/cam['hfov']*w*pi,online) if earth else (None,None)
        if cover is not None:
            cover.tofile(path.parent/'clouds')
            next(m for m in models if m['id']==399)['clouds']=weather
        values+=list(cover.shape[1::-1]) if cover is not None else [0,0]
        values.append(int(light['kind']=='starlight'))
        if heaven:heaven['report']['bright_enough_in_frame']=stars.count(heaven,cam,w,h,exposure,drift)
        values.append(len(heaven['rows']) if heaven else 0)
        if heaven:
            heaven['rows'].tofile(path.parent/'stars');heaven['glow'].tofile(path.parent/'glow')
            values+=[*heaven['glow'].shape[1::-1]]+[x for axis in heaven['axes'] for x in out3(axis)]+out3(drift)
        seen=[]
        if heaven and (params.get('comets') or g['sun']['el']<0):seen=lights.sky(g,cam,w,h,path.parent,params.get('comets',()),seed,online)
        if params.get('plumes'):
            lights.write(path.parent/'close',cam,*smoke)
        values+=surface.numbers(params.get('surface'),g,base,material,air or haze>.6,w,spp,ground,air)
        subprocess.run([str(exe),str(path),str(raw),str(path.parent/'stats'),str(path.parent)],input=' '.join(map(str,values)),text=True,check=True)
        a=np.fromfile(raw,dtype='f').reshape(h,w,3)
        if not np.isfinite(a).all():raise ValueError('Non-finite output')
        profile=params.get('profile','classic')
        rgb=imaging.develop(imaging.burn(a) if breathing else a, seed, profile)
        audit=imaging.audit(path.parent/'stats',w*h,spp)
    if survey is not None and audit['ground_fraction']!=1:
        raise ValueError('Incomplete terrain coverage in survey render')
    if params.get('linear'):np.save(out.with_suffix('.npy'),a)
    im=Image.fromarray(rgb)
    info=PngImagePlugin.PngInfo();info.add(b'sRGB',b'\x00');info.add_text('Description','Scientific visualization / modeled appearance. See paired JSON for evidence and assumptions.')
    im.save(out,pnginfo=info)
    return dict(light=light,photo=photo,**(dict(air=heavens) if breathing else {}),stars=heaven and heaven['report'],terrain=ground,comets=seen,plumes={k:plume.plumes()[k] for k in params.get('plumes',[])},placed_models=placed,geometry=g,camera=cam,audit=audit,survey=survey,profile=profile,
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
