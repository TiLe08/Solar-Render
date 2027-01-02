"""Fictional glacial valley on the shared landscape renderer. All lengths in metres."""
import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates

from engine import landscape
from observations import earth, sky


def ramp(lo, hi, x):
    u = np.clip((x-lo)/(hi-lo), 0, 1)
    return u*u*(3-2*u)


def carve(z, step):
    """Erode uplands along the steepest drainage paths, without lowering the floodplain."""
    slope = np.zeros_like(z)
    dst = np.arange(z.size, dtype=np.int32).reshape(z.shape)
    cells = dst.copy()
    for u,v in [(0,1),(1,0),(0,-1),(-1,0),(1,1),(1,-1),(-1,1),(-1,-1)]:
        gradient = (z-np.roll(z,(u,v),(0,1)))/np.float32(step*np.hypot(u,v))
        move = gradient>slope
        dst[move] = cells[move]-u*z.shape[1]-v
        np.maximum(gradient,slope,out=slope)
    dst[[0,-1],:] = cells[[0,-1],:]
    dst[:,[0,-1]] = cells[:,[0,-1]]
    flow = np.ones_like(z)
    for _ in range(16):
        flow = 1+.93*np.bincount(dst.ravel(),weights=flow.ravel(),minlength=z.size).reshape(z.shape)
    cut = np.log(flow)*np.minimum(.75,slope)*step*.56
    return z-gaussian_filter(cut,.92).astype('f')*ramp(12,75,z)


def sections(width, slope, flow, roughness, gravity, channels=1):
    """Normal depth for equal-depth rectangular branches using Manning in SI."""
    width=np.asarray(width,dtype=float)
    slope=np.asarray(slope,dtype=float)
    if np.any(width<=0) or np.any(slope<=0) or min(flow,roughness,gravity)<=0:
        raise ValueError('Width, slope, discharge, roughness and gravity must be positive')
    lo,hi=np.zeros_like(width),np.full_like(width,64.)
    for _ in range(42):
        depth=(lo+hi)*.5
        area=width*depth
        radius=area/(width+2*channels*depth)
        speed=radius**(2/3)*np.sqrt(slope)/roughness
        deep=area*speed>flow
        lo=np.where(deep,lo,depth)
        hi=np.where(deep,depth,hi)
    if not np.allclose(area*speed,flow,rtol=1.e-7):
        raise ValueError('Normal depth out of modeled range')
    return depth,speed,speed/np.sqrt(gravity*depth)


def stage(y,cfg):
    # The derivative stays positive. Positive y is upstream.
    grade=cfg['grade']
    period=cfg['riffle_scale_m']
    return grade*(y+.68*period*np.sin(y/period)+.16*period*.37*np.sin(y/(.37*period)))


def hydraulic_profile(level,cfg):
    step=level['step']
    wet=level['cover']==earth.WATER
    y=(np.arange(len(wet))-len(wet)//2)*step
    width=wet.sum(1)*step
    valid=(width>0)&(y>=0)
    if valid.sum()<3 or np.any((y>=0)&~valid):
        raise ValueError('A river section in the camera grid has no open channel')
    # Smooth the centerline over several sections to remove cell stair steps.
    def fill(a):
        return np.interp(y,y[valid],a[valid])
    center=step*(wet@np.arange(len(wet)))/np.maximum(1,wet.sum(1))
    tangent=np.gradient(gaussian_filter(fill(center),max(2,7/step)),step)
    stretch=np.hypot(1,tangent)
    slope=np.gradient(stage(y,cfg),step)/stretch
    width=fill(width)/stretch
    branches=fill(np.count_nonzero(np.diff(wet.astype(int),axis=1)==1,axis=1))
    depth,speed,fr=sections(width,slope,cfg['discharge_m3_s'],cfg['manning_n'],cfg['gravity'],branches)
    rows=np.column_stack((depth,speed,fr,tangent,slope))
    def span(a):
        return [float(a[valid].min()),float(a[valid].max())]
    return rows,dict(depth_m=span(depth),velocity_m_s=span(speed),froude=span(fr),
                     max_discharge_error_m3_s=float(np.max(abs(width*depth*speed-cfg['discharge_m3_s']))),
                     stations=int(valid.sum()),interval_m=step,missing_stations=int(((y>=0)&~valid).sum()))


def grids(seed, scene='braid', cfg=None):
    # All levels sample the same continuous field. A short overlapping band
    # at each grid boundary blends to the coarser drainage solution.
    rng=np.random.default_rng(seed)
    atlas=rng.standard_normal((512,512),dtype=np.float32)
    n=earth.SIZE//2
    j,i=np.mgrid[-n:n+1,-n:n+1].astype('f')
    levels=[]
    steps=(.5,2.,10.,40.,160.,1000.) if scene in ('rush','vent') else earth.STEPS
    for step in reversed(steps):
        x,y=i*step,j*step
        def noise(scale,off=0):
            return map_coordinates(atlas, (y/scale+73*off+32,x/scale+115*off+119),
                                   order=1, mode='grid-wrap')
        a,b,c=noise(1050),noise(465,1),noise(166,2)
        d,e,f=noise(74,3), noise(28,4), noise(11,5)
        rough = 105*a+50*b+17*c+6*d+2.6*e+.85*f
        # A long U-shaped valley with hanging tributaries and step-like lava beds.
        axis=132+195*np.sin(y/930)-.115*y
        side=np.abs(x-axis+50*c+18*d+135*b)
        high=ramp(410,2250,side)
        end=ramp(3950,8650,y+270*b)
        ridge=1-np.minimum(1,abs(.43*a+.18*b+.12*c))
        z=np.maximum(high,end)*(605+378*ridge+1.6*rough)
        flank=ramp(80,475,side+43*b)*np.maximum(0,64+rough*.57)
        z+=flank
        # Dark scarp with a shoulder and a broken cap. Its scree grades into turf.
        xfault=-x-310-.087*y+49*b+16*c+5*d+1.6*e
        extent=ramp(50,820,y)*ramp(3800,1560,y+300*a)
        z+=extent*(ramp(-360,220,xfault)*175+
                   ramp(-90,108,xfault)*(152+21*b+11*c)+
                   ramp(84,336,xfault)*93)
        z=np.maximum(z,0)
        z+=ramp(15,220,z)*(8*np.sin(z/14)+11*c+4*d+1.6*e+.82*f)
        # River islands, abandoned channels, low banks and alluvial fans.
        river=63+95*np.sin(y/155-.45)+53*np.sin(y/400+.15)+20*np.sin(y/59)+5*d+2.3*e
        if scene=='braid':
            river+=ramp(280,-20,y)*(279+.03*y-river)
        delta=x-river
        width=32+9*c+5*d+25*np.sin(y/210)**2
        bank=abs(delta)-width
        bar=15-abs(delta-11*b-18*np.sin(y/54))+5*d+3*e+2*f
        bank-=17*ramp(1580,580,y)*ramp(160,335,y)
        bank=np.maximum(bank,bar-40*ramp(413,195,y))
        plain=1.6+np.maximum(0,bank)*.043+2.85*c+1.2*d+.5*e+.17*f
        z+=np.maximum(0,plain)*ramp(-4,48,bank)
        z+=np.maximum(0,bank*.015)*ramp(560,130,bank)
        # The viewpoint is a grazed lip on the west side of the floodplain.
        z+=ramp(300,660,x)*ramp(1980,330,y)*(93+rough*.42)
        z*=1-ramp(100,190,y)*ramp(165,0,bank)*ramp(4900,3700,y)
        r=np.hypot(x,y)
        scarp=y+.63*x+ramp(12,115,r)*(9*c+4*d)
        z+=ramp(48,170,bank)*ramp(790,300,bank)*ramp(1900,700,y)*(19+21*b+7*c+3.7*d)
        z*=ramp(105,265,r)
        z+=ramp(235,-68,scarp)*ramp(490,155,abs(x))*124
        z+=ramp(17,0,r)*(.47*y+.19*x)
        z+=ramp(105,0,r)*(.32*e+.18*f+.09*noise(4,6))
        ice=None
        if scene=='braid':
            # Leave a channel through each bar; reconnect sections at the toes of the slopes.
            bank=np.minimum(bank,abs(delta+32)-np.clip(13-2*e,10,20))
            z*=1-ramp(184,250,y)*ramp(22,-1,bank)*ramp(3700,3200,y)
            z+=ramp(140,310,y)*ramp(3300,2700,y)*ramp(-2,6,bank)*(.56+.18*e+.14*f).clip(.2,1.1)
        elif scene=='rush':
            # The observer stands just above the west bank.
            center=9.6+2.6*np.sin(y/16)+.07*y+6*np.sin(y/65)
            bank=abs(x-center)-(6.6+1.05*np.sin(y/10)+.62*f+.34*noise(3,8))
            z*=ramp(110,390,r)
            z*=1-ramp(115,0,bank)*ramp(1010,455,y)
            z+=ramp(-.25,4,bank)*(.64+.17*f+.07*noise(2.4,8))
            z+=np.maximum(0,bank)*(.105+.018*c)*ramp(1650,180,r)
            z+=ramp(5,68,bank)*ramp(580,140,r)*(4.7+2.6*e+1.2*f)
        elif scene in ('ice','veil'):
            # Shore of a glacial lake. Ice is a prescribed surface and static front.
            shore=abs(x-62*np.sin(y/290))-(225+56*c+13*d)
            near=19-y+.32*x+3*f+1.4*noise(5,8)
            bank=np.maximum(near,shore)
            z*=ramp(40,460,r)*ramp(-1,140,bank)
            z+=ramp(-1,58,bank)*(6.6+.95*e+.35*f)+ramp(-.5,8,bank)*(.6+.13*f)
            if scene=='ice':
                across=x-32*np.sin(y/180)-.055*y
                front=y-536-.135*x-.0014*across**2-16*e-5*f
                edge=288+31*c+13*d-abs(across)
                ice=ramp(-10,6,front)*ramp(-9,33,edge)*ramp(4100,2400,y)
                strain=ramp(430,0,front)+ramp(540,845,front)*ramp(1210,990,front)
                crack=np.exp(-np.square(np.sin((y-.00094*across**2+3*f)/7)*4))
                height=41+.155*front+48*ramp(544,950,front)+9*d+5*e+3*f-11*strain*crack
                # Preserve the glacier footprint through erosion and LOD blending.
                # Comparing final elevations with the original ice top exposes red turf
                # in depressions cut below the original surface.
                exposed=(ice>.02)&(height*ice>=z)&(height>0)
                z=np.maximum(z,np.maximum(height,0)*ice)
                bank=np.maximum(bank,front)
                moraine=ramp(11,2,abs(across-49+8*e))+ramp(55,4,edge)
        elif scene=='vent':
            pool=np.hypot((x+5)*.81,y-36)+1.2*f+.6*noise(3.2,8)
            bank=pool-17.5
            z*=ramp(75,345,r)
            z+=ramp(-.5,36,bank)*(3.1+1.32*e+.47*f)+ramp(-.5,8,bank)*.6
            z+=ramp(60,180,r)*ramp(600,280,r)*(11+7*c+3*d)
        elif scene=='moor':
            bank=np.full_like(x,300.)
            z*=ramp(80,450,r)
            z+=32+22*np.sin(y/106+.14*c)*ramp(4,148,r)+ramp(6,140,r)*(16*b+7*c+3*d)
            z+=.95*e+.27*f+.12*noise(4,6)-.165*y*ramp(135,18,r)
        if step<=40:
            z=carve(z,step)
        if levels:
            lv=levels[-1]
            wide=map_coordinates(lv['z'],(j*(step/lv['step'])+n,i*(step/lv['step'])+n),order=1)
            z+=(wide-z)*ramp(.76,.985,np.maximum(abs(i),abs(j))/n)
        z=np.maximum(z,0).astype('f')
        if scene in ('rush','braid'):
            # Maintain the channel after blending height grids. Avoid coarse-cell dams.
            extent=ramp(850,460,y) if scene=='rush' else ramp(3350,2700,y)
            z*=1-extent*ramp(1.3 if scene=='rush' else 28,0,bank)
        water=(z<.22)&(bank<0)
        z[water]=0
        dy,dx=np.gradient(z,step)
        gradient=np.hypot(dy,dx)
        bare=ramp(.40,.91,gradient+.09*e+.06*d+.03*f)
        heath=ramp(-1.6,1.5,.51*b+.45*c+.41*d+.33*e+.17*f)
        moss=ramp(.18,1.3,.57*d+.36*e+.24*f+.17*c)
        frost=ramp(680,825,z+67*c+20*d+12*e-270*gradient)
        rock=(.044+.008*np.sin(z*.31+y*.018)+.006*f+.004*d).clip(.024,.095)
        rgb=np.empty((*x.shape,3),'f')
        # Linear reflectance. Dark wine tussocks, muted rust lichen and basalt.
        for channel,(base,tint,lichen,stone,snow) in enumerate((
                (.042,.18,.16,1.,.75),(.004,.016,.038,.95,.81),(.008,.024,.021,1.07,.87))):
            leaf=base+(tint-base)*heath
            col=leaf+(lichen-leaf)*moss
            col+=(rock*stone-col)*bare
            rgb[...,channel]=col+(snow-col)*frost
        cover=np.full(x.shape,30,'u1')
        cover[moss>.62]=100
        cover[bare>.53]=60
        cover[frost>.5]=70
        if ice is not None:
            rubble=np.clip(moraine*.85+strain*crack*.35,0,1)
            cyan=np.clip(.53+.28*f+.17*e+.19*d-.36*gradient,.04,1)
            for k,(blue,white) in enumerate(zip((.084,.245,.31),(.78,.86,.92))):
                coat=(blue+cyan*(white-blue))*(1-rubble)+rock*rubble
                rgb[...,k]=np.where(exposed,coat,rgb[...,k])
            cover[exposed]=70
        if scene=='rush':
            # Banks of washed gravel with discontinuous vegetation above high water.
            shingle=ramp(1.35,.2,bank+.44*noise(1.8,7)+.21*noise(.57,3))
            rgb+=shingle[...,None]*(np.array([.055,.046,.048],'f')-rgb)
            cover[shingle>.46]=60
        if scene=='vent':
            rim=ramp(7,1,bank+1.5*f)
            rgb+=rim[...,None]*(np.array([.41,.295,.176],'f')-rgb)
            cover[rim>.27]=60
        cover[water]=earth.WATER
        rgb[water]=[.016,.134,.153] if scene=='vent' else [.014,.061,.079] if scene=='ice' else [.014,.042,.049]
        levels.append(dict(step=step,z=z,rgb=rgb,cover=cover,trees=np.zeros_like(cover)))
    if cfg and 'grade' in cfg:
        for lv in levels:
            lv['z']+=stage(np.clip(j[:,0:1]*lv['step'],-500,4100),cfg)
    return levels[::-1]


def river_in_view(level, cam, eye, aspect):
    """Test terrain occlusion at 65 bearings before launching the native renderer."""
    n = level['z'].shape[0]//2
    distance = np.arange(1,n,dtype='f')[:,None]
    half = np.tan(np.deg2rad(cam['hfov']/2))
    bearing = np.arctan(np.linspace(-half,half,65))
    az = np.deg2rad(cam['az'])+bearing
    xy = n+distance*np.array([np.cos(az),np.sin(az)])[:,None,:]
    top = map_coordinates(level['z'],xy,order=1)
    water = map_coordinates(level['cover'],xy,order=0)==earth.WATER
    slope = (top-level['z'][n,n]-eye)/(distance*level['step'])
    visible = slope >= np.maximum.accumulate(slope,axis=0)
    angle = np.arctan(slope/np.cos(bearing))-np.deg2rad(cam['el'])
    return bool(np.any(water & visible & (abs(angle)<np.arctan(half/aspect))))


def draw(p,out):
    scene=p['command'].split()[-1]
    levels=grids(p['seed'],scene,p)
    elevation=float(levels[0]['z'][earth.SIZE//2,earth.SIZE//2])
    w,h=p['size']
    az,el=p['sun']
    cam=dict(az=p.get('az',0.),el=p['pitch'],hfov=p['lens'])
    # A deliberately panoramic crop can exclude the near reach.
    if scene=="braid" and w/h <= 2 and not river_in_view(levels[0],cam,p['eye'],w/h):
        raise ValueError('The Braid camera has lost sight of the river. Check the terrain and pitch.')
    weather=landscape.forecast(dict(world={},weather=p.get('weather','torn-clouds')),False,[])
    weather.update(wind_m_s=p['wind_m_s'],wind_from=p['wind_from'])
    light=dict(az=az,el=el,diameter=.53,squash=1.)
    settings=dict(aod=p['aerosol'],angstrom=1.25,eye=p['eye'],red_turf=1,reconstruct=1,
                  grass_height=.36,grass=1.32,stones=1.3,roughness=1.05,rills=.92,crumble=1.1,
                  stone_share=.19,massive=.32,fetch=.48,cloud_seed=p.get('cloud_seed',43))
    settings.update(air_radius=6371000.,forest_reach=0,grass_height=p['blade_m'])
    if scene=='vent':
        settings.update(vent=p['vent'],jet_speed=p['jet_m_s'],gravity=p['gravity'])
    q=dict(landscape=dict(width=w,height=h,spp=p['samples'],seed=p['seed'],shade=.3,
                          linear=p['linear'],stops=p.get('stops',0)),
           camera=cam,geometry=dict(sun=light,targets=[]),weather=weather,
           air=landscape.atmosphere(weather,elevation,58.,[]),
           sources=[dict(direction=sky.direction(az,el),power=1.)],
           settings=settings,elevation_m=elevation,pressure_hpa=1013.25*np.exp(-elevation/8400),
           land=dict(radius_m=6371000.,spacing_m=8),notes=p['assumptions'])
    physics=dict(gravity_m_s2=p['gravity'],radius_m=q['land']['radius_m'],elevation_m=elevation,
                 surface_pressure_hpa=float(q['pressure_hpa']),grid_steps_m=[lv['step'] for lv in levels])
    if 'grade' in p:
        rows,physics['hydraulics']=hydraulic_profile(levels[0],p)
        q.update(sections=rows,origin=-(len(rows)//2)*levels[0]['step'],interval=levels[0]['step'])
    if scene=='vent':
        physics['ballistic_ceiling_m']=p['jet_m_s']**2/(2*p['gravity'])
    if scene=='veil':
        q['sources']=[dict(direction=sky.direction(108,32),power=p['moon_flux'])]
        q['landscape'].update(aurora='curtains,4',lat=64.5,east=28.,aurora_seconds=p['aurora_seconds'])
    result=landscape.draw(q,out,terrain=(levels,np.zeros((0,4),'f')))
    return dict(result,physics=physics)
