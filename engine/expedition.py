"""Reproducible fictional landscape and small-field telescope studies."""
import json
from pathlib import Path
import subprocess
import tempfile

from engine.bundle import ROOT


def landscape(p, w, h, samples, seconds):
    import numpy as np
    from engine import aurora, spectrum
    direct, sky = (None, np.zeros((96, 65, 3))) if p['terrain'] == 3 else spectrum.atmosphere(p['sun'][1], p.get('kelvin', 5350), p.get('aerosol', .06))
    diffuse = sky[65].mean(0)*1.25 + .042
    params = [p['terrain'], w, h, samples, p['lens'], p['pitch'], p['eye'], *p['sun'],
              p['cloud'], p['mist'], p['snow'], p['seed']]
    with tempfile.TemporaryDirectory() as folder:
        layer = Path(folder)/'polar'
        out = Path(folder)/'frame'
        if p['terrain'] == 3:
            direct, diffuse = [.056,.074,.11], [.026,.041,.067]
            cam = dict(az=331., el=p['pitch'], hfov=p['lens'])
            glow, _ = aurora.paint('curtains,4', 64.5, 28., cam, w, h, seed=84,
                                   spp=samples, seconds=seconds, grid=1536)
            rng = np.random.default_rng(42)
            n = round(w*h*.002)
            x, y = rng.integers(0, w, n), rng.integers(0, h, n)
            glow *= 9e5
            glow[y, x] += (rng.pareto(1.35, n)[:, None]+.2)*.08*spectrum.stellar_rgb(rng.uniform(3200, 11000, n))
            glow.tofile(layer)
        values = [*params, *direct, *diffuse, *sky.ravel()]
        subprocess.run([str(aurora.program('highlands')), str(layer), str(out)],
                       input=' '.join(map(str, values)), text=True, check=True)
        return np.fromfile(out, dtype='f8').reshape(h, w, 3)


def plan(a):
    if a.extra:
        raise ValueError('Unexpected argument '+a.extra)
    if a.command == 'dust':
        name = a.argument or 'rift'
        titles = {'rift':'The Copper Rift', 'shell':'The Glass Shell', 'hourglass':'The Indigo Hourglass'}
        if name not in titles:
            raise ValueError('Choose dust rift, dust shell or dust hourglass')
        if a.orders is not None and not 1 <= a.orders <= 8:
            raise ValueError('Use 1 to 8 scattering orders')
        if a.turn is not None and not -360 <= a.turn <= 360:
            raise ValueError('Use --turn between -360 and 360 degrees')
        p = dict(title=titles[name], gain=.64,
                 volume=name, orders=a.orders or 4, rotation=a.turn or 0.,
                 grid={'preview':40, 'standard':64, 'final':96}[a.quality],
                 caption='A synthetic dust volume lit from the left with scattered light and illustrative gas colors.')
    elif a.command == 'nursery':
        if a.argument:
            raise ValueError('Use nursery --telescope jwst, hst or roman')
        name = a.telescope or 'jwst'
        p = dict(title='The Blue Hollow', gain=1.55,
                 caption='A synthetic cluster illuminates a turbulent dust ridge.')
    else:
        choices = json.loads((ROOT/'library/expeditions/zeel.json').read_text())
        name = a.argument or 'braid'
        if name not in choices:
            raise ValueError('Choose from '+', '.join(choices))
        p = choices[name]
    final = a.quality == 'final'
    if any((a.file, a.lens, a.at, a.utc, a.look, a.aurora, a.weather, a.model, a.target,
            a.also, a.iso is not None, a.fstop is not None, a.track, a.tilt is not None,
            a.command != 'dust' and a.turn is not None, a.zoom != 1, a.save)):
        raise ValueError('These presets take --size, --stops, --quality, --linear and --out. Use --shutter on veil.')
    if a.stops is not None and not -40 <= a.stops <= 40:
        raise ValueError('Use --stops between -40 and 40')
    w, h = a.size or ((1920, 1080) if final else (1200, 675) if a.quality == 'standard' else (720, 405))
    if min(w, h) < 64 or max(w, h) > 8192:
        raise ValueError('Use dimensions from 64 to 8192')
    seconds = 8. if a.shutter is None else a.shutter
    if a.shutter is not None and (name != 'veil' or not .001 <= seconds <= 120):
        raise ValueError('--shutter on Zeel needs veil and .001 to 120 seconds')
    note = dict(**p, size=[w, h], fictional=True, command=a.command+' '+name,
                assumptions=['Procedural volcanic terrain, plants, water, steam and clouds. No measured geography.',
                             'Earth-like air with eight-band single scattering and approximate diffuse fill.'])
    if a.command == 'nursery':
        from engine import telescope
        note.update(command='nursery --telescope '+name, telescope=telescope.note(name, 23.04/w),
                    assumptions=['Invented cluster and RGB emission and extinction sheets. Same input field for all pupils.'])
    if a.command == 'dust':
        note.update(assumptions=['3D curl-noise advection, six-direction diffuse sweeps, directional first scattering.',
                                 'Illustrative gas colors, procedural fine filaments and synthetic background stars.'])
    if name == 'veil':
        note.update(aurora_seconds=seconds, aurora='Earth dipole analogue, preset curtains,4. Fixed off-frame moonlight.')
    if p.get('renderer') == 'landscape':
        note.update(stops=a.stops or 0., assumptions=[
            'Invented terrain and plant reflectances. Earth-like gravity, atmospheric composition and stellar spectrum.',
            'Clouds, wind, illumination and material properties are assumed. No observations of Zeel.',
            dict(braid='Steady local Manning sections. Splits share a depth. Surface turbulence and aeration are approximate.',
                 rush='Steady local Manning sections. Breaking waves and aeration are approximate.',
                 ice='Prescribed ice geometry, fractures, debris bands and ice colors. No time evolution.',
                 vent='Ballistic jet envelope and wind-driven droplets with approximate scattering. No subsurface model.',
                 moor='Wind bends the blades in a single static realization.',
                 veil='Earth-like dipole and aurora with fixed off-frame moonlight. No mapped stars.')[name]])
    else:
        note.update(exposure=p['gain']*2**(a.stops or 0.))
    note.update(linear=a.linear,
                samples={'preview':1, 'standard':2, 'final':4}[a.quality] if a.command=='zeel' else 1)
    if p.get('renderer') == 'landscape':
        note['samples'] = {'preview':2, 'standard':4, 'final':6}[a.quality]
    return dict(expedition=note)


def draw(p, out):
    import numpy as np
    from PIL import Image
    from engine import spectrum
    w, h = p['size']
    if p.get('renderer') == 'landscape':
        from engine import zeel
        info = zeel.draw(p, out)
        with Image.open(out) as image:
            info['contrast_levels'] = int(np.ptp(np.asarray(image)))
        return {**p, **info}
    if 'volume' in p:
        from engine import dust
        state = dust.solve(p['volume'], p['grid'], p['orders'])
        light = dust.render(state, p['volume'], w, h, p['rotation'])
        p = dict(p, diagnostics=state[-1])
    elif 'telescope' in p:
        from engine import nursery
        light = nursery.render(w, h, p['telescope']['pupil'])
    else:
        light = landscape(p, w, h, p['samples'], p.get('aurora_seconds', 0))
    if not np.all(np.isfinite(light)):
        raise ValueError('Nonfinite radiance')
    pixels = spectrum.display(light, p['exposure'])
    Image.fromarray(pixels).save(out)
    if p['linear']:
        np.save(out.with_suffix('.npy'), light)
    return dict(p, contrast_levels=int(np.ptp(pixels)))


def caption(p, command):
    timing = f" The curtains move through a {p['aurora_seconds']:g} s exposure." if 'aurora_seconds' in p else ''
    scope = p.get('telescope', {}).get('model', '')
    return (f"# {p['title']}\n\nFictional scene. {p['caption']}{timing}\n\n"
            + ' '.join(p['assumptions'])+' '+scope+f"\n\n`{command}`\n")
