"""Small public catalog for manual GitHub Actions runs. No free-text prompts."""
import argparse
import json
from pathlib import Path
import shutil

from engine import run

QUALITY = {'Preview': (640, 1), 'Standard': (960, 2), 'Final': (1600, 4)}
WORLDS = ('enceladus', 'europa', 'mars', 'io', 'pluto')
CATALOG = ('Hili', 'Hili-6', 'Hili-24', 'Mahilani', 'Apollo-17', 'Mars',
           'Starter', 'Worlds', 'Europa', 'Enceladus', 'Io', 'Pluto')


def catalog(scene):
    if scene not in CATALOG:
        raise ValueError('Choose a catalog scene')
    if scene in ('Starter', 'Worlds'):
        if scene == 'Starter':
            return json.loads((run.ROOT / 'bodies/starter.json').read_text())
        return [json.loads((run.ROOT / 'bodies' / name / 'scenes/default.json').read_text()) for name in WORLDS]
    if scene.startswith('Hili-'):
        return dict(site='hili', count=int(scene.split('-')[1]))
    return run.parse(scene.replace('-', ' '))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--scene', choices=CATALOG, default='Hili')
    parser.add_argument('--quality', choices=QUALITY, default='Preview')
    parser.add_argument('--out', type=Path, default=Path('results'))
    parser.add_argument('--summary', type=Path)
    args = parser.parse_args()
    plan = catalog(args.scene)
    width, spp = QUALITY[args.quality]
    defaults = dict(width=width, height=width * 4 // 5, spp=spp)
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    jobs = run.expand(plan, defaults)
    (out / 'jobs.json').write_text(json.dumps(jobs, indent=2))
    sky = list(run.inspect_sky(plan, defaults))
    (out / 'framing.json').write_text(json.dumps(sky, indent=2))
    paths = run.run(plan, out, defaults=defaults)
    shutil.copyfile(paths[0], out / 'first.png')
    lines = [f'## {args.scene} · {args.quality}', '',
             'Download **first.png** for a single image or **contact.jpg** for all views. '
             'The batch archive pairs every PNG with its evidence and camera settings.', '',
             '| View | Surface | Sun elevation | Sky targets by Horizons ID |',
             '|---|---|---|---|']
    for i, path in enumerate(paths, 1):
        m = json.loads(path.with_suffix('.json').read_text())
        relief = 'DEM + modeled detail' if m['measured_dem'] else 'Synthetic relief'
        sky_notes = ', '.join(f"{p['id']} {p['state']}" for p in m['framing']['targets'])
        lines.append(f"| {i} | {relief} | {m['geometry']['sun']['el']:.2f}° | {sky_notes or 'None'} |")
    lines += ['', 'Framing checks ignore terrain occlusion, refraction and rings. '
              'These are simulations. The JSON files document assumptions and sources.', '']
    summary = '\n'.join(lines)
    (out / 'report.md').write_text(summary)
    if args.summary:
        with args.summary.open('a', encoding='utf-8') as f:
            f.write(summary)


if __name__ == '__main__':
    main()
