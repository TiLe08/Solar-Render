"""Measure the apparent disk against the rendered sky, without changing the image."""
import hashlib
import json
import sys
from math import cos, radians, sin, tan
from pathlib import Path

import numpy as np
from PIL import Image


def measure(scene, pixels):
    h, w, _ = pixels.shape
    if (w, h) != (scene['width'], scene['height']):
        raise ValueError('Image and metadata resolutions differ')
    u, v = scene['frame']['center_px']
    f = w / (2 * tan(radians(scene['camera']['hfov'] / 2)))
    pitch = radians(scene['camera']['el'])
    forward = np.array([0, cos(pitch), sin(pitch)])
    up = np.array([0, -sin(pitch), cos(pitch)])
    right = np.array([1., 0, 0])
    center = np.array(scene['apparent'])
    east = np.cross(center, [0., 0., 1.])
    east /= np.linalg.norm(east)
    vertical = np.cross(east, center)
    radius = radians(scene['diameter'] / 2)
    if f*radius < 4:
        raise ValueError('Use a wider image to measure the lunar contrast')
    extent = int(f * radius * 2.4) + 2
    x0, y0 = max(0, int(u)-extent), max(0, int(v)-extent)
    x1, y1 = min(w, int(u)+extent), min(h, int(v)+extent)
    y, x = np.mgrid[y0:y1, x0:x1]
    d = (forward * f + (x[..., None]+.5-w/2)*right + (h/2-y[..., None]-.5)*up)
    d /= np.linalg.norm(d, axis=-1, keepdims=True)
    r = np.hypot((d @ east)/radius, (d @ vertical)/radians(scene['vertical_diameter']/2))
    tile = pixels[y0:y1, x0:x1].astype(float)/255
    sky = (r > 1.18) & (r < 1.72) & (y < v)
    inside = r < .81
    if not (inside.any() and sky.any()):
        raise ValueError('Insufficient sky or lunar coverage')
    # Display values compare local contrast only. They are not calibrated irradiance.
    med = lambda mask: np.median(tile[mask], axis=0)
    disk, background = med(inside), med(sky)
    return dict(disk_median_srgb=disk.tolist(), sky_median_srgb=background.tolist(),
                bright_disk=bool(disk.mean() > background.mean()),
                geometric_footprint_px=int((r < 1).sum()),
                clearance_deg=scene.get('clearance_deg'))


def audit(name):
    scene = json.loads(Path(name + '.json').read_text())
    path = Path(name + '.png')
    if hashlib.sha256(path.read_bytes()).hexdigest() != scene['sha256']:
        raise ValueError('PNG checksum mismatch')
    with Image.open(path) as im:
        return measure(scene, np.array(im.convert('RGB')))


if __name__ == '__main__':
    print(json.dumps(audit(sys.argv[1]), indent=2))
