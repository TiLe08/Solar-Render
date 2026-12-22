"""Camera response and solid-geometry audit for the surface renderer."""
import numpy as np


def develop(linear, seed, profile='photo'):
    a = np.maximum(0, linear)
    if profile == 'photo':
        # Optical point spread, edge replication, common highlight shoulder.
        for axis in (0, 1):
            b = np.swapaxes(a, 0, axis)
            filtered = .76 * b
            filtered[1:] += .12 * b[:-1]
            filtered[:-1] += .12 * b[1:]
            filtered[0] += .12 * b[0]
            filtered[-1] += .12 * b[-1]
            a = np.swapaxes(filtered, 0, axis)
        peak = a.max(axis=2, keepdims=True)
        a *= shoulder(peak) / np.maximum(peak, 1e-12)
    else:
        a = shoulder(a)
    a = np.where(a < .0031308, 12.92*a, 1.055*np.power(a, 1/2.4)-.055)
    a += np.random.default_rng(seed).normal(0, .002, (*a.shape[:2], 1)).astype('f')
    return np.uint8(np.clip(255*a+.5, 0, 255))


def burn(a):
    """Pixels far beyond full scale lose their color, as on film and sensors. A bright glow turns white in its middle."""
    peak = a.max(axis=2, keepdims=True)
    return a+(peak-a)*np.clip(1-1.3/np.maximum(peak, 1.3), 0, 1)


def shoulder(a):
    return np.where(a < .45, a, .45+.55*(1-np.exp(-np.maximum(0, a-.45)/.55)))


def audit(stats, pixels, spp):
    rows = stats.read_text().splitlines()
    total = pixels * spp
    ground = int(rows[0])
    if not 0 <= ground <= total:
        raise ValueError('Invalid ground coverage')
    targets = []
    for line in rows[1:]:
        target, disk, clear, lit = map(int, line.split())
        if not 0 <= lit <= clear <= disk <= total:
            raise ValueError('Invalid target coverage')
        targets.append(dict(id=target, disk_samples=disk, clear_samples=clear,
                            sunlit_samples=lit, sunlit_pixel_equivalent=lit/spp,
                            blocked_fraction=1-clear/disk if disk else None))
    return dict(samples=total, ground_fraction=ground/total, targets=targets,
                scope='In-frame disk rays after terrain, fragments and nearer opaque disks. '
                      'Sunlit means positive incidence, before haze, rings, plumes and optics.')
