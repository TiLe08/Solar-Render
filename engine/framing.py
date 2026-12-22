"""Analytic pinhole framing checks for an apparent disk on the local sky."""
from math import asin, atan, degrees, radians, tan

from observations.sky import direction
from engine.limb import oblate_margins


def disk(target, camera, width, height):
    """Classify the enclosing circular disk against the four camera planes.

    Pixel coordinates use the top-left image edge as the origin. A position
    behind the pinhole has no forward projection. Positive margin means that
    the target's entire angular disk clears the frame and the local horizontal.
    Terrain, rings, refraction and other occulting bodies are not considered.
    """
    az, el = camera['az'], camera['el']
    ray = direction(target['az'], target['el'])
    x = float(ray @ direction(az + 90, 0))
    y = float(ray @ direction(az, el + 90))
    z = float(ray @ direction(az, el))
    tx = tan(radians(camera['hfov']) / 2)
    ty = tx * height / width
    focal = width / (2 * tx)
    edge_distances = []
    for component, slope in ((x, tx), (y, ty)):
        sine = (z * slope - abs(component)) / (1 + slope * slope)**.5
        edge_distances.append(degrees(asin(max(-1., min(1., sine)))))
    half = target['diameter'] / 2
    margin = min(edge_distances) - half
    if target['el'] + half <= 0:
        state = 'below horizontal'
    elif min(edge_distances) < -half:
        state = 'outside frame'
    elif target['el'] < half:
        state = 'crosses horizontal'
    elif margin < 0:
        state = 'possibly clipped'
    else:
        state = 'inside frame'
    result = {
        'state': state,
        'center_px': [width / 2 + focal * x / z, height / 2 - focal * y / z] if z > 1e-10 else None,
        'frame_margin_deg': margin,
        'altitude_margin_deg': target['el'] - half,
        'vertical_fov_deg': degrees(2 * atan(ty)),
    }

    if all(key in target for key in ('radii_km','distance_km','pole_enu')):
        result['oblate']=oblate_margins(target,camera,width,height)
    return result


def report(geometry, camera, width, height):
    targets = geometry.get('targets', [geometry['planet']] if geometry['planet'] else [])
    checks = [
        dict(id=p.get('id', geometry['parent']), **disk(p, camera, width, height))
        for p in targets
    ]
    return dict(sun=disk(geometry['sun'], camera, width, height), targets=checks,
                note='Angular disk and horizontal only. Terrain, rings and occultations excluded.')


def compose(geometry, request, width, height):
    """Fit the enclosing disk by changing only the lens and camera attitude."""
    targets = geometry.get('targets', [geometry['planet']] if geometry['planet'] else [])
    target = next((p for p in targets if p.get('id', geometry['parent']) == request['target']), None)
    if target is None:
        raise ValueError(f"Target {request['target']} absent from this scene")
    radius = target['diameter'] / 2
    pitch = target['el']
    if pitch <= radius:
        raise ValueError('Full disk cannot clear local horizontal. Check site and epoch.')
    if request['view'] == 'detail':
        tx = tan(radians(radius)) / .60 * max(1, width / height)
    else:
        top = pitch + radius
        limit = 2 * degrees(atan(.84 * tan(radians(72.5)) * height / width))
        bottom = min(-5., max(-max(10., top * .46), top - limit + .01))
        pitch = (top + bottom) / 2
        ty = tan(radians((top - bottom) / 2)) / .84
        tx = max(ty * width / height, tan(radians(radius)) / .75)
    cam = dict(az=target['az'] % 360, el=pitch, hfov=max(1., degrees(2 * atan(tx))))
    if cam['hfov'] > 145 or disk(target, cam, width, height)['frame_margin_deg'] < 0:
        raise ValueError('Cannot fit this aspect ratio. Use a less extreme ratio or a detail view.')
    return cam
