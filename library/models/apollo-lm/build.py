"""Apollo Lunar Module at landed height, built from published dimensions.

Overall height 7.0 m, 9.4 m across the diagonal footpads, octagonal descent stage 4.2 m
across flats and 3.2 m tall. Panels, thrusters and antennas are simplified.
Run python library/models/apollo-lm/build.py after a change.
"""
from math import cos, pi, sin
from pathlib import Path

import numpy as np

V, OUT = [], []


def face(material, points):
    start = len(V)+1
    V.extend(points)
    OUT.append(f'usemtl {material}\nf '+' '.join(str(start+i) for i in range(len(points))))


def loft(material, rings, caps=True):
    """Skin between closed rings with equal point counts."""
    n = len(rings[0])
    for a, b in zip(rings, rings[1:]):
        for i in range(n):
            j = (i+1) % n
            face(material, [a[i], a[j], b[j], b[i]])
    if caps:
        face(material, rings[0][::-1])
        face(material, rings[-1])


def ring(radius, z, n=8, turn=pi/8, x=0., y=0.):
    return [np.array([x+radius*cos(turn+2*pi*i/n), y+radius*sin(turn+2*pi*i/n), z]) for i in range(n)]


def rod(material, a, b, r=.05, n=6, r2=None):
    a, b = np.array(a, float), np.array(b, float)
    d = (b-a)/np.linalg.norm(b-a)
    u = np.cross(d, [0, 0, 1] if abs(d[2]) < .9 else [1, 0, 0])
    u /= np.linalg.norm(u)
    v = np.cross(d, u)
    circle = lambda c, q: [c+q*(cos(2*pi*i/n)*u+sin(2*pi*i/n)*v) for i in range(n)]
    loft(material, [circle(a, r), circle(b, r if r2 is None else r2)])


def box(material, center, size):
    x, y, z = np.array(size)/2
    c = np.array(center)
    lo = [c+[sx*x, sy*y, -z] for sx, sy in ((-1, -1), (1, -1), (1, 1), (-1, 1))]
    loft(material, [lo, [p+[0, 0, 2*z] for p in lo]])


def dish(material, c, axis, r, depth, n=16):
    c, axis = np.array(c, float), np.array(axis, float)/np.linalg.norm(axis)
    u = np.cross(axis, [0, 0, 1.])
    u /= np.linalg.norm(u)
    v = np.cross(axis, u)
    rings = [[c+axis*depth*q*q+r*q*(cos(2*pi*i/n)*u+sin(2*pi*i/n)*v) for i in range(n)] for q in (.05, .5, 1)]
    loft(material, rings, False)


# Descent stage, 1.35 m clear of the ground, with the engine bell below it.
k = 1/cos(pi/8)
loft('foil', [ring(2.02*k, 1.35), ring(2.1*k, 1.55), ring(2.1*k, 2.75), ring(2.0*k, 3.0)])
for i in range(8):  # Dark thermal blankets on alternating quadrants stand slightly proud.
    if i % 2:
        a, b = ring(2.12*k, 1.62)[i-1], ring(2.12*k, 1.62)[i]
        face('black', [a, b, b+[0, 0, 1.05], a+[0, 0, 1.05]])
loft('bell', [ring(.38, 1.35, 20), ring(.62, .85, 20), ring(.74, .42, 20)], False)
# Four landing gear legs. The front leg, toward +y, carries the ladder.
for q in range(4):
    t = pi/2*q
    e, s = np.array([cos(t), sin(t), 0]), np.array([-sin(t), cos(t), 0])
    up = np.array([0, 0, 1.])
    foot, knee = e*4.45+up*.12, e*2.75+up*2.75
    rod('foil', knee, e*3.75+up*1.25, .10, 8)
    rod('silver', e*3.75+up*1.25, foot, .07, 8)
    for side in (-1, 1):
        rod('foil', e*2.05+s*side*.95+up*2.85, knee, .045)
        rod('foil', e*1.95+s*side*.95+up*1.45, e*3.62+up*1.42, .04)
    loft('foil', [ring(.47, .02, 14, 0, *foot[:2]), ring(.47, .1, 14, 0, *foot[:2]), ring(.2, .16, 14, 0, *foot[:2])])
    if q == 1:
        for side in (-1, 1):
            rod('silver', e*2.62+s*side*.23+up*2.85, e*3.62+s*side*.23+up*.95, .022)
        for i in range(9):
            c = (e*2.62+up*2.85)*(1-i/8)+(e*3.62+up*.95)*i/8
            rod('silver', c-s*.23, c+s*.23, .018)
        box('silver', e*2.4+up*2.98, [.8, 1.1, .05])
# Ascent stage: a wide cylinder for the crew cabin, flanked by tanks and an aft bay.
def across(radius, x, zc=4.45, n=20, squash=1.):
    return [np.array([x, radius*cos(2*pi*i/n)+.35, zc+radius*squash*sin(2*pi*i/n)]) for i in range(n)]
loft('silver', [across(1.05, -1.17), across(1.17, -1.05), across(1.17, 1.05), across(1.05, 1.17)])
box('gray', [0, .1, 3.3], [2.9, 2.7, .55])
box('silver', [0, -1.35, 4.25], [2.5, 1.35, 1.75])
box('black', [0, -2.06, 4.25], [2.2, .12, 1.45])
for side in (-1, 1):
    loft('foil', [ring(.35, 3.62, 14, 0, side*1.62, -.2), ring(.68, 3.95, 14, 0, side*1.62, -.2),
                  ring(.68, 4.45, 14, 0, side*1.62, -.2), ring(.35, 4.8, 14, 0, side*1.62, -.2)])
    # Triangular forward windows, recessed look through dark material.
    face('window', [[side*.38, 1.545, 4.95], [side*.98, 1.545, 4.95], [side*.42, 1.545, 4.45]][::side])
box('gray', [0, 1.52, 3.98], [.82, .1, .82])   # Forward hatch.
loft('gray', [ring(.45, 5.5, 18, 0), ring(.45, 5.95, 18, 0), ring(.38, 6.0, 18, 0)])  # Docking tunnel.
for x in (-1, 1):  # Reaction control clusters on outriggers.
    for y in (-1, 1):
        c = np.array([x*2.0, y*1.55-.3, 4.55])
        rod('gray', [x*1.1, y*1.05-.3, 4.55], c, .05)
        box('gray', c, [.24, .24, .24])
        for d in ([x, 0, 0], [0, y, 0], [0, 0, 1], [0, 0, -1]):
            d = np.array(d, float)
            rod('bell', c+d*.12, c+d*.36, .04, 8, .085)
rod('silver', [1.2, .5, 5.4], [1.5, .75, 6.15], .035)
dish('white', [1.5, .75, 6.15], [.4, .6, .55], .33, .12)
rod('silver', [0, 1.1, 5.55], [0, 1.25, 5.95], .04)
dish('white', [0, 1.25, 5.95], [0, 1, .35], .3, .1)
rod('silver', [-.6, -1.4, 5.1], [-.6, -1.4, 7.0], .015)

path = Path(__file__).with_name('mesh.obj')
path.write_text('# Generated by build.py. Meters, z up, front toward +y, origin on the ground.\n'
                + ''.join('v '+' '.join(f'{c:.3f}' for c in p)+'\n' for p in V)+'\n'.join(OUT)+'\n', encoding='utf-8')
print(len(OUT), 'faces')
