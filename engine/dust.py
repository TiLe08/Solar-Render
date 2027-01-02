"""Small CPU volumes with curl-noise advection and successive scattering.

The illuminating beam travels along +x. Six directions carry the diffuse
field. Sweeps start in vacuum at the boundary, with no wraparound.
"""
import numpy as np
from scipy.ndimage import map_coordinates, gaussian_filter, rotate

from engine import spectrum
from engine.astro.kernels import apply_bridson_curl_noise, henyey_greenstein_phase


def incident(source, transmittance):
    """Mean intensity at cell centers for a piecewise constant source function."""
    mean = np.zeros_like(source)
    half = np.sqrt(transmittance)
    for axis in range(3):
        q, t, root, target = [a.swapaxes(axis, 0) for a in (source, transmittance, half, mean)]
        for direction in (1, -1):
            carry = np.zeros_like(q[0])
            for s, atten, mid, out in zip(q[::direction], t[::direction], root[::direction], target[::direction]):
                out += (s+(carry-s)*mid)/6
                carry = s+(carry-s)*atten
    return mean


def transport(tau, orders, albedo=.68):
    """First order from a collimated beam. Subsequent interactions are isotropic."""
    if not 1 <= orders <= 8 or not 0 <= albedo <= 1:
        raise ValueError('Use 1 to 8 orders and albedo from 0 to 1')
    trans = np.exp(-tau)
    direct = np.exp(-np.cumsum(tau, axis=2)+tau*.5)
    first = albedo*direct
    diffuse = np.zeros_like(first)
    previous = first
    for _ in range(1, orders):
        previous = albedo*incident(previous, trans)
        diffuse += previous
    return first, diffuse


def solve(name, n, orders):
    """Return optical depths, scattering and emissivity in a static 3D snapshot."""
    seed = 116 if name=='rift' else 287
    z,y,x = np.indices((n, n, n), dtype='f4')*(2/n)-1
    rng = np.random.default_rng(seed)
    structure = np.zeros_like(x)
    for i, size in enumerate((5, 10, 20, 40, 80)):
        grid = rng.normal(size=(size,)*3).astype('f4')
        structure += .62**i * map_coordinates(grid, [(q+1)*size/2 for q in (z,y,x)], order=1, mode='wrap')
    if name == 'rift':
        d = y+.27*x-.22*np.sin(4*x-1.6*z)-.08*structure
        shape = np.exp(-(.95*z)**2*4-abs(d)*6)
        edge = np.exp(-abs(d+.13)*14-3*z**2)
    elif name == 'hourglass':
        # Two swept shells meet at a dense equatorial torus. Twist
        # the axis within the sky plane before the observer's turn.
        u,v = .9563*x-.2924*y,.2924*x+.9563*y
        radius = np.hypot(v,z)
        surface = np.hypot((abs(u)-.38)/.414, radius/.31)
        d = surface-1+.053*structure
        waist = np.hypot(u/.062, (radius-.183)/.095)
        shape = .65*np.exp(-abs(d)*9)+3.6*np.exp(-waist**2)
        edge = np.exp(-abs(d+.078)*13)*(1-np.exp(-(u/.125)**2))
    else:
        d = np.sqrt((x*.75)**2+(y*1.22)**2+z*z)-.49+.049*structure
        shape = np.exp(-abs(d)*17)
        edge = np.exp(-abs(d+.05)*22)
    rho = shape*np.exp(np.clip(1.34*structure,-4,3))
    rho, diag = apply_bridson_curl_noise(rho, amplitude=n*(.21 if name=='hourglass' else .52), n_octaves=3, base_freq=4.3,
                                         advect_steps=5, seed=seed)
    tau = rho*(6/n)
    first, diffuse = transport(tau, orders)
    diag.update(scatter_orders=orders, grid=n, mean_diffuse=float(diffuse.mean()),
                peak_depth=float(tau.sum(0).max()))
    return tau, first, diffuse, edge*2.7, diag


def project(state, degrees):
    tau, first, diffuse, edge, _ = state
    # Positive rotation moves +x toward the observer at low z.
    def turn(a):
        return rotate(a, degrees, axes=(0,2), reshape=False, order=1) if degrees else a
    phase = float(henyey_greenstein_phase(np.sin(np.radians(degrees)), .47))*4*np.pi
    tau = turn(tau)
    reflected = turn(phase*first+diffuse)
    glow = turn(edge)
    intensity = np.zeros((2,)+tau.shape[1:], dtype='f4')
    for t, a, b in zip(tau[::-1], reflected[::-1], glow[::-1]):
        intensity += (np.stack((a,b))-intensity)*(-np.expm1(-t))
    return intensity, tau.sum(0)


def render(state, name, w, h, degrees):
    """Project the integrated volume with a procedural subpixel filament model."""
    light, depth = project(state, degrees)
    rng = np.random.default_rng(116 if name=='rift' else 287)
    y,x = np.indices((h,w),dtype='f4')/w
    y -= h/(2*w)
    x -= .5
    def noise():
        a = np.zeros_like(x)
        for i in range(8):
            size = 10*2**i
            grid = rng.normal(size=(189,189)).astype('f4')
            a += .69**i*map_coordinates(grid,[y*size,x*size],order=1,mode='grid-wrap')
        return a
    twist, fiber = noise(), noise()
    n = len(depth)
    warp = .006 if name=='hourglass' else .013
    coords = [(v+warp*shift+.5)*n for v,shift in ((y,fiber),(x,twist))]
    def sample(a):
        return np.maximum(0, map_coordinates(a,coords,order=3,mode='nearest'))
    bounce, line = sample(light[0]), sample(light[1])
    column = sample(depth)
    filament = np.exp(.34*fiber+.19*twist)
    bounce *= filament
    line *= np.exp(.62*twist-.20*fiber)
    gas = [.99,.21,.045] if name=='rift' else [.06,.65,.82]
    dust = [.17,.52,.93] if name=='rift' else [1.,.34,.10]
    if name == 'hourglass':
        gas, dust = [1.,.35,.094], [.105,.46,.99]
    rgb = bounce[...,None]*np.float32(dust)+line[...,None]*np.float32(gas)
    rgb += .013*np.exp(-column[...,None])*np.float32([.6,.68,1.])
    # A stable background catalog. Dust extinguishes blue light most strongly.
    points = np.zeros_like(rgb)
    count=6800
    xx = rng.integers(0,w,count)
    yy = rng.integers(0,h,count)
    color=spectrum.stellar_rgb(rng.uniform(2600,15000,count))
    flux=np.minimum(1700,rng.pareto(.87,count))*(w/1920)**2
    atten=np.exp(-column[yy,xx,None]*[.50,.70,.97])
    np.add.at(points,(yy,xx),color*atten*flux[:,None])
    for sigma,weight in ((.8,.66),(2,.18),(7,.10),(19,.06)):
        rgb += weight*gaussian_filter(points, [max(.55,sigma*w/1920)]*2+[0])
    return rgb
