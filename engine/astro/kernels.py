"""Selected numerical kernels from bcjordan/astro-sim, d90b2ec14bea9572cac2622caed0d662a20402bf.
Copyright (c) 2026 astro-sim contributors. See LICENSE and NOTICE here.
Extracted for CPU use without the CUDA, data or packaging dependencies.
Sources: _color.py, solvers/mpm.py, transport/fom_restir.py and transport/array_rqmc.py.
"""
import math
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.ndimage import map_coordinates


# ITU-R BT.2087 linear Rec.709 -> linear BT.2020 (D65)
MAT_BT709_TO_BT2020 = np.array(
    [
        [0.6274039, 0.3292830, 0.0433131],
        [0.0690973, 0.9195404, 0.0113623],
        [0.0163914, 0.0880133, 0.8955953],
    ],
    dtype=np.float32,
)
MAT_BT2020_TO_BT709 = np.linalg.inv(MAT_BT709_TO_BT2020.astype(np.float64)).astype(np.float32)

LUMA_BT709 = (0.2126, 0.7152, 0.0722)
LUMA_BT2020 = (0.2627, 0.6780, 0.0593)

# SMPTE ST 2084 constants
PQ_M1 = 2610.0 / 16384.0
PQ_M2 = 2523.0 / 32.0
PQ_C1 = 3424.0 / 4096.0
PQ_C2 = 2413.0 / 128.0
PQ_C3 = 2392.0 / 128.0


def pq_encode(nits: np.ndarray) -> np.ndarray:
    """Luminance in cd/m^2 (0..10000) to SMPTE ST 2084 PQ signal in [0, 1]. Exact zero preserved."""
    y = np.clip(np.asarray(nits, dtype=np.float64), 0.0, 10000.0) / 10000.0
    p = np.power(y, PQ_M1)
    sig = np.where(y > 0.0, np.power((PQ_C1 + PQ_C2 * p) / (1.0 + PQ_C3 * p), PQ_M2), 0.0)
    return sig.astype(np.float32)


def pq_decode(signal: np.ndarray) -> np.ndarray:
    """SMPTE ST 2084 PQ signal in [0, 1] to luminance in cd/m^2."""
    s = np.clip(np.asarray(signal, dtype=np.float64), 0.0, 1.0)
    p = np.power(s, 1.0 / PQ_M2)
    num = np.maximum(p - PQ_C1, 0.0)
    den = np.maximum(PQ_C2 - PQ_C3 * p, 1e-12)
    return (10000.0 * np.power(num / den, 1.0 / PQ_M1)).astype(np.float32)


def henyey_greenstein_phase(cos_theta: np.ndarray | float, g: float = 0.7) -> np.ndarray:
    """Normalized Henyey-Greenstein scattering phase function p(cos_theta; g)."""
    g_f = float(g)
    c = np.asarray(cos_theta, dtype=np.float64)
    denom = np.maximum(1.0 + g_f * g_f - 2.0 * g_f * c, 1e-9)
    return ((1.0 - g_f * g_f) / (4.0 * math.pi * np.power(denom, 1.5))).astype(np.float32)


def adding_doubling_slab(
    tau: float,
    albedo: float,
    g: float = 0.0,
    *,
    n_mu: int = 32,
    lmax: int = 80,
) -> dict[str, float]:
    """Deterministic S_{2*n_mu} Adding-Doubling infinite-slab radiative transfer oracle.

    Returns exact normally incident slab transmission ``T``, reflection ``R``,
    and absorption ``A = 1 - T - R`` under Henyey-Greenstein phase asymmetry ``g``.
    """
    xi, wi = leggauss(int(n_mu))
    mu = 0.5 * (xi + 1.0)
    w = 0.5 * wi

    pm = np.zeros((lmax + 1, n_mu), dtype=np.float64)
    pm[0] = 1.0
    pm[1] = mu
    for ell in range(1, lmax):
        pm[ell + 1] = ((2 * ell + 1) * mu * pm[ell] - ell * pm[ell - 1]) / (ell + 1)

    idx_l = np.arange(lmax + 1, dtype=np.float64)
    coeff = 0.5 * (2.0 * idx_l + 1.0) * np.power(float(g), idx_l)
    signs = (-1.0) ** idx_l
    p_fwd = (pm.T * coeff) @ pm
    p_bwd = (pm.T * (coeff * signs)) @ pm
    p_fwd_0 = pm.T @ coeff
    p_bwd_0 = pm.T @ (coeff * signs)

    nd = max(1, int(math.ceil(math.log2(max(float(tau), 1e-6) / 1e-6))))
    dt_step = float(tau) / float(2**nd)
    inv_mu = 1.0 / mu
    w0 = float(albedo)

    t_d = np.diag(np.exp(-dt_step * inv_mu)) + (w0 * dt_step * inv_mu[:, None]) * p_fwd * w[None, :]
    r_d = (w0 * dt_step * inv_mu[:, None]) * p_bwd * w[None, :]
    t0 = math.exp(-dt_step)
    t_0 = (w0 * dt_step * inv_mu) * p_fwd_0
    r_0 = (w0 * dt_step * inv_mu) * p_bwd_0
    eye = np.eye(n_mu, dtype=np.float64)

    for _ in range(nd):
        rr = r_d @ r_d
        q_t = np.linalg.solve(eye - rr, t_d)
        t_new = t_d @ q_t
        r_new = r_d + t_d @ (r_d @ q_t)
        u_vec = np.linalg.solve(eye - rr, r_d @ t_0 + t0 * r_0)
        d_vec = t_0 + r_d @ u_vec
        r_0 = r_0 + t_d @ u_vec
        t_0 = t0 * t_0 + t_d @ d_vec
        t0 = t0 * t0
        t_d, r_d = t_new, r_new

    t_tot = float(t0 + np.sum(mu * w * t_0))
    r_tot = float(np.sum(mu * w * r_0))
    return {"T": t_tot, "R": r_tot, "A": float(1.0 - t_tot - r_tot)}


def _value_noise_3d(coords_zyx: np.ndarray, grid_res: int, rng: np.random.Generator) -> np.ndarray:
    """Smooth cubic-Hermite 3D value noise on a periodic integer lattice."""
    lat = rng.uniform(-1.0, 1.0, size=(grid_res, grid_res, grid_res)).astype(np.float32)
    z = np.mod(coords_zyx[0], grid_res)
    y = np.mod(coords_zyx[1], grid_res)
    x = np.mod(coords_zyx[2], grid_res)
    iz = np.floor(z).astype(np.int32)
    iy = np.floor(y).astype(np.int32)
    ix = np.floor(x).astype(np.int32)
    fz = z - iz
    fy = y - iy
    fx = x - ix
    fz = fz * fz * (3.0 - 2.0 * fz)
    fy = fy * fy * (3.0 - 2.0 * fy)
    fx = fx * fx * (3.0 - 2.0 * fx)

    iz1 = (iz + 1) % grid_res
    iy1 = (iy + 1) % grid_res
    ix1 = (ix + 1) % grid_res

    c000 = lat[iz, iy, ix]
    c001 = lat[iz, iy, ix1]
    c010 = lat[iz, iy1, ix]
    c011 = lat[iz, iy1, ix1]
    c100 = lat[iz1, iy, ix]
    c101 = lat[iz1, iy, ix1]
    c110 = lat[iz1, iy1, ix]
    c111 = lat[iz1, iy1, ix1]

    c00 = c000 + (c001 - c000) * fx
    c01 = c010 + (c011 - c010) * fx
    c10 = c100 + (c101 - c100) * fx
    c11 = c110 + (c111 - c110) * fx
    c0 = c00 + (c01 - c00) * fy
    c1 = c10 + (c11 - c10) * fy
    return (c0 + (c1 - c0) * fz).astype(np.float32)


def apply_bridson_curl_noise(
    density_zyx: np.ndarray,
    *,
    gate_mask_zyx: np.ndarray | None = None,
    amplitude: float = 2.0,
    n_octaves: int = 3,
    base_freq: float = 6.0,
    advect_steps: int = 6,
    seed: int = 17,
) -> tuple[np.ndarray, dict[str, float]]:
    """Apply Bridson divergence-free curl-noise subgrid advection to a 3D density volume.

    Gates the 3-component vector potential A BEFORE taking central differences so
    v = curl(g * A) satisfies discrete div(v) = 0 to machine precision.
    """
    rho = np.asarray(density_zyx, dtype=np.float32)
    nz, ny, nx = rho.shape
    gate = (
        np.clip(rho / (rho + float(np.percentile(rho, 60)) + 1e-6), 0.0, 1.0).astype(np.float32)
        if gate_mask_zyx is None
        else np.clip(np.asarray(gate_mask_zyx, dtype=np.float32), 0.0, 1.0)
    )
    rng = np.random.default_rng(seed)

    zs, ys, xs = np.meshgrid(
        np.linspace(0.0, 1.0, nz, endpoint=False, dtype=np.float32),
        np.linspace(0.0, 1.0, ny, endpoint=False, dtype=np.float32),
        np.linspace(0.0, 1.0, nx, endpoint=False, dtype=np.float32),
        indexing="ij",
    )
    coords = np.stack([zs, ys, xs], axis=0)

    # Multi-octave Kolmogorov-spectrum vector potential A = (Ax, Ay, Az), gated BEFORE curl
    pot = np.zeros((3, nz, ny, nx), dtype=np.float32)
    for comp in range(3):
        acc = np.zeros((nz, ny, nx), dtype=np.float32)
        for oct_i in range(n_octaves):
            freq = base_freq * (2.0**oct_i)
            w = (2.0**oct_i) ** (-4.0 / 3.0)
            lat_res = max(8, int(round(freq * 2.0)))
            acc += w * _value_noise_3d(coords * freq, lat_res, rng)
        pot[comp] = gate * acc * float(amplitude)

    # Central-difference curl: v = (dAz/dy - dAy/dz, dAx/dz - dAz/dx, dAy/dx - dAx/dy)
    def _dx(a: np.ndarray) -> np.ndarray:
        return 0.5 * (np.roll(a, -1, axis=2) - np.roll(a, 1, axis=2))

    def _dy(a: np.ndarray) -> np.ndarray:
        return 0.5 * (np.roll(a, -1, axis=1) - np.roll(a, 1, axis=1))

    def _dz(a: np.ndarray) -> np.ndarray:
        return 0.5 * (np.roll(a, -1, axis=0) - np.roll(a, 1, axis=0))

    vx = _dy(pot[2]) - _dz(pot[1])
    vy = _dz(pot[0]) - _dx(pot[2])
    vz = _dx(pot[1]) - _dy(pot[0])

    # Exact discrete divergence diagnostic (interior)
    div = _dx(vx) + _dy(vy) + _dz(vz)
    div_max = float(np.max(np.abs(div[2:-2, 2:-2, 2:-2]))) if min(nz, ny, nx) > 4 else float(np.max(np.abs(div)))
    v_rms = float(np.sqrt(np.mean(vx * vx + vy * vy + vz * vz)))

    # Semi-Lagrangian pullback along the divergence-free velocity field
    gz, gy, gx = np.meshgrid(
        np.arange(nz, dtype=np.float32),
        np.arange(ny, dtype=np.float32),
        np.arange(nx, dtype=np.float32),
        indexing="ij",
    )
    step = 1.0 / max(int(advect_steps), 1)
    for _ in range(max(int(advect_steps), 1)):
        c_arr = np.array([gz, gy, gx])
        ux = map_coordinates(vx, c_arr, order=1, mode="nearest")
        uy = map_coordinates(vy, c_arr, order=1, mode="nearest")
        uz = map_coordinates(vz, c_arr, order=1, mode="nearest")
        gx = np.clip(gx - step * ux, 0.0, nx - 1.001)
        gy = np.clip(gy - step * uy, 0.0, ny - 1.001)
        gz = np.clip(gz - step * uz, 0.0, nz - 1.001)

    advected = map_coordinates(rho, np.array([gz, gy, gx]), order=1, mode="nearest").astype(np.float32)
    return advected, {"max_discrete_divergence": div_max, "velocity_rms": v_rms}
