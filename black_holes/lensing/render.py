"""Offline extended-source lensing. Run python -m black_holes.lensing.render preview."""
import argparse
import json
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from PIL import Image, PngImagePlugin

from bodies.io.pillan.materials import emission
from .geometry import check

HERE = Path(__file__).resolve().parent
MODEL = HERE / "tic147346546.json"
STILLS = {
    "Ring": (72000, (4.13, .095, -.048, .904, -.421, 1.03)),
    "Pair": (285000, (2.40, .145, -.043, 1.385, -.658, .99)),
}


def crossing(frames=300):
    """A fixed-radius sweep. Dwell near the two stellar limb crossings."""
    u = np.linspace(-2.24, 2.24, 20001)
    d = abs(u) - np.sqrt(1 - .245**2)
    weights = .84 + 1.9*np.exp(-(d/.235)**2) + 3.6*np.exp(-(d/.048)**2)
    arc = np.cumsum(weights) - weights*.5
    t = np.linspace(0, 1, frames)
    s = np.interp(t - .60*np.sin(2*np.pi*t)/(2*np.pi), (arc-arc[0])/(arc[-1]-arc[0]), u)
    ca, sa = np.cos(.69), np.sin(.69)
    x, y = ca*s + sa*.245, -sa*s + ca*.245
    f = 4.47 + .31*(x*x+y*y)/(1+x*x+y*y)
    return np.column_stack((f, x*.44/f, y*.44/f, x, y, np.full_like(f, 1.08)))


def prepare(work, fit):
    temp = fit["star"]["teff_gspphot"]
    params = [fit[k] for k in ("rg_km", "distance_km", "radius_km", "scale_height_km")]
    if not np.isfinite(params + [temp]).all() or min(params) <= 0 or not 2500 <= temp <= 6500:
        raise ValueError("Invalid physical input or temperature outside spectrum grid")
    rgb = emission(np.arange(2000, 8001), 180.)
    rgb /= float(emission(temp, 180.) @ np.array([.2126, .7152, .0722]))
    rgb.astype('d').tofile(work / "rgb.dat")
    np.array(params + [temp], dtype='d').tofile(work / "star.dat")
    subprocess.run([os.environ.get("CXX", "g++"), "-std=c++17", "-O3", "-march=native",
                    "-ffast-math", "-fopenmp", "-I", HERE.parents[1], HERE / "bend.cpp",
                    "-o", work / "bend"], check=True)


def trace(work, fit, distance, poses, settings, output):
    w, h, samples, grid = settings
    poses = np.atleast_2d(poses)
    if (poses.shape[1] != 6 or not len(poses) or not np.isfinite(poses).all()
            or np.any((poses[:, 0] <= 0) | (poses[:, 0] >= 180) | (poses[:, 5] <= 0))):
        raise ValueError("Invalid camera rows")
    geometry = check(fit, distance, np.hypot(poses[:, 3], poses[:, 4]).max())
    np.savetxt(work / "camera", poses)
    cmd = ["./bend", str(w), str(h), str(samples), str(distance), str(grid), "camera"]
    run = subprocess.run(cmd, cwd=work, stdout=output, stderr=subprocess.PIPE,
                         env={"OMP_NUM_THREADS": "6", **os.environ})
    log = run.stderr.decode()
    match = re.search(r"Einstein radius ([0-9.]+).*capture radius ([0-9.]+)", log)
    if run.returncode or not match:
        raise RuntimeError(f"Ray tracing failed ({run.returncode}) {log}")
    for value, key in zip(match.groups(), ("einstein_deg", "capture_deg")):
        if abs(float(value) - geometry[key]) > 1e-6:
            raise RuntimeError(f"Independent {key} calculation disagrees with renderer")
    return run.stdout, geometry


def render(mode, out, model=MODEL):
    fit = json.loads(model.read_text())
    out.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        prepare(work, fit)
        if mode == "film":
            jobs = {"Crossing": (72000, crossing())}
            settings = (1620, 1080, 5, 2304)
        else:
            jobs = STILLS
            settings = (840, 600, 4, 1024) if mode == "preview" else (4200, 3000, 16, 4096)
        w, h, spp, grid = settings
        for name, (distance, poses) in jobs.items():
            stem = f"lensing-{mode}-{name}"
            if mode == "film":
                dest = out / (stem + ".mp4")
                cmd = ["ffmpeg", "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt",
                       "rgb24", "-s", f"{w}x{h}", "-framerate", "30", "-i", "-",
                       "-vf", "scale=out_color_matrix=bt709:out_range=tv,format=yuv420p",
                       "-colorspace", "bt709", "-color_primaries", "bt709", "-color_trc",
                       "bt709", "-threads", "3", "-c:v", "libx264", "-preset", "fast",
                       "-crf", "15", "-movflags", "+faststart", dest]
                with subprocess.Popen(cmd, stdin=subprocess.PIPE) as encoder:
                    try:
                        _, angles = trace(work, fit, distance, poses, settings, encoder.stdin)
                    finally:
                        encoder.stdin.close()
                    if encoder.wait():
                        raise RuntimeError("FFmpeg failed")
            else:
                dest = out / (stem + ".png")
                pixels, angles = trace(work, fit, distance, poses, settings, subprocess.PIPE)
                if len(pixels) != w*h*3:
                    raise RuntimeError("Incomplete RGB frame")
                info = PngImagePlugin.PngInfo()
                info.add_text("Description", "Hypothetical Schwarzschild lens, Solar Render")
                Image.frombytes("RGB", (w, h), pixels).save(dest, pnginfo=info)
            record = dict(model=fit, camera_km=distance, size=[w, h], spp=spp, grid=grid,
                          poses=np.atleast_2d(poses).tolist(), **angles)
            dest.with_suffix(".json").write_text(json.dumps(record, indent=2) + "\n")
            print(dest, angles)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["preview", "stills", "film"])
    parser.add_argument("--out", type=Path, default=Path("renders/lensing"))
    parser.add_argument("--model", type=Path, default=MODEL)
    args = parser.parse_args()
    render(args.mode, args.out, args.model)
