# The Last Sky

This optional Solar Render extension uses the vectors, hash and volumetric noise from `render.cpp`, the Pillan observer table and Planck integrator, and a version of the Hadean display response. The orbit solver replaces the surface renderer for this scene. The extension leaves the catalog and its entry points alone.

## Reproduce the view

On Linux, use g++ with OpenMP, Python 3 with numpy, scipy and Pillow, ImageMagick with the convert command, and FFmpeg with libx264 and AAC for the film. Run one of these from the repository root.

```bash
bash black_holes/last_sky/make.sh preview
bash black_holes/last_sky/make.sh still
bash black_holes/last_sky/make.sh film
bash black_holes/last_sky/make.sh both
```

All generated files go in this directory. The scripts rebuild the sky map and overwrite their own outputs in that directory. The map for the final render takes about 274 MiB. Build products and sky maps can be discarded. The movie script retains a silent version. Different compilers, CPUs and encoders may give slightly different pixels.

## What you see

The observer falls radially from rest at infinity into a nonrotating black hole. Distances are in GM/c², so the horizon is at 2. At 1.5 the camera points inward and records the still through a 212° equidistant fisheye. The dark region contains directions with no incoming light from the distant sky. We assume a dark collapsed object, with no luminous foreground or disk.

The broad ring is a gravitationally lensed galaxy. Starlight reaches the camera along multiple paths, including paths that circle the hole. In the still, the edge of the shadow subtends a radius of 46.8784°. Rays that sweep through π and 2π radians reach the camera at 51.9854° and 47.1302° from the inward axis. The skinny ring next to the shadow is another view of the same sky.

The 30 fps film has 390 rendered frames. Its first interior frame has index 188 (counting from zero) at 6.27 s. The camera pivots through 90° to look transverse to the fall as the view narrows from 226° to 161°. The last image is at 0.012, before the singularity. The cut to black and the electronic score are artistic choices. The radius follows 0.012 + 8(1 − t)^2.12 with t normalized to the running time of the descent. Playback slows the fall relative to the observer's own clock.

## Geometry and checks

In units G = c = M = 1, set v = √(2/r) and measure the local angle α from the inward radial direction. In the freely falling frame, a past-directed null ray with local energy normalized to one has initial radial derivative v − cos α and angular momentum r sin α. Writing u = 1/r and taking derivatives with respect to swept angle gives

    u″ = 3u² − u
    u′(0) = (cos α − v)/(r sin α)
    g = ν_observer / ν_infinity = 1/(1 − v cos α)

The renderer finds the critical direction from the critical impact parameter √27, integrates the outer-sky directions by fourth-order Runge–Kutta, and tabulates the angle at u = 0 on a grid concentrated near the critical curve. Extended emission is sampled backward. Point sources use the inverse map and a projection Jacobian, with the first four half-turn intervals retained. Finer repetitions become unresolved.

The build runs `check.py` against the compiled lookup table. This independently integrates the first integral for rays from infinity at seven radii from 2 to 0.012 and solves for the π and 2π images. Those tests check angles. They cannot validate the source sky, magnitudes, or an instrument's response.

## Interpretation

The simulated galaxy, dust lanes and 238,590 point sources at final quality are procedural. The camera response compresses brightness and frequency shifts for display. It uses g^1.92 as a gain and g^0.51 to shift effective color temperatures. Some dust and blue components have additional tints. This is illustrative color grading. Individual stellar sizes, diffraction, glare and the exposure ramp are approximate. The projected sky is static, with no radiating gas, source variability or camera damage. The film assumes a point observer and classical gravity throughout.

For physical context see Hamilton and Polhemus, [The edge of locality](https://arxiv.org/abs/0903.4717), and NASA's [Black Hole Anatomy](https://science.nasa.gov/universe/black-holes/anatomy/).
