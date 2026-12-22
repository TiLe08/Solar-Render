# One giant, two images

This Solar Render extension simulates Gaia DR4 5388401961667825408 (TIC 147346546). Both images and the movie depict the same giant. The light on the smaller arc has travelled around the other side of a hypothetical compact lens. The two images join as the line of sight to the lens enters the stellar disk. There is no luminous material in the model except the star.

## Evidence and interpretation

David Jimenez Alba's [v1.0.0 release](https://github.com/Belzedar94/gaia-dr4-lower-mass-gap-bh-candidate-and-eclipsing-triple/releases/tag/v1.0.0) provides the data. The [SkyDex account](https://skydex.org/gaia-dr4-lower-mass-gap-bh-candidate-and-eclipsing-triple) explains the alternatives. Use P1 alone. The eclipsing triple, P2, is elsewhere on the sky.

The archive's ap_xp branch gives an effective temperature of 4,979 K, a radius of 9.988 solar radii and a mass of 1.444 solar masses. These are inferred stellar parameters. The joint dark-companion fit uses 161 astrometric transits and 76 velocities. The optional fit script checks the Keplerian velocity curve against all 76 measurements after conversion to TDB. It recovers an RMS of 1.86245 km/s. This check uses the supplied fit. It does not independently establish a black hole.

The example uses the single `map_dark` solution (3,814.683 d, e = 0.51132, i = 71.146 degrees) to keep correlated values together. The dynamical mass function gives 2.825 solar masses for the assumed single companion. The relative semimajor axis is 7.751 AU and the periastron distance is 3.788 AU. The release's posterior medians differ from this point estimate. The XP and RVS branches have companion mass medians of 2.91 and 3.61 solar masses. An unresolved multiple companion remains possible.

## Camera and light

- Ring uses a 72,000 km observer radius measured from the compact object's centre. The lens axis grazes the stellar disk at 0.9972 radii. The angular scale uses a 4.13 degree horizontal tangent-plane sensor with an off-axis crop. The Einstein radius is 0.877055 degrees. The predicted capture cone has radius 0.017248 degrees, about 35 pixels across its diameter in the full-size still. The wide dark patch mostly shows directions missing the star.
- Pair uses 285,000 km and a 2.40 degree sensor. The primary extends beyond the frame to emphasize the scale of the secondary. The Einstein radius is 0.439528 degrees.
- Crossing shows 300 positions at 72,000 km. The framing follows the images and eases through the two limb crossings. Ten seconds is playback time. These are hypothetical local static observers, with no claim about spacecraft dynamics or an observed event. The Earth's sightline has no such alignment in this fit.
- The solver integrates Schwarzschild rays with Solar Render's last-sky orbit integrator, transforming camera angles to its infalling frame. It intersects the outgoing asymptote at the distant star using its impact parameter. The stellar centre is specified at emission. Both direct images use the same surface brightness field. There is no extra magnification factor. An independent integration of the first integral checks the ring radii. Higher winding images extremely close to the capture cone are omitted, along with spin, time variability, orbital aberration, wind emission and background stars at this exposure.
- The surface is synthetic. Granules use a nominal 12 pressure scale heights based on mass and radius, with a turbulent cellular pattern. See [Mathur et al. 2011](https://doi.org/10.1088/0004-637X/741/2/119). The star uses a grey atmosphere, wavelength-dependent Planck emission through the toolkit's visible observer table, approximate limb opacity and a fixed projected texture. A warm camera response, veiling glare and highlight compression are display choices. This is a broadband visualization, with no spectral line transfer or measured photospheric map.

## Reproduce the views

Use the repository's base Python dependencies and g++ with OpenMP on Linux. Only film mode needs FFmpeg with libx264. Run from the repository root.

```bash
python -m black_holes.lensing.render preview
python -m black_holes.lensing.render stills
python -m black_holes.lensing.render film
```

The preview makes two 840 × 600 PNGs. The stills use 4200 × 3000 pixels with 16 samples per pixel. The movie uses 1620 × 1080 at 30 fps. Each run writes images or a movie and matching JSON records under `renders/lensing`. Repeating a mode replaces its outputs. Use `--out DIRECTORY` to keep runs separate. Builds and intermediate tables use a temporary directory.

The [bundled model](tic147346546.json) contains the stellar parameters, orbit and derived scales for the example. No network access is needed. To repeat the velocity check, point the fit script at an extracted copy of [the discovery release](https://github.com/Belzedar94/gaia-dr4-lower-mass-gap-bh-candidate-and-eclipsing-triple/tree/0027ca44930517bdc4063e71a2cf7eb12507cda5) with its original inputs and outputs directories.

```bash
mkdir -p requests
python -m black_holes.lensing.fit /path/to/release > requests/rebuilt.json
python -m black_holes.lensing.render preview --model requests/rebuilt.json
```

## Reuse the renderer

The Python driver uses the model's `rg_km` (GM/c²), `distance_km` (source centre to lens), `radius_km`, `scale_height_km` and `star.teff_gspphot` (kelvin). Supply consistent derived values and replace the example provenance for any new system. The fit script is specific to the P1 archive. The atmosphere assumes a cool giant and a distant source. Keep temperatures in the 2500–6500 K range and verify the source spectrum before adapting it to other stars.

The still camera definitions and movie path live in [render.py](render.py). Each camera row stores the symmetric horizontal field in degrees, crop centre x and y in image widths relative to the optical axis, stellar offsets x and y in source radii and exposure. Screen y increases downward. The renderer uses the same fixed texture throughout each sequence.

[geometry.py](geometry.py) checks the source extent against the ray table, then the driver compares the C++ ring and capture angles with an independent calculation to within one millionth of a degree. This numerical tolerance measures agreement between methods. It does not reflect uncertainty in the astrophysical parameters. The observer distance must exceed 4000 GM/c², and both ordinary images must fit the tabulated angular range. Cropping at the camera remains possible by design.
