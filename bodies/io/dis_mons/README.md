# Io · Dis Mons

Numerical reconstruction of a view toward Jupiter during PJ58. Camera height 1.6 m, 62° horizontal field of view, 7° tilt above the local horizontal. UTC 2024-02-03 17:49. The chosen site is 70.8497212° N, 40.0163612° E. The digits reproduce the calculation. The physical site is much less certain.

## Reproduce the frame

In a Linux environment with a C++17 compiler and OpenMP, run these commands from the repository root.

```bash
python3 -m pip install -r requirements.txt scipy
bash bodies/io/dis_mons/render.sh
```

The first run downloads about 78 MB of public JunoCam and HST data and verifies each file against sources.json. It reads cached JPL tables, solves the viewpoint, prepares the surface and sky textures, compiles the CPU renderer and checks the projected alignment and actual terrain mask. Inputs and terrain tiles are cached under .build/dis-mons. Allow about 2 GB of free disk and 4 GB of free memory. Results go to results/dis-mons with a PNG, geometry and validation JSON, the shadow measurements and a linear RGB plus coverage float buffer. The script reuses the same working directory on repeat runs. Run one instance at a time.

The foreground uses the common fragments.hpp geometry with relative density 1.85, seed 253 and a 4.65 radian sampling rotation chosen for composition. The sampling rotation affects the distribution of fragments only. The model samples each pixel twelve times. Lens spread is computed at lower resolution for the two broad, low-energy tails. The direct component stays at full resolution.

## Observation and model


- Ravine et al., JunoCam Observations of Io, Table 3, https://doi.org/10.1029/2024JE008924. I identified the informal Steeple Mountain with Dis Mons. I used the reported location 70.4° N, 321.2° W as the nominal summit and the preliminary 5 km height above the plain. The whole massif is much larger than the portion in frame. A change to the assumed peak position or height changes the required camera location.
- NASA/JPL-Caltech/SwRI/MSSS, Gerald Eichstädt processing, PIA26484, 30 December 2023, https://science.nasa.gov/photojournal/juno-captures-north-polar-region-of-io/. The JunoCam view has a source resolution around 1.8 km per pixel. The distributed JPEG is resampled. The selected dark shadow narrows near JPEG pixel (1230,1776). The CSV records contiguous dark chords in a crop beginning at (820,1280). The normalized chord lengths contribute to a ridge profile. The local color sample provides relative variation. Identification of the shadow, registration, shadow-to-height transfer, palette, cross-section and relief away from the ridge are approximate. This is a synthetic terrain model constrained by imagery, not a stereo elevation grid. Fine cliffs, rocks and frosty deposits are procedural. The observer sits on a modeled plain. The site solver uses a reference spheroid with radii 1829.4 and 1815.7 km. The ground patch uses a local curvature approximation.
- NASA/JPL Horizons topocentric observer tables, https://ssd.jpl.nasa.gov/horizons/. See sky.json for exact requests, Sun, pole, phase, apparent diameter, moon positions and range. East longitude 40.0163612° corresponds to a returned Io site longitude of 319.9836388° W. Center means the direction to the full planet center, independent of the brighter sunlit area. The brightest small object at left is Europa. Seven nearby satellites were tested for visibility with approximate shading. Ganymede and Callisto lie outside the field.
- NASA/ESA Hubble OPAL, Simon et al., WFC3/UVIS Cycle 30 rotation A, 5–6 January 2024. STScI/MAST, https://archive.stsci.edu/hlsp/opal/opal-jupiter-cycle-30. These maps predate the selected moment by about four weeks. F631N, F502N and F467M are scaled using the OPAL Cycle 30 calibration factors. A transit remnant is replaced with nearby belt data. The oblate ray intersection, sub-observer meridian, polar orientation and phase set the projection. Three bands and a simplified cloud scattering model give an approximate color and limb response. No claim is made for exact weather or absolute radiometry.
- Low solar illumination, sampled solar disk for ground shadows, approximate Jupiter light and indirect fill. Fixed exposure with highlight compression and slight lens scatter. I omitted visible ring light at the nearly edge-on viewing angle. No local plume, significant dust, atmospheric glow or aurora is assumed in this sunlit exposure. Their absence in the image does not establish their physical absence.

## Jupiter just above the summit

Use the same Python environment as above. From the repository root, render a preview pair or the full pair with either command.

```bash
bash bodies/io/dis_mons/above.sh both preview
bash bodies/io/dis_mons/above.sh both final
```

The two profiles use the same site, UTC, lighting, clouds, lens and foreground. Choose `spire` instead of `both` for the sharp illustrative shape from the earlier shot. Choose `clear` for a broad reconstruction that uses the preliminary 81 × 33 km block dimensions and a normalized shadow profile. The profile does not determine the full terrain. The unknown orientation, flank slopes, nominal peak location and local plain elevation can all change the result. The small-scale deposits and clasts are sample realizations.

The default 0.85° vertical gap uses cached Horizons tables. A custom angle requires fresh tables on the first run, for example `bash bodies/io/dis_mons/above.sh both preview 0.6 --online`. The online option sends site coordinates, target IDs and times to JPL. The solver looks for a station with a specified gap of 0 to 1.6 degrees at the fixed epoch. The image check requires at least one clear pixel row and can reject a small gap. Use a larger angle if the terrain intersects Jupiter. The output folder is results/above-GAP-QUALITY. The code checks the angular solution and compares the frame's actual terrain coverage with an independently calculated conic section of Jupiter. Bounds use column centers. Faint scattered light is excluded.

The default site is 72.2860835° N, 44.4945025° E, about 84.36 km in horizontal tangent distance from the assumed peak. The summit is only 2.08° high from this station. The 49.5° rectilinear horizontal field and 6.5° camera pitch give a 3840 × 2880 final image. The nominal peak is centered in azimuth. Its vertical separation is measured from the geometric outline on that azimuth, including unlit parts. Its appearance below the visible clouds depends on phase. The JSON files also report how the gap changes if the summit height is varied while the camera remains fixed. These are sensitivity scenarios, not a statistical confidence interval.

The angular calculation uses a spheroidal Io and the topocentric apparent direction to an oblate Jupiter. The terrain grid matches the nominal peak's height relative to the observer's tangent plane. A local spherical approximation supplies curvature elsewhere. The solver cannot establish that the camera position is level or that no other terrain would obstruct the view. A model can reproduce pixel alignment much more precisely than the available images locate the actual summit.
