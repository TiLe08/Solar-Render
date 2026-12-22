# An early Hadean summit

An optional Solar Render experiment at a nominal age of 1 Myr after lunar formation. Both views use identical geometry. A speculative low column permits a view across cloud tops toward a rising Moon. The 100 bar reference obscures it even at an assumed 8 km elevation. A long-lived terrestrial magma ocean would preclude this station entirely. No surviving survey fixes this landscape or sky.

## Run

Use Linux with g++, OpenMP, the Embree 4 single-ray runtime (libembree4.so.4), Python 3.12, NumPy 2, Pillow and SciPy. Allow 6 GiB or more of available RAM and 1 GiB of scratch for the final pair. From the repository root, with the root dependencies installed, run

```sh
python -m pip install scipy
python -m unittest discover -s tests -v
cd hadean
sh build.sh
python make.py trial 1280 3
python audit.py trial
python make.py Hadean 3840 8
python audit.py Hadean
python orbit.py Hadean-skyline.txt
```

Use a new prefix per job. Rebuild whenever the shared renderer or headers change. A prefix alone passed to make.py redevelops an existing linear buffer. The buffer is row-major native float32 in height × width × 2 × RGB order, thin first. The JSON records the hypothesis, geometry, two pressure profiles and checksums. The audit verifies the PNGs, checks the horizon calculation and compares colors in the predicted inner disk and an upper annulus. A cloud or a bright ridge could confound the contrast test. Inspect both frames. Small differences in libm, compiler and CPU may change the triangulated skyline and station solution.

## Reusable parts

- orbit.py uses the Devonian vector conventions and catalog framing module. For an equinox at fixed lunar right ascension, it varies the observer's solar hour angle at latitude 18° S. The result is a hypothetical station east of the subsolar meridian. The Moon is a sphere at nine Earth radii. Project the topocentric vector after subtracting the station. Test eclipse clearance separately. The atmospheric lookup uses spherical shells above the camera and a far-source refraction approximation.
- summit.cpp scans the mesh from +9° to −5° every 0.01° of bearing across the inner 38° of the field. The initial vertical step is 0.04°, followed by bisection. This assumes a continuous ridge within the search range near the disk. Detached fragments, very thin features and atmospheric bending of terrestrial rays can affect the result. The station search reserves 0.052° of clearance, roughly five pixels in the final. The comparison uses the same scene even where the target is optically inaccessible.
- summit.hpp reuses the shared Devonian Embree wrappers. It creates a fractured rim, clasts, a shallow channel and spatter. light.hpp uses a Planck lookup from Pillan's color matching data. Surface temperatures and reflection parameters are illustrative. Spatter is ballistic without drag, liquid and crust are prescribed, and the short vent plume is a perspective opacity field. No flow simulation is implied.
- deck.hpp integrates a turbulent cloud volume in kilometres with curvature, approximate self-shadowing and aerial perspective. Sky, haze, cloud illumination and the display response are approximations. The deep case uses diffuse light and omits the inaccessible disk and distant cloud structure. The straight-chord calculation is an opacity diagnostic, unsuitable for predicting an apparent angle under strong ducting. Neither case solves a coupled climate or multiple scattering model.

## Evidence

[Korenaga 2023, Fig. 5](https://doi.org/10.1016/j.icarus.2023.115564) provides a fast cooling branch and uncertain early recession. [Sleep, Zahnle & Lupu 2014](https://doi.org/10.1098/rsta.2013.0172) discuss the long hot alternative. Rapid cooling still permits a thick atmosphere. The 2.2 bar datum is a deliberate sensitivity experiment. [He et al. 2021, Table 2](https://doi.org/10.5194/acp-21-14927-2021) gives the CO₂ cross section at 532 nm, extrapolated here as inverse wavelength to the fourth power. [Saxena et al. 2017](https://doi.org/10.1016/j.epsl.2017.06.031) and [Maurice et al. 2020](https://doi.org/10.1126/sciadv.aba8949) inform the young lunar lid. [Salmon & Canup 2012](https://doi.org/10.1088/0004-637X/760/1/83) motivate omitting a persistent formation disk. [USGS shield volcanoes](https://www.usgs.gov/faqs/how-big-are-hawaiian-volcanoes) and [lava crust observations](https://www.usgs.gov/media/images/radial-fracture-patterns-halemaumaus-lava-lake-surface-kilauea-volcano-summit) are modern analogues.
