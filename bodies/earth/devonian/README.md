# A Givetian riverbank

Solar Render's optional Earth scene combines a constrained deep-time sky with a synthetic floodplain. It borrows the vector, noise and camera conventions of the numerical catalog. The normal Horizons workflow has no valid calendar solution this far back. Here the assumed Sun and orbit determine all projected directions.

## Reproduce the scene

Use Linux with a C++17 compiler, OpenMP, the Embree 4 CPU runtime (libembree4.so.4), and the root Python dependencies. The scene uses the Embree 4 single-ray C ABI with shared triangle buffers, no instances and no motion blur. Allow about 6 GiB free memory for the mesh and acceleration structures. This renderer is independent of the catalog workflow and its Python-only tests do not require Embree.

From the repository root run

```sh
python -m unittest discover -s tests -v
cd devonian
python epoch.py
sh build.sh
python make.py trial 1200 2
python audit.py trial
python make.py Bellvale 4200 13
python audit.py Bellvale
```

Choose a fresh prefix on each run. The PNG is display-referred, the JSON records the scenario, projected position, terrain clearance and output checksum, and the .rgb file contains row-major native float32 linear RGB triples. Rebuild after changing any C++ source. A fixed seed controls placement. Compiler optimizations and math libraries can shift the smallest details.

## Reusable checks

- epoch.py converts an equatorial observer and ecliptic orbital configuration into local rays. The hour angle is measured in degrees from solar transit at the March equinox. The site vector is subtracted before computing diameter. Azimuth runs clockwise from north. Camera-space coordinates are right, horizontal forward and up. Position angles are clockwise from local up. The analytic framing function comes from framing.py.
- valley.cpp resolves the visible lower limb against the actual triangle mesh. Clearance is an altitude difference, sampled across 129 bearings in steps of 0.002 degrees down each bearing. The search covers 0.12 degrees above to 1 degree below the limb. A negative reading indicates possible interception. A null result means the search found no obstruction in that interval.
- audit.py checks the PNG hash and measures median display RGB inside the predicted disk and in an upper annulus. It can catch a washed-out or hidden disk on a clear sky. A bright cloud can also give contrast, so inspect the image and the terrain clearance separately. For a different sky, check the refraction formula's domain and revise cloud occultation before using the disk model.
- geometry.hpp creates the channel and ridges. life.hpp and scatter.hpp cover morphology, organ surfaces, sediment sorting and fauna placement. The scene checks mesh height and visibility before adding the small arthropods. The stems and leaves are procedural approximations.

## Evidence and limits

[Retallack and Landing](https://pubmed.ncbi.nlm.nih.gov/24990121/) describe the channel deposit and the upper branch pairs. [Loron et al.](https://doi.org/10.1126/sciadv.aec6277) address the affinity of an older species. The setting combines [regional forest](https://doi.org/10.1016/j.cub.2019.11.067) and [arthropod](https://doi.org/10.1126/science.224.4648.492) evidence. No fossil inventory defines this particular community. There is no recovered local elevation map.

[Huang et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC11331090/) and their [tabulation](https://eartharxiv.org/repository/object/6024/download/11788/) motivate the rounded 370,000 km distance and 22.36 degree obliquity. Modern [Cassini geometry](https://ilrs.cddis.eosdis.nasa.gov/lw13/docs/papers/sci_williams_1m.pdf) is a proxy. The epoch, node, pole orientation, exact distance and weather are hypothetical. The mare pattern is schematic. The sky assumes [standard refraction](https://britastro.org/2019/atmospheric-refraction), [optical air mass](https://doi.org/10.1364/AO.28.004735) and illustrative three-band extinction. Surface colors, haze, cloud illumination, absolute brightness and the lens response remain approximate. Phases of individual ancient evenings are unknowable.

## Dusk revision

This rendering uses a shallow broken cloud layer, varying valley airlight, a warm ground bounce approximation, rough specular reflections, and curved tips with less regular profiles. The sky and sightline are unchanged. To match the new file settings use `python make.py Bellvale-dusk 3840 14` and `python audit.py Bellvale-dusk`. The [reference frame](../reconstructions/Bellvale-dusk.jpg) is also archived as a lossless original in the reconstruction directory.
