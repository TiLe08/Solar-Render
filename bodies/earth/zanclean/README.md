# The Zanclean flood at Noto Canyon

The cliff is on the present seabed off SE Sicily. This is a scenario for a subaerial phase of the proposed overspill into the eastern Mediterranean about 5.33 million years ago. The open water drop, camera ledge, sea level and placement of individual rocks are hypothetical. For the evidence, figures, uncertainty and comparison with the Strait of Gibraltar see the [field notes](../reconstructions/Noto-field-notes.pdf).

## Run locally

Start at the repository root on Linux. Use Python 3, NumPy, Pillow, a C++17 compiler with OpenMP and Embree 4 (libembree4.so.4). Allow 6 GiB or more for geometry, buffers and runtime. The C++ program uses the same Embree ABI and vector routines as the Devonian renderer. The stills can be restored without rendering or installing Embree.

```sh
python -m unittest discover -s tests -v
cd zanclean
python survey.py
sh build.sh
python footprint.py
python drive.py preview 1280 3
python drive.py Noto 3840 7
```

Use a new prefix. Outputs are .rgb (native float32 RGB radiance, row-major), .png (developed display image) and .json (inputs, audit and SHA-256). Rebuild after changing headers. Seeds are fixed. Compiler optimizations and differences in math libraries can change small details.

## From survey to rays

- survey.json contains hand-read positions on [Fig. 4a and b of García-Castellanos et al.](https://doi.org/10.1016/j.earscirev.2019.103061) using a 1191 by 1586 px rendering of page 6. The map and CIR-07 reflector incorporate bathymetry and seismic data. These are approximate figure measurements. No full sonar grid or raster image is distributed. Treat plan registration as uncertain by at least hundreds of metres.
- survey.py calibrates two map ticks per axis and converts time to depth at 1500 m/s in water. The flow axis is an assumed 65° azimuth. Positive v points to its right. The renderer uses (u, -v, z), positive up, with z relative to the modeled lip. The model transfers the profile shape to the mapped head, rescales relief to 700 m, suppresses the modern upstream rise to 23% and restores an exposed shelf. This is an idealization of the buried palaeosurface. The side walls and small relief are procedural.
- drive.py fixes the north rim point, daylight and camera. canyon.hpp builds the terrain, angular clasts, pool and falling surface. The nominal transverse discharge quadrature omits dry slots at the lip. It does not account for all submerged rock, local turbulence or entrained air. spray.hpp models optical depth and sun attenuation in a 3D grid. flood.cpp shades bedrock, water, sky and haze. The flight equation excludes drag and surface collisions. The geometry can hide water where it meets rock.
- camera.hpp samples 381 cross-stream stations at the crest, two later flight fractions and the nominal intersection with the pool. The last row uses the pool reference level, excluding short waves. Each row spans the whole envelope including gaps. wet_in_frame restricts it to the modeled sheet mask at launch and at that point. clear_to_5m and wet_clear count rays without an intersection before the last 5 m. The first audit uses only terrain and debris, the second includes the water meshes. Neither includes optical extinction by spray. These are visibility diagnostics for a model, not claims about the exact view in the Pliocene.

[The 2018 interpretation](https://doi.org/10.1038/s41598-018-19446-3) constrains rock type and head geometry. [The regional flow study](https://doi.org/10.1038/s43247-024-01972-w) provides context for velocities and discharge. The renderer is not a hydrodynamic solver.
- footprint.py projects all 2,871 columns of the falling grid with the final camera, retaining even the dry gaps. It stops each column after reaching 28 m below the pool reference to include a roughness allowance. A failed projection returns a nonzero status. See the [archived result](../reconstructions/footprint-results.txt). This separate frustum check does not evaluate visibility through rock, water or spray.

## Use the measurements elsewhere

[Open the map controls](Noto.geojson) to view the approximate rim and the selected station in a GIS. [CIR-07.csv](CIR-07.csv) contains along-profile distance, two-way travel time and approximate modern depth. Keep the seismic distances in section coordinates. The map alone cannot place each depth pick at a unique geographic location. Run `python controls.py` from this folder to regenerate both files from survey.json.
