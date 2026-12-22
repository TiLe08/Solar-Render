# Solar Render • Expedition

A standalone extension to [Solar Render](https://github.com/TiLe08/Solar-Render/tree/8422943d5eb42b781b94633675e89dc633d1262e). In a checkout, the extension uses the root render.cpp and fragments.hpp. Standalone distributions can place copies of those files in toolkit/. The additional cameras, terrain traversal, optics and scene studies live alongside them. This package works offline after dependency installation. It can sit in its own directory in a Solar Render checkout.

## Render

Use Python 3.12 on Linux, a C++17 g++ compiler with OpenMP, and the dependencies in requirements.txt. Run these commands in the directory containing render.py.

```bash
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python render.py --width 800 --out proofs
python render.py Enceladus --width 3840 --out polar
python render.py Miranda Titan --width 2560 --out selected
python render.py --width 2560 --out rerendered
```

The five names are Miranda, Titan, Enceladus, Pluto and Sun. Omitting names runs all five. Outputs are PNG and JSON files. Use a fresh output directory to keep old renders. The optional --linear flag retains a float32 NumPy array before the display transform. The solar array carries the same scalar intensity in each channel. Results can differ slightly across compilers, processors and library versions.

## Change a shot

Copy projects/views.json and pass --settings with the new file path. Each entry gives the seed, pitch, roll, horizontal field of view, relative exposure, full-resolution samples per pixel and terrain grid depth, in order. All angles are in degrees. The grid depth is zero for scenes without terrain. A depth of 12 gives 4096 × 4096 cells. The preview uses at most depth 10 and one sample unless overridden. The --spp and --depth options override the defaults. The aspect ratio is 8 to 5. Keep the camera inside the modeled patch and recheck framing and shadows for changed settings.

- toolkit/camera.hpp supplies the camera, sphere intersection and deterministic sampling.
- toolkit/relief.hpp intersects terrain triangles in depth order. Upper height bounds skip regions that are clear of the entire ray segment.
- toolkit/film.py, optics.py and euv.py handle exposure, the optical response and color.
- projects/ice.hpp sets the terrain, illumination and the Miranda planet model. projects/polar.hpp defines the south polar terrain and the fracture coordinates shared by projects/jets.hpp. The latter integrates continuous curtains and narrower jets using the multiscale Gaussian projector in toolkit/column.hpp.
- projects/occultation.hpp tabulates atmospheric columns and projects a backlit atmosphere.
- projects/arcade.hpp projects optically thin strands onto a simulated telescope sensor.

The tests cover camera geometry, sphere crossings, a thin ridge, 256 triangle traversal comparisons, diffraction energy, negative roundoff, invalid film inputs, fracture alignment, flux and depth checks on the plume projection, and a complete small Enceladus frame. They test implementation behavior. Viewpoints.md explains which quantities have observational support.
