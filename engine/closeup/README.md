# Solar Render • Expedition

Close-up terrain, haze, plume and false-color optics for five offline scenes. The camera, terrain traversal, optics and film response here are reusable. The scene models live with their bodies.

## Render

Use Python 3.12 on Linux, a C++17 g++ compiler with OpenMP, and SciPy. Run these commands from the repository root.

```bash
python -m pip install -r engine/closeup/requirements.txt
python -m unittest tests.test_closeup -v
python engine/closeup/render.py --width 800 --out proofs
python engine/closeup/render.py Enceladus --width 3840 --out polar
python engine/closeup/render.py Miranda Titan --width 2560 --out selected
python engine/closeup/render.py --width 2560 --out rerendered
```

The five names are Miranda, Titan, Enceladus, Pluto and Sun. Omitting names runs all five. Outputs are PNG and JSON files. Use a fresh output directory to keep old renders. The optional --linear flag retains a float32 NumPy array before the display transform. The solar array carries the same scalar intensity in each channel. Results can differ slightly across compilers, processors and library versions.

## Change a shot

Copy views.json and pass --settings with the new file path. Each entry gives the seed, pitch, roll, horizontal field of view, relative exposure, full-resolution samples per pixel and terrain grid depth, in order. All angles are in degrees. The grid depth is zero for scenes without terrain. A depth of 12 gives 4096 × 4096 cells. The preview uses at most depth 10 and one sample unless overridden. The --spp and --depth options override the defaults. The aspect ratio is 8 to 5. Keep the camera inside the modeled patch and recheck framing and shadows for changed settings.

- camera.hpp supplies the camera, sphere intersection and deterministic sampling.
- relief.hpp intersects terrain triangles in depth order. Upper height bounds skip regions that are clear of the entire ray segment.
- film.py, optics.py and euv.py handle exposure, the optical response and color.
- ice.hpp sets the terrain, illumination and the Miranda planet model. bodies/enceladus/polar.hpp defines the south polar terrain and the fracture coordinates shared by projects/jets.hpp. The latter integrates continuous curtains and narrower jets using the multiscale Gaussian projector in toolkit/column.hpp.
- bodies/titan/occultation.hpp tabulates atmospheric columns and projects a backlit atmosphere.
- bodies/sun/arcade.hpp projects optically thin strands onto a simulated telescope sensor.

The tests cover camera geometry, sphere crossings, a thin ridge, 256 triangle traversal comparisons, diffraction energy, negative roundoff, invalid film inputs, fracture alignment, flux and depth checks on the plume projection, and a complete small Enceladus frame. They test implementation behavior. Viewpoints.md explains which quantities have observational support.
