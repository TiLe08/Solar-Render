# Zeel and the Blue Hollow

Use one command from the repo root. These shots require no network access or GPU. The subjects are fictional.

| Command after `python solar.py` | View |
|---|---|
| `zeel braid` | A split river seen from a grassy ridge above the valley |
| `zeel ice` | A glacial trough at the head of a blue lake |
| `zeel vent` | Backlit steam and a turquoise spring |
| `zeel rush` | White water among rocks and red grass |
| `zeel moor` | Seed heads in the last light |
| `zeel veil --shutter 8` | Moving curtains over the lake |
| `indigo-hourglass` | Two externally lit dust shells with a dense waist, viewed at 21° |
| `dust rift` | A folded gas sheet with turbulent dust |
| `dust shell --turn 20` | An illuminated shell from another direction |
| `nursery --telescope jwst` | A simulated young cluster through a segmented mirror |
| `nursery --telescope hst` | The same field through a four-vane pupil |
| `nursery --telescope roman` | The same field through a six-vane pupil |

Use `find zeel` to see the choices. `--plan` prints a summary without rendering. Add `--json` for parameters. The default preview is 720 × 405. Choose `--quality standard` for 1200 × 675 or `--final` for 1920 × 1080. Use `--size W H` to override the dimensions. `--stops` changes brightness. `--linear` also saves the floating-point data before the display curve.

## Efficient use

Run a known shot once at the desired quality. Identical requests verify and reuse the result. The key includes the resolved settings, relevant renderer files and installed numerical library versions. An unrelated edit to another planet does not invalidate a Zeel image. Keep the default results directory for automatic naming or use `--out DIRECTORY` for a dedicated job. Run `verify DIRECTORY` to check a saved job separately.

Read the short status. Deliver a successful render with its caption. A REVIEW points to a specific concern such as clipped highlights or low contrast. Investigate that concern only. Inspect images for artistic decisions or new effects that the checks cannot judge. Do not run the test suite as part of routine rendering.

## What changes in a picture

### Zeel

Each of the six presets uses the shared CPU landscape renderer. Run `python solar.py setup` only if you lack SciPy, NumPy, Pillow or a C++20 compiler with OpenMP. The scenes are independent studies. Zeel has no observed geography, spectrum, composition, orbital ephemeris or known ecosystem.

- **Planet and light.** We assume a radius of 6,371 km, standard gravity, a solar spectrum and a sea-level pressure of 1,013.25 hPa with an 8.4 km scale height. The air model samples 12 wavelengths from 390 to 720 nm. It includes molecular and aerosol extinction, ozone absorption and approximate multiple scattering. The terrain renderer uses effective curvature to approximate refraction. Camera exposure adapts to scene brightness. Direct comparisons of brightness across the PNGs are unreliable.
- **Land and life.** Five nested grids describe slopes and valley walls. The spring and rapids add a half-metre grid. A drainage heuristic cuts upland gullies. No ice sheet or landscape evolution is simulated. The red reflectance of the turf and lichen is an artistic assumption. The code places blade geometry and seed heads near the camera, with variation in height and wind direction. Farther away, ground color and roughness represent the same cover. Wind, clouds and vegetation are static during each exposure.
- **Rivers.** The Braid uses 164 m³/s and Redwater uses 28 m³/s. These are prescribed discharges. Width comes from the wetted grid cells, corrected for centerline direction. The grade varies along the reach. For each cross-section we solve for normal depth by bisection. The model approximates all branches as equal-depth rectangles with combined area `A` and wetted perimeter `P`. It uses `V = (A/P)^(2/3) sqrt(S) / n`, `Q = A V` and `Fr = V / sqrt(g h)` in SI units. Here `S` approximates the energy slope from the prescribed stage, `n` is Manning roughness and `h` is depth. Calculated ranges cover the upstream half of the finest grid. Outside it the renderer holds the end values. The reported discharge residual checks the numerical inversion. It gives no independent evidence of real flow on Zeel. Froude number influences aeration, slope variance and the amplitude of modeled riffles. Rocks and breaking waves use procedural geometry and shading. There is no momentum balance across hydraulic jumps, sediment transport, or resolved flow past individual boulders.
- **Ice and hot water.** Terminus uses a prescribed glacier surface, localized crevasses, debris bands and RGB ice colors. The lagoon has no thermal model. Boiling Sound assumes an exit speed of 17.8 m/s. The vacuum ballistic height `v²/(2g)` sets the scale of the spray. Condensed droplets drift with the wind and scatter light on direct and reflected paths. The plume is schematic. The renderer does not predict underground pressure, eruption intervals, phase changes or heat transfer.
- **The Long Night.** The aurora uses an Earth-like dipole analogue and an assumed off-frame moon with 0.000000085 times the daytime irradiance. No mapped stars appear. The shutter averages the moving precipitation over time. Try `zeel veil --shutter 0.1` or `zeel veil --shutter 8`. The landscape stays still and each view is metered separately.

The physics settings, camera, sample count and diagnostics travel with each render in `image.json`. Use `python solar.py verify DIRECTORY` to validate a saved job without tracing any light. A river with a missing sampled cross-section stops before ray tracing. The Braid also checks near-channel visibility for normal aspect ratios. The end-of-job checks flag low water or vegetation coverage for the relevant presets. They cannot establish artistic quality or scientific accuracy by themselves.

#### Method references

- [FHWA, Urban Drainage Design, HEC-22, fourth edition, equation 4.5](https://www.fhwa.dot.gov/engineering/hydraulics/pubs/hif24006.pdf#page=61) for steady open-channel velocity.
- [USGS, Professional Paper 627-C, glossary](https://pubs.usgs.gov/pp/0627c/report.pdf#page=4) for hydraulic depth and Froude number.
- [National Park Service, Yellowstone geology](https://www.nps.gov/yell/learn/upload/4_RI_2026_Geology.pdf#page=12) for the terrestrial geyser analogy.
- [NSIDC, flowline](https://nsidc.org/learn/cryosphere-glossary/flowline) and [crevasse](https://nsidc.org/learn/cryosphere-glossary/crevasse) for glacial features.

### Telescope studies

- The Blue Hollow spans 23.04 arcseconds. The diffraction model integrates the squared Fourier transform of an ideal pupil over detector pixels and 17 wavelengths per channel. Each finite kernel has unit sum. Light leaving the image is lost. For the infrared examples, color is illustrative. These are idealized pupils without real instrument response, calibration or aberrations.
- `python solar.py galaxy m51 --telescope hst` uses the portrait camera’s angular pixel scale. A galaxy fills a wide field and the PSF can fall within one pixel. Use the nursery to see the pattern. With galaxy, explicit `--out FILE.png` keeps the legacy file export. Omit it to use the job cache. Existing galaxy source licenses still apply.

## Optional gas, video and browser tools

`python solar.py dust shell` builds one CPU volume, advects it in a seeded curl-noise field and solves four orders of light scattering. Use `--orders 1` to isolate the direct term. The first scatter uses a Henyey–Greenstein phase function. Later orders use six axial directions and isotropic redistribution. `--turn DEGREES` rotates the volume. Color, unresolved filaments and star positions are illustrative. This is a snapshot with procedural turbulence. It does not evolve magnetohydrodynamics.

`python -m engine.hdr shell --out orbit.mp4` exports a silent three-second, 24 fps camera arc using one lighting solve. It needs ffmpeg with libsvtav1. The default width is 640 pixels. Increase `--width` in steps of 32 and use `--frames` to set the length. The video uses ten-bit AV1, BT.2020 primaries and the PQ transfer function. Brightness is an artistic mapping with 203 nits at linear white. For existing sequences, `engine.hdr.encode` accepts an iterator of linear RGB frames. This exporter is separate from cached stills.

`python solar.py viewer` prints the path of a standalone, interactive Kerr study. Open that HTML file in a WebGPU browser. The disk starts paused at half resolution. Drag to rotate and use the wheel to change distance. The browser uses its own idealized disk and sky. The CPU black-hole portraits remain available independently.

## Implementation and checks

Selected code from [astro-sim](https://github.com/bcjordan/astro-sim/tree/d90b2ec14bea9572cac2622caed0d662a20402bf) is included in [engine/astro](../engine/astro). Its [MIT license](../engine/astro/LICENSE) and [notices](../engine/astro/NOTICE) are bundled. The CPU extracts cover curl-noise advection, phase function, reference slab calculations, color space and transfer functions. The self-contained Kerr viewer adapts the upstream WebGPU assets. No CIE or Bruneton data tables or upstream runtime are bundled.

For code changes, `python -m unittest discover -s tests -p test_expedition.py` checks the Kerr shadow against Bardeen’s curve, optical depth, exposure averaging, flux conservation, a slab solution, the PQ transfer and cache integrity.
