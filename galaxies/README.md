# Galaxies

Real galaxies as three-dimensional scenes, built from calibrated telescope images. No picture is painted or generated.

```sh
python solar.py galaxy                              # names
python solar.py galaxy m51                          # as seen from Earth
python solar.py galaxy m51 --tilt 60 --turn 30      # from any other side
python solar.py galaxy m83 --tilt 75 --zoom 2.5 --final --out m83.png
```

`--tilt` 0 looks straight down, 90 at the edge, 180 from below. `--turn` walks around. `--stops` exposes longer or shorter, `--size W H` sets the pixels, `--linear` adds the physical brightness as an array. A preview takes about 20 seconds, a final some minutes. A JSON file beside the picture names sources and assumptions.

They also stand in the skies of planets: `python solar.py andromeda-disk-b --look milky-way`.

| Name | Sharpness of the images |
|---|---|
| `m51`, `m83`, `ngc1300` | Hubble mosaics of most of the disk, 7 to 15 parsecs. The rim comes from photographs taken from the ground |
| `m74`, `m100`, `m66` | Hubble for the inner disk, photographs from the ground outside |
| `andromeda`, `m33`, `m81`, `m101` | Photographs from the ground, 10 to 50 parsecs |
| `milky-way` | Measured bar, light profile and arm position. Clouds and clusters are borrowed from M83, because nobody has seen it from outside |

## What is measured

- **Light and color** of every place in the disk, in solar luminosities per square parsec. Total magnitudes are compared with published photometry by `python solar.py check NAME`.
- **Glowing hydrogen** in `m51` and `m83`, from the narrow H-alpha filter minus the starlight.
- **Dust** where it reddens the stars behind it. A smooth layer typical for spirals is added.
- **Tilt and distance**, from the papers named in each `galaxy.json`.

## What is modeled

- **Depth.** A picture has none. Old stars get a layer with a scale of 280 parsecs, young stars, gas and dust thin layers that rise and fall at random, the bulge a round shape. Seen edge-on, single dust clouds are random.
- **Light in the dust.** Dust dims by the measured extinction law and scatters starlight with the albedo 0.6 (Weingartner and Draine 2001). The scattered light is taken as even in all directions.
- **Places behind foreground stars** are filled from the same distance to the center. Gaia motions tell which stars belong to our Galaxy.
- **The camera** is a long exposure with a little glare. The eye would see a faint gray cloud.

## License of the maps

`light.jpg` and `dust.jpg` of every galaxy here contain plates of the Digitized Sky Survey, also those of the Milky Way through M83. STScI [licenses these](https://archive.stsci.edu/dss/copyright.html) under CC BY-NC-SA 4.0: science, teaching and other non-profit use with credit, no commercial use, and derived pictures under the same terms. The rights belong to the observatories that took the plates: Caltech and AURA for the Palomar surveys, the UK research council and the Anglo-Australian Observatory for the southern ones. The PHANGS-HST mosaics are CC BY 4.0. For commercial pictures, rebuild with Hubble and Pan-STARRS only, by leaving out `survey` and `profile`.

## Add a galaxy

1. `python solar.py new galaxy NAME`, then fill in center, distance, tilt and published magnitude. The inclination should be below 80 degrees, or there is no disk to unfold.
2. Choose the images in `images`:
   - `survey: "photographs"` uses the Digitized Sky Survey, which covers the whole sky. It needs `profile`, the published light of disk and bulge, or a Hubble mosaic to calibrate the plates. `plates: "poss1"` covers fields up to six degrees with one plate.
   - Without `survey`, Pan-STARRS is used. It is linear and sharper, but it subtracts light wider than a few arcminutes as sky. Use it for small galaxies north of declination -29 only.
   - `hubble` lists mosaics by filter. Look in the PHANGS-HST folders on archive.stsci.edu.
   - `radius_kpc` is the edge of the map, `faintest` the surface brightness where it fades out, `bulge_kpc` the size of the bulge, `erase` a list of companions to remove, `companions` a list to keep as round galaxies.
3. `python galaxies/build.py NAME` downloads the images and writes `light.jpg`, `dust.jpg` and `maps`. It needs astropy, healpy, pyarrow and SciPy. Rendering needs none of these.
4. Look at it from above, at 60 degrees and edge-on. Then `python solar.py check NAME` and `python -m engine.bundle --sync`.

`near_side_deg` follows from the rotation: arms trail, and `position_angle_deg` points to the side that moves away from us. If the arms unwind counterclockwise on the sky, the near side is the position angle plus 90, otherwise minus 90.

## Method

Projection of one image into depth follows Hildebrand et al., [3D reconstruction and visualization of spiral galaxies](https://otik.uk.zcu.cz/bitstream/11025/1352/1/Hildebrand.pdf). Thickness and dust are in the range of the radiative transfer fits of [Bianchi 2007](https://arxiv.org/abs/0705.1471). `sky/galaxy.cpp` marches rays through the layers, `portrait.py` holds the camera, `build.py` the image work.

The lensing study for clusters of galaxies is in [cluster_lens](cluster_lens/README.md).
