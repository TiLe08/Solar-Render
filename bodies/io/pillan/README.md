# Pillan Patera, Io · Eye-level reconstruction

Open [Pillan ground view in Actions](https://github.com/TiLe08/Solar-Render/actions/workflows/pillan-ground.yml). Select **Run workflow** and choose **preview** or **final**. The workflow produces the eye-level PNG, a three-panel comparison of different rim heights and a JSON evidence record. For local rendering use the dependencies below and run `bash bodies/io/pillan/floor.sh final` from the repository root. The scratch directory is `.build/ground` and the final files are in `results/pillan-floor-final`. Use `preview` in place of `final` for a faster run. The older overlook remains available separately.

## Close view from the floor

Run `bash bodies/io/pillan/near.sh preview` or `bash bodies/io/pillan/near.sh final` from the repository root with the dependencies below. Run one at a time because they share `.build/near`. The first run downloads and verifies the PIA02536 JPEG. The script writes `Pillan-Near.png` and `Pillan-Near.json` in `results/pillan-near-preview` or `results/pillan-near-final`. The preview is 1120 × 896 and the final is 3200 × 2560. The ground workflow above still generates the wider comparison.

The close camera uses the same illustrative November epoch and nominal 440 m relief as the ground view. Its eye point is 1.6 m above the modeled ground at 11.8055444° S, 117.4497923° E. The digits reproduce the offset from the wider camera and do not indicate survey precision. Azimuth is 9°, pitch 14° and horizontal field of view 72°. The model puts the main lip 729 m away horizontally, about 443 m above eye level. The debris fan hides part of the drop. The updated Horizons tables put the Sun 28.43° up and Jupiter 27.46° below the horizon. Only part of the modeled plume is in frame.

In `runnels.hpp`, filaments travel in vertical sections at 1.796 m/s². They lose normal velocity on impact and can separate from the wall. Their flight time drives a cooling estimate with assumed crust disruption. A gap threshold splits diverging filaments. Small-scale variations use physical coordinates to avoid stretching textures across impacts. The lower stream blends the cooling estimate with an illustrative mix of hotter newly exposed lava and cooler crust. The grid stops at the reference plane. Where terrain dips below it, a visibility test checks that intervening ground hides each cutoff from this camera. Neither the visible breaks nor the surface flows conserve mass. Spray is illustrative. The steep wall, its strata, the talus blocks and the foreground are procedural. The fall comes from one hypothetical crossing, and the precise shape and color of the flow at this time are unknown. See the ground view notes below for image sources, optical assumptions and the meaning of the directional area estimates.

## Choosing the time and place

The ground model uses a November 8, 1997 daylight scenario during Galileo's E11 encounter. [Keszthelyi et al., Tables 3a and 3b and section 3.2](https://rpif.asu.edu/daw_pdf/2001Keszthelyietal.pdf) report a plume and separate hot spots during E11. They associate the southern hot spot with lava cascading into the patera. The floor continued to change between C10 and E14. We do not know the exact arrangement of exposed rock and lava at 05:30 UTC.

The assumed camera at 11.84° S, 117.415° E looks along azimuth 30° at zero pitch, 1.6 m above the local surface. The nominal rim is about 2.2 km away. The model puts the crossing in the vicinity of the published Pillan-S coordinates, within about 8 km of the reported hot spot. The [IAU feature outline](https://planetarynames.wr.usgs.gov/Feature/4729) is approximate. No local survey locates the depicted crossing, the landing site or a safe route. The dated JPL Horizons records put the Sun 28.46° up at azimuth 277.01° and Jupiter 27.42° below the horizontal.

The [E11 plume measurements](https://lasp.colorado.edu/mop/files/2018/07/Chapter-8.compressed.pdf) give an E11 height corrected for viewing geometry of 118 ± 28 km. We adopt that reference height and place the vent at the nominal Pillan-N hot spot, 80.8 km away at azimuth 357.4°. Only the lower plume appears near the left edge. The exact apex, opacity, particle distribution and color remain uncertain.

## Interpreting the image

- The June 1997 eruption left a broad dark deposit. The floor scene models a dry patch of older flow overlaid with dust, broken rock and a low flow margin. It uses [PIA02536](https://www.jpl.nasa.gov/images/pia02536-1997-lava-flows-near-pillan-patera-io/) for variations in surface brightness at 19 m/pixel. This Galileo observation covers a separate part of the flow field in 1999. No terrain heights were derived from the image. Rock sizes, slopes, colors, layering and shadows depend on the assumed relief.
- The 440 m nominal relief is one choice. The comparison varies it to 220 and 660 m using the same viewpoint and exposure. These values illustrate sensitivity and carry no observational confidence limits. High and low views also update the talus, path and cooling times. The wall model allows free flight until the slope intercepts the stream, then follows the wall. Time since release thereafter is a proxy. The model omits full fluid and gas dynamics.
- For the light from the lava the renderer uses the [CIE 1931 two-degree observer](https://cie.co.at/datatable/cie-1931-colour-matching-functions-2-degree-observer) over 360–830 nm. The integration weights combine the color matching functions at 1 nm with a 5772 K solar reference and a linear RGB transform. Thermal radiance relative to the Sun is sampled every 5 nm. Negative values are brought into gamut at constant luminance. Blur and pixel averaging operate on linear light. The display transform compresses highlights, and the PNG carries an sRGB profile. A display cannot reproduce the actual brightness range of this scene.
- The [September 1997 Galileo image in PIA02501](https://www.jpl.nasa.gov/images/pia02501-changes-at-pillan-patera/) shows the broad dark deposit. Its red, green and violet composite is enhanced, with roughly 5 km pixels. The three median colors at radii of 0–10, 10–22 and 22–32 pixels around (561,134) in the 1040 × 349 image constrain the relative hue of the dust. These are display colors from the central region of the deposit. Their absolute brightness and the precise location of individual pixels do not transfer to the simulated site.
- The yellow and red spectral shapes use approximate 20 nm samples from [Trumbo et al., Figure 1](https://arxiv.org/abs/2212.08783), digitized from the visible curves over 380–780 nm, with the ends extended to the integration limits. The curves describe regional materials elsewhere on Io. The blend of these spectra with the Galileo colors, absolute reflectances, dust coverage and local rock types are assumptions. The blue plume, roughness, bounce light, lens response and exposure remain illustrative. No visor is simulated.
- [McEwen et al., Table 2](https://www.researchgate.net/publication/252093057_Extreme_Volcanism_on_Jupiter%27s_Moon_IO) give a 1300 K single-temperature fit and 0.029 km² effective emitting area for Pillan-S during E11. This guided the choice of exposed fraction. The JSON reports area equivalents from the ground camera at 750 and 1000 nm. For each visible hot sample we multiply its projected area by its filling fraction, gray emissivity and the ratio of its Planck radiance to that at 1300 K. This scale check cannot reproduce the SSI bandpasses, orbital aspect or aggregate signal from all the rim crossings. Agreement cannot verify terrain or stream geometry.

### Reproducing the color inputs

The derived weights and median colors ship with the code. No additional downloads are needed for these inputs during rendering. To check the medians, run `python bodies/io/pillan/materials.py PIA02501.jpg` on the [NASA JPEG](https://assets.science.nasa.gov/content/dam/science/psd/photojournal/pia/pia02/pia02501/PIA02501.jpg), credited to NASA/JPL/University of Arizona. To rebuild the observer weights, run `python -m pip download --only-binary=:all: --no-deps colour-science==0.4.6` in a temporary directory, followed by `python bodies/io/pillan/observer.py /path/to/colour_science-0.4.6-py3-none-any.whl` from the repository root. Both inputs are hash checked. The latter script reads the published CIE table from the wheel as data.

---

## Earlier scenario · Pillan Patera, Io · June 1997

Two views from the same modeled bench inside the patera. The wide frame follows the lava over the rim. The upright frame looks up into the dust above the distant vent.

Open [Pillan Patera in Actions](https://github.com/TiLe08/Solar-Render/actions/workflows/pillan.yml), select **Run workflow** and choose **preview** or **final**. The workflow offers the PNGs and a JSON record of the geometry and assumptions as individual downloads for seven days.

For Linux with Python 3.12 and g++ with OpenMP, run these commands from the repository root.

```bash
python -m pip install -r requirements.txt scipy==1.17.0
bash bodies/io/pillan/render.sh preview
bash bodies/io/pillan/render.sh final
```

The two sizes use separate results directories and share a scratch directory. Run them sequentially. The first run downloads the public Galileo mosaic and checks its SHA-256. For offline use, put the original [PIA02536 JPEG](https://assets.science.nasa.gov/content/dam/science/psd/photojournal/pia/pia02/pia02536/PIA02536.jpg) at `.build/pillan/Galileo.jpg`. The two Horizons records are included.

| Output | Preview | Final | Horizontal field | Pitch |
|---|---:|---:|---:|---:|
| Pillan-Falls.png | 1200 × 800 | 3840 × 2560 | 76° | 10° |
| Pillan-Plume.png | 896 × 1120 | 3072 × 3840 | 73° | 27° |

## What constrains the reconstruction

- [Keszthelyi et al. (2001)](https://rpif.asu.edu/daw_pdf/2001Keszthelyietal.pdf) identify three rim crossings and two distinct hot spots corresponding to the vent and cascades. The view depicts a possible split into multiple streams at one crossing.
- [Galileo's June 28 composite](https://science.nasa.gov/image-article/apod-2007-february-11-io-the-prometheus-plume/) shows the bluish Pillan plume about 140 km above Io. The separate Prometheus plume lies elsewhere. [Williams et al.](https://ntrs.nasa.gov/citations/20030075730) place the temperature peak near that date. Whether the falls and high plume looked like this simultaneously is unknown.
- [PIA02536](https://www.jpl.nasa.gov/images/pia02536-1997-lava-flows-near-pillan-patera-io/) shows the later surface at 19 m/pixel on October 11, 1999. Credit NASA/JPL/University of Arizona. A filtered interior crop supplies small albedo variations at that scale. No local elevation map or registered surface photograph is used.
- [Revised temperature study](https://doi.org/10.1016/j.icarus.2007.07.008) estimates a lower bound near 1340 °C. The model adopts 1650 K (1377 °C) for fresh melt.
- The assumed station is at 11.58° S, 116.35° E, facing azimuth 342° at 02:00 UTC on June 28, 1997. JPL Horizons gives the Sun at elevation 65.09° and Jupiter centered at −26.34°. The camera is about 1.6 m above a hypothetical bench 52.4 m above the flow. The rim is roughly 2.5 km away. These are illustrative local coordinates and relief. The model uses a vent 80 km away at azimuth 351° to approximate the northerly separation of the hot spots.

## How to change the model

1. In `falls.cpp`, edit the rim height and the channel table. Each entry sets offset, half-width, horizontal speed and exit thickness in SI units. The eight nominal channels total about 14,816 m³/s before gaps. This is a scenario parameter for one crossing. The assumed 1,230 m drop gives about 37 s in free fall and 66 m/s of vertical impact speed. Sheet thickness decreases with speed for fixed width. Procedural breakup, age resets, spatter, pool cracks, and impact heating are visual approximations. The model does not solve viscosity, mass redistribution after rupture, or the complete flow field.
2. In `model.py`, change melt temperature or effective thermal properties. The gray surface radiates into vacuum with a growing conductive depth. Latent heat is omitted. Three broad Planck bands use the apparent solar diameter to set the reference white. Local bounce light and reflections are approximate. The exposure and point spread in `expose.py` give a tone-mapped display image. Pixel colors are unsuitable for temperature retrieval.
3. In `plume.py`, the target apex sets a reference vertical launch speed of 683 m/s. A distribution of speeds and directions evolves in central gravity with a two-second step until reimpact. The model bins particle residence time by radius and height. In `dust.hpp`, sky rays integrate this density with single scattering. Changes in launch rate, filaments, optical depth, and blue tint are illustrative. No gas dynamics, plume shadows or multiple scattering are solved. The field extends beyond the frame because the camera sits under the canopy.
4. This is a dedicated fixed-site model. To relocate it, update the Horizons records, scene orientation, relative vent bearing, local relief, and projection limits together. The sky integrator assumes the Sun and Jupiter are outside both frames. Check `tests/test_pillan.py` and update its scene assertions if changing the setup.

Use `python -m unittest discover -s tests -p test_pillan.py -v` for the offline numerical checks.
