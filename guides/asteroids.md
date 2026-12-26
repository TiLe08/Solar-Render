# Asteroids and their moons

```sh
python3 solar.py hover kleopatra                                   # from space, in good light
python3 solar.py hover hektor --beside skamandrios                 # past the moon at the asteroid
python3 solar.py hover kleopatra --utc 2008-09-20T06:00Z --tilt 60 --turn 40 --zoom 1.5
python3 solar.py psyche-portrait                                   # the metal-rich asteroid, a tested shot
python3 solar.py hover psyche --at -5 150 --altitude 75 --lens 130 -68 55 --utc 2030-06-15T00:00Z
python3 solar.py kleopatra-from-its-moon                           # standing on the moon, a tested shot
python3 solar.py cleoselene --at -45 -20 --utc 2008-09-24T06:00Z --look kleopatra --online
```

`hover` works for every small body with a shape: `python3 solar.py hover mars` answers with their names. Sun, spin and orbits are true for the minute. Only the camera is chosen.

- Without `--utc` it takes a good minute near the `visit` date of the body.
- `--tilt` is the angle from the north pole of the asteroid, `--turn` its longitude under the camera. Left out, the Sun stands 50 degrees to the side.
- `--beside MOON` puts the camera beyond the moon. The moon then looks far too large next to the asteroid, as in a photograph with something close in front. Say how far each one is. The output lists it.
- The picture is turned so that the light comes from above. Lit from below, craters look like domes.
- `--at LAT EAST --altitude KM --lens AZ EL FIELD` puts the camera low above a place, as in a low orbit. The horizon of a small body is far below eye level: from 75 km above Psyche it lies 52 degrees down, so look down 60 degrees or more.
- `--roll DEGREES` turns the picture, for light from above or a better outline. Space has no up.
- In a file: `{"hover": "kleopatra", "beside": "cleoselene", "utc": "...", "share": 0.2, "hfov": 40}`. `share` is the size of the moon in the frame, `away_km` the distance without `beside`.

From the ground of a moon, a long asteroid stands upright near the equator and lies along the horizon near a pole. Latitudes from 45 to 75 degrees on the side that faces the asteroid (east longitude near 0) give the best views.

## What is known

| | Shape | Orbit |
|---|---|---|
| Kleopatra | measured from Earth, facets of about 9 km | JPL |
| AlexHelios, CleoSelene | only the size | measured. Place on the orbit trusted in September and October 2008 |
| Hektor | from its changing brightness, convex, so a waist between two lobes would not show. Published mean diameters run from 175 to 256 km, JPL's 225 km is used | JPL |
| Psyche | measured from Earth, facets of about 17 km, with a map of brighter and darker regions | JPL |
| Skamandrios | only the size | refitted here to 13 Keck positions, trusted from July 2006 to 2011 |

No spacecraft has reached any of them yet. Every crater is invented. Its number follows counts on surfaces full of craters, its place comes from dice, and it is the same in every picture.

## Psyche is not a mirror

Pictures of a gleaming metal world are art. What is measured says dust and rubble, at least on top:

- Density about 4.0 to 4.2 g/cm3 ([Viikinkoski et al. 2018](https://arxiv.org/abs/1810.02771), [Farnocchia et al. 2024](https://doaj.org/article/5f5f7cfa65654311bb5c9f4f3b0e5f04)), half that of iron. So it is rock and metal, or very porous metal.
- It reflects only a tenth to a fifth of the light. Its spectrum fits metal powder with some pyroxene and dark carbon-rich rock ([Cantillo et al. 2021](https://arxiv.org/abs/2105.12712)).
- Radar and heat show much metal, in patches ([Shepard et al. 2021](https://arxiv.org/abs/2110.03635), [de Kleer et al. 2021](https://arxiv.org/abs/2105.11372), [Cambioni et al. 2022](https://authors.library.caltech.edu/114823)).

So it is drawn with the light law of Lutetia, a similar asteroid that Rosetta passed ([Hasselmann et al. 2016](https://arxiv.org/abs/1710.01356)). NASA's Psyche spacecraft arrives in summer 2029. Replace the shape and this section when it does.

`--what-if bare-metal`, or the shots `psyche-bare-metal` and `psyche-bare-metal-low-orbit`, show the opposite on purpose: a third of the ground bare iron, and craters as deep and sharp as in solid iron. These pictures carry the word SPECULATIVE inside the image. Never crop it off and never present them as the likely look.

`--what-if metal-compounds`, or `psyche-metal-compounds` and `psyche-metal-compounds-low-orbit`, answers what the compounds of its metal would look like in patches: brown iron sulfide, the same baked violet black, orange rust, pale pyroxene, and bare iron under straw, purple and blue films of oxide. The colors are measured, the places invented, and the average stays Psyche's own. Add `--stretch 3` to make faint colors three times stronger. The picture then says so.

A `what_if` in `body.json` has a `label` for the picture, `says`, changes to `relief` (`depth`, `rim`, `wear` compare with craters in rock), `metal`, `assumptions` and `sources`. `metal` holds `base` and `regions` (LAT, EAST, radius in degrees, strength) for how much lies bare, `reflects` (color at a right angle), `rough` (0.1 polished, 0.5 sandblasted) and `crust` (how much darker the inside of young craters is). `film` puts an oxide on the metal: `oxide`, `least` and `nm` (usual and greatest thickness in nanometers). `compounds` lists colored patches: `mineral`, `base` (.42 touches about half of the ground), `most` (greatest cover), `scale_km`, `soft`, and what pulls them, `steep`, `fresh` and `dark`. `dust` is the color of what lies between. Choose it so that the whole keeps the measured color.

`python -m observations.minerals` lists the minerals with their color, computed from laboratory spectra in `data/optics/minerals.json`. NASA's RELAB archive holds thousands more. Add the reflectance from 400 to 700 nm with its spectrum number.

## Craters by age

With `"history": true` in `shape.relief`, craters are laid down in the order of their age (`engine/history.cpp`). New ones come as 1/D^3 and one of diameter D wears away after a time that grows with D, which leaves the 1/D^2 of surfaces full of craters. A young large crater wipes out all older ones inside it, of any size, so some places are crowded and others nearly bare. A fresh crater is 0.19 of its width deep from floor to rim. Only the ground in the picture is fine, down to one triangle per pixel, and a closer look shows the same craters and more. Hektor and Kleopatra still use the older, simpler craters.

`shape.hapke` gives the light law measured on a body: `w` (single scattering albedo), `g` (below 0: back to the light), `rise` and `wide` (brightening near full light), `slope_deg` (roughness) and `credit`. Without it a simple law for dark dust is used. It works in `hover`, not yet for a camera on the ground.

## Another asteroid

1. `python3 solar.py new asteroid NAME`.
2. Models of thousands of asteroids are at [DAMIT](https://damit.cuni.cz) (CC BY 4.0), with pole, turn and paper. Many come without a size. Scale them to a measured diameter and say which.
3. Save corners in km and triangles as `data/shapes/NAME.npz`. If the model has a brightness map, add it as `albedo`, one number per triangle. Very long or thin triangles leave creases, so resample such a model on an even ball first.
4. Set `shape.relief`, see [CONTRIBUTING.md](../CONTRIBUTING.md#bodies). Without it a coarse model looks like a cut gem.
5. For a moon, give `elements` and check them against telescope positions, not only against the table of the paper.
