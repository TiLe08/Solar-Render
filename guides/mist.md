# Mineral haze of hot giant planets

`python solar.py corundum-haze` shows HAT-P-7 b at the edge of day the way published models support it: no gem colors, no storm towers, a thin pale haze of corundum grains over a dark deck of silicate and iron whose waves run to the horizon, and a star 28 degrees wide. For the artistic version with gem colors use `ruby-and-sapphire`.

Use this tracer where a world has thin or thick mist of known grains and no solid clouds. For clouds with shapes use [flights](flights.md).

## From numbers to light

1. `temperature` by pressure and hydrostatic balance give heights (`engine/mist.py`).
2. Each layer has minerals, a grain radius and a share of the mass of the gas. Mixed grains follow Bruggeman's rule, and Mie theory gives color, loss and directions of scattering. Refractive indices stand in `library/minerals.json`.
3. Rayleigh scattering of hydrogen and helium, and the lines of sodium and potassium, come from the pressure at each height.
4. `engine/mist/mist.cpp` follows light paths through a round atmosphere. The star is a disk with its measured limb darkening. Soft shadows, the glow around the star and the heat of the grains follow from that.
5. `quiet` in `engine/mist.py` takes the grain of counted paths out. Its guide is the sunlight that reaches the lower clouds directly, computed without noise, so crests and shadows stay. Light is spread, not lost.

`tests/test_mist.py` checks it in an even oven, where every view must show the same black body, and above the air, where the star must have its true size.

## Settings

A scene file has `"flight": "hat-p-7-b", "mist": true` and may set `lat`, `east`, `eye_bar` (pressure at the camera), `camera`, `span` (range of the brightness curve), `spp` (light paths per pixel) and `seed`. A preview of 960 x 540 takes about a minute and a half on four cores, a final of 1920 x 1080 just under half an hour.

A planet gets the haze from `mist` in `library/worlds/NAME.json`. Copy that of [hat-p-7](../library/worlds/hat-p-7.json). `from_bar` and `until_bar` say between which pressures a layer begins and ends. `waves` lists trains of gravity waves: length in m, height in m and the turn of their direction in degrees against `wind_from`. `billows` lists length and height of irregular relief. Both lift the lower clouds. `sheet_m` is the thickness of the sheets of the upper haze, each with its own streaks, and `patchy` is the share of the grains that gaps may lack.

Three things decide whether the picture shows an atmosphere or a gray wall:

- The amount of upper haze (`oxides.mass_share`). Near an optical depth of one along the line of sight it hides everything behind it. Here 2 percent of the aluminum leaves the view open.
- The camera stands between the decks, a little above the lower clouds, and looks along them. From far above they look flat.
- Streaks need thickness. A pattern that reaches through the whole haze looks like a hanging curtain.

## What is real and what is not

Measured: the star, its size in the sky and its limb darkening, mass and radius of the planet, the refractive indices at room temperature. From published models: which minerals, where, grain size and amount. Assumed: the exact temperature profile, the iron share, every streak and wave. The [world file](../library/worlds/hat-p-7.json) lists it all, and `notes.md` repeats it beside each picture. Nobody has seen these clouds, and the corundum in them has not been detected.
