# Mineral haze of hot giant planets

`python solar.py corundum-haze` shows HAT-P-7 b at the edge of day the way published models support it: no gem colors, no storm towers, a pale haze of corundum grains over darker layers of silicate and iron, and a star 28 degrees wide. For the artistic version with gem colors use `ruby-and-sapphire`.

Use this tracer where a world has thin or thick mist of known grains and no solid clouds. For clouds with shapes use [flights](flights.md).

## From numbers to light

1. `temperature` by pressure and hydrostatic balance give heights (`engine/mist.py`).
2. Each layer has minerals, a grain radius and a share of the mass of the gas. Mixed grains follow Bruggeman's rule, and Mie theory gives color, loss and directions of scattering. Refractive indices stand in `library/minerals.json`.
3. Rayleigh scattering of hydrogen and helium, and the lines of sodium and potassium, come from the pressure at each height.
4. `engine/mist/mist.cpp` follows light paths through a round atmosphere. The star is a disk with its measured limb darkening. Soft shadows, the glow around the star and the heat of the grains follow from that.

`tests/test_mist.py` checks it in an even oven, where every view must show the same black body, and above the air, where the star must have its true size.

## Settings

A scene file has `"flight": "hat-p-7-b", "mist": true` and may set `lat`, `east`, `eye_bar` (pressure at the camera), `camera`, `span` (range of the brightness curve), `spp` (light paths per pixel) and `seed`. A preview of 640 x 360 takes about half a minute on four cores, a final of 1600 x 900 about 15 to 20 minutes.

A planet gets the haze from `mist` in `library/worlds/NAME.json`. Copy that of [hat-p-7](../library/worlds/hat-p-7.json). `from_bar` and `until_bar` say between which pressures a layer begins and ends. `waves` lists length in m, height in m and the ratio of width to length. `patchy` is the share of the grains that gaps may lack.

## What is real and what is not

Measured: the star, its size in the sky and its limb darkening, mass and radius of the planet, the refractive indices at room temperature. From published models: which minerals, where, grain size and amount. Assumed: the exact temperature profile, the iron share, every streak and wave. The [world file](../library/worlds/hat-p-7.json) lists it all, and `notes.md` repeats it beside each picture. Nobody has seen these clouds, and the corundum in them has not been detected.
