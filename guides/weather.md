# Clouds, weather and air

One weather engine serves present-day Earth and every other world with air. Clouds, storms, fog, rain and snow are volumes that cast shadows, dim the Sun and are lit from all sides. You describe them with a few words, and each word can be changed by a number.

```sh
python solar.py earth --at monument-valley --utc 2024-07-20T01:35Z --weather thunderstorm --online
python solar.py earth --at stowe-vermont --utc 2023-10-12T14:00Z --weather valley-fog --online
python solar.py mars --at gale --utc 2024-05-02T00:40Z --lens 247 4 50 --online          # blue sunset
python solar.py mars --at gale --utc 2024-05-01T22:00Z --lens 160 6 65 --weather dust-storm --online
```

On Earth the recorded weather of the hour is the default. A preset replaces it, so say so with the picture. On other worlds the default is `clear`: gas and the usual dust.

## Presets

`library/weather/` holds them, one short file each: `fair`, `showers`, `thunderstorm`, `overcast`, `steady-rain`, `snowfall`, `valley-fog`, `mackerel-sky`, `lens-clouds`, `dust-storm`, `mars-ice-clouds`, `lightning`, `ring-around-the-sun`, `layered-sky`, `torn-clouds`. Use a name as `--weather NAME` or as `"weather": "NAME"` in a scene file.

## Your own weather

```json
"weather": {
 "clouds": [{"type": "cumulonimbus", "at": [78, 48], "rain_mm_h": 45}, {"type": "cumulus", "cover": 0.08}],
 "fog": {"visibility_m": 900, "depth_m": 60, "patchy": 0.6},
 "wind_m_s": 6, "wind_from": 200, "temperature_c": 26
}
```

| Key | Meaning |
|---|---|
| `clouds` | up to six layers. Each names a `type` from `library/clouds/` and may change the settings below |
| `cover` | share of the sky, 0.01 to 1 |
| `at` | [azimuth in degrees, distance in km] of the first cloud of the layer. A storm with a place stands alone. 30 to 45 km away it fits into the frame with its anvil. Let `wind_from` cross the view, then the anvil spreads to one side and young towers step down on the other |
| `base_m`, `thickness_m`, `cell_m` | height above the ground, depth, width of one cloud or cell |
| `optical_depth` or `extinction_per_m` | how thick the cloud is for light |
| `bumps` | how much the noise eats away: 0 is smooth, 1 normal, 2 ragged |
| `wisps` | -1 leaves round billows, 0 lets the water of the cloud decide, 1 tears everything into combed threads |
| `softness` | width of the thin rim, 0.2 to 4. 0.6 is crisp, 1 normal, 3 melts into the sky |
| `swirl` | for sheets, 0 to 3: how far eddies have folded the pattern. 1.5 looks like the belts of Jupiter |
| `shear` | for sheets, -6 to 6 in whole numbers: how far the wind has slid the north over the south. 2 already makes streets |
| `waves_m`, `crests` | for sheets: length of waves that run along the wind, and their strength from 0 to 1.5. On Earth 1000 to 5000 m look like undulatus |
| `color` | [red, green, blue] left after one scattering, for clouds of other matter. Light is scattered often, so [0.99, 0.94, 0.8] is already golden |
| `base_bar` | inside giant planets, instead of `base_m`, see [flights.md](flights.md) |
| `rain_mm_h`, `virga` | rain below the layer, snow below 1 °C, and the share that dries up on the way |
| `halo` | for clouds of ice crystals, 0 to 1: the share of tidy six-sided crystals. 0.3 gives a faint ring, 1 a rich display |
| `lightning` | `{"flashes": 3, "shutter_s": 6, "at": [78, 17]}`. Needs a cloud that rains. `at` is where the first flash comes down and may be left out, then it takes the heaviest rain in view. `energy_mj` is the light of one flash, 4 on Earth. `open` is the share of flashes that leave the cloud through its side |
| `fog` | visibility in m, depth in m, patchiness from 0 to 1 |
| `dust_optical_depth` | dust in the air. 0.5 is a calm day on Mars, 3 a storm |
| `wind_m_s`, `wind_from`, `temperature_c` | wind leans rain, stretches anvils and drives waves |
| On Earth also | `humidity`, `snow_depth_m`, `cloud_low` and the other values of the record, see [earth.md](earth.md) |

Cloud types: `cumulus`, `towering-cumulus`, `cumulonimbus`, `stratocumulus`, `stratus`, `nimbostratus`, `altocumulus`, `altostratus`, `cirrus`, `cirrostratus`, `lenticular`, `mars-water-ice`. The seed of the scene moves the clouds.

## From a look to numbers

Clouds are volumes of drops, not bodies with a skin. A layer has a plan, and noise eats into it from the rim, where dry air mixes in. Layers may stand at the same height: they blend and shade each other, so mix two or three instead of tuning one.

| You want | Try |
|---|---|
| Crisp cauliflower | `cumulus` or `towering-cumulus`, `"wisps": -0.4, "softness": 0.6` |
| Torn shreds after a front | `"wisps": 0.7, "softness": 1.8, "bumps": 1.4` |
| Tendrils under a deck | a `stratus` with `"cover": 0.3, "wisps": 0.9` just below the base of the other layer |
| Many levels | the preset `layered-sky`, then change one layer after the other |
| Clouds that melt into mist | `"softness": 3, "bumps": 0.6`, and a second layer of the same type with half the optical depth |
| Large and small side by side | the same type twice, once with `cell_m` three times as large and little `cover` |
| Swirls and bands | a sheet with `"swirl": 1.5`, `cell_m` near the size of the eddies |
| A wall of clouds in the distance | `towering-cumulus` with `cover` 0.05 and the camera at a low place |
| Drama | the Sun 5 to 15 degrees high, 60 to 120 degrees beside the camera. Straight behind you clouds look flat |

Noise at the rim is finer than a pixel in previews. Judge grain only in a final.

**A new type** is a JSON file: `python solar.py new cloud NAME`, fill it in, `python solar.py check NAME`. `form` picks the shape: `heaps` and `storm` are grown clouds (below), `sheet` is a layer of cells, `ice` a streaky veil, `lens` a stack of smooth plates. `python solar.py new weather NAME` starts a preset.

## Grown clouds

Heaped clouds and storms are not drawn. A small weather model, `engine/weather/grow.cpp`, let warm, moist air rise, condense, mix and rain, and `library/clouds/grown/` keeps the clouds that came out. A scene only places them, turned, mirrored and scaled, so they cost no more than any other cloud. Detail finer than the model's cells is added: noise on fair clouds, and on towers and storms round lobes that carry smaller lobes, as on a cauliflower.

You need this only to add shapes. Growing takes 20 minutes to an hour on four cores:

```sh
python -m engine.grown grow fair 256 256 128 16 24 6 11 /tmp/a             # kind, cells east north up, cell in m, minutes, snapshot every, seed, output
pip install scipy                                                         # only for packing
python -m engine.grown pack /tmp/a-018.f32 256 256 128 16 fair fair-c      # cuts out each cloud and stores it
```

Kinds are `fair`, `congestus`, `storm` and `calm-storm`, a storm in weak wind that stands upright. Pack both storms as `storm`. Every file in the folder is used at once: the seed of the scene decides which cloud stands where. Set `"shape": "storm-b"` in a storm layer to choose the storm yourself, so that new files never change your picture. Take snapshots while the clouds are young and sharp. Old ones are ragged and thin.

## Lightning and halos

**Lightning** is a light source. Each flash gives 4 MJ of visible light, spread over the time the shutter is open. It lights the cloud from inside, the rain and the land. By day it hardly shows, as in reality. Use dusk or night, with the Sun 8 to 14 degrees down, and a shutter of 4 to 20 seconds. The path of each channel is invented. On Earth the channel itself is drawn. On other worlds you see only its glow in the clouds.

**Halos** come out of the crystals. `engine/weather/ice.hpp` sends light through many thousand six-sided plates and columns as they float: the 22 degree ring, the sundogs beside it, the circle through the Sun and the arc on top appear by themselves and change with the height of the Sun. Use `--weather ring-around-the-sun` with the Sun 15 to 35 degrees high and a lens of 70 degrees or more.

## Another world's air

A `body.json`, or a scene file, describes air as data under `air`:

| Key | Meaning |
|---|---|
| `gas_optical_depth`, `gas_height_m` | Rayleigh scattering of the whole column at 550 nm, and the height in which the gas thins to 1/e. Earth has 0.097 and 8400 |
| `ozone_du` | ozone, which makes twilight blue. Earth has 300 |
| `dust_optical_depth`, `dust_height_m` | floating particles |
| `dust` | `radius_um`, `variance`, `index` and `absorption` as [wavelength in nm, imaginary index] pairs |

The dust is not painted. `engine/aerosol.py` computes how such particles scatter each color in each direction from Mie theory, and the color of the sky follows. The butterscotch day and the blue sunset of Mars come out of particle size and iron oxide alone. `star_k` in a scene file sets the temperature of another star, for example 3200 for a red dwarf.

The rays need a clear view of the ground, so Titan and Venus keep their own opaque sky under `atmosphere`. It is brightest overhead, as under every deep scattering layer above dark ground. `sight_rgb_m` sets how far red, green and blue light carry, and `toward_sun` (0 to 1) how much brighter the Sun's side is.

## What is real and what is not

Measured: the amount of cloud, wind, temperature and ozone in the recorded weather of Earth, and the dust properties of Mars. Modeled: the shape and place of every cloud. Light in clouds is an estimate for many scatterings, not a full simulation. Rain and snow follow the drop sizes of Marshall and Palmer and the snowflakes of Gunn and Marshall. A rainbow appears by itself where the Sun stands behind you and rain in front.

Grown clouds have the right physics but no real counterpart: no picture shows the cloud that stood there that day. Lightning has the measured brightness and an invented path. The share of tidy crystals in a halo is a choice.

Clouds stand still, also in a long exposure. There are no tornadoes and no hail.

## For developers

`engine/weather/` depends on nothing else. `air.hpp` is clear air, `clouds.hpp` all clouds, `ice.hpp` halos, `bolt.hpp` lightning, `low.hpp` fog, rain and snow, `heaven.hpp` joins them into light from every direction. `sky.cpp` is a small program that computes the sky of any world and writes one file. A renderer reads it with `layer.hpp`, which offers the light of the open sky, the light on a surface, haze over a distance, and cloud shade. `engine/skies.py` is the Python side.

## Sources

Hillaire 2020, *Computer Graphics Forum* 39, 13, and Bruneton and Neyret 2008, *Computer Graphics Forum* 27, 1079 (air). [Jendersie and d'Eon 2023](https://research.nvidia.com/labs/rtr/approximate-mie) (light scattering of drops). Bohren and Huffman 1983 (Mie theory). Marshall and Palmer 1948, Gunn and Marshall 1958 (drops and flakes). ITU-R P.1814 (rain and snow in light). [Tomasko et al. 1999](https://ui.adsabs.harvard.edu/abs/1999JGR...104.8987T) (Mars dust). [Quick and Krider 2013](https://doi.org/10.1002/jgrd.50182) (light of lightning). Weisman and Klemp 1982 (air before a storm), Kessler 1969 (rain in the model). Greenler 1980, *Rainbows, Halos and Glories*. [WMO Cloud Atlas](https://cloudatlas.wmo.int) (cloud types).
