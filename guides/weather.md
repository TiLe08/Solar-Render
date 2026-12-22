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

`library/weather/` holds them, one short file each: `fair`, `showers`, `thunderstorm`, `overcast`, `steady-rain`, `snowfall`, `valley-fog`, `mackerel-sky`, `lens-clouds`, `dust-storm`, `mars-ice-clouds`. Use a name as `--weather NAME` or as `"weather": "NAME"` in a scene file.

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
| `bumps` | 0 is smooth, 1 normal, 2 ragged |
| `rain_mm_h`, `virga` | rain below the layer, snow below 1 °C, and the share that dries up on the way |
| `fog` | visibility in m, depth in m, patchiness from 0 to 1 |
| `dust_optical_depth` | dust in the air. 0.5 is a calm day on Mars, 3 a storm |
| `wind_m_s`, `wind_from`, `temperature_c` | wind leans rain, stretches anvils and drives waves |
| On Earth also | `humidity`, `snow_depth_m`, `cloud_low` and the other values of the record, see [earth.md](earth.md) |

Cloud types: `cumulus`, `towering-cumulus`, `cumulonimbus`, `stratocumulus`, `stratus`, `nimbostratus`, `altocumulus`, `altostratus`, `cirrus`, `cirrostratus`, `lenticular`, `mars-water-ice`. The seed of the scene moves the clouds.

**A new type** is a JSON file: `python solar.py new cloud NAME`, fill it in, `python solar.py check NAME`. `form` picks the shape: `heaps` grow from plumes, `sheet` is a layer of cells, `ice` a streaky veil, `storm` a tower with an anvil, `lens` a stack of smooth plates. `python solar.py new weather NAME` starts a preset.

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

Clouds stand still, there is no lightning, and there are no halos of ice crystals.

## For developers

`engine/weather/` depends on nothing else. `air.hpp` is clear air, `clouds.hpp` all clouds, `low.hpp` fog, rain and snow, `heaven.hpp` joins them into light from every direction. `sky.cpp` is a small program that computes the sky of any world and writes one file. A renderer reads it with `layer.hpp`, which offers the light of the open sky, the light on a surface, haze over a distance, and cloud shade. `engine/skies.py` is the Python side.

## Sources

Hillaire 2020, *Computer Graphics Forum* 39, 13, and Bruneton and Neyret 2008, *Computer Graphics Forum* 27, 1079 (air). [Jendersie and d'Eon 2023](https://research.nvidia.com/labs/rtr/approximate-mie) (light scattering of drops). Bohren and Huffman 1983 (Mie theory). Marshall and Palmer 1948, Gunn and Marshall 1958 (drops and flakes). ITU-R P.1814 (rain and snow in light). [Tomasko et al. 1999](https://ui.adsabs.harvard.edu/abs/1999JGR...104.8987T) (Mars dust). [WMO Cloud Atlas](https://cloudatlas.wmo.int) (cloud types).
