# Flights inside giant planets

Jupiter, Saturn, Uranus, Neptune and the hot Jupiter HD 189733 b have no ground, so the camera hangs in their air. Clouds, gas and haze are the same volumes as on Earth, only larger and of other matter.

```sh
python solar.py jupiter --altitude 30 --online                                   # over the ammonia deck
python solar.py jupiter --altitude -4 --lens 216 6 70 --online                    # between two decks
python solar.py saturn --at 28 30 --altitude 38 --lens 200 10 75 --online         # under the rings
python solar.py hd-189733-b                                                      # around another star
python solar.py jupiter --file bodies/jupiter/scenes/lightning.json --online      # a scene you can copy
```

| Option | Meaning |
|---|---|
| `--altitude KM` | height above the level of 1 bar, negative below it. The caption tells the pressure |
| `--at LAT EAST`, `--utc TIME` | place and minute. The ephemeris gives the Sun, and Saturn's rings stand where they belong. Left out, a time with the Sun near 22 degrees is chosen |
| `--lens AZIMUTH ELEVATION FIELD` | direction. 90 degrees beside the Sun gives clouds the most shape |
| `--weather NAME` | a preset instead of the usual decks, or `clear` |
| `--stops`, `--size`, `--final`, `--save FILE` | as everywhere |

On four cores a preview takes half a minute to a minute, a final 2 to 8 minutes.

## Where to put the camera

| World | Altitude in km | What you see |
|---|---|---|
| Jupiter | 25 to 45 | cream deck, white towers, blue-gray sky |
| | -5 to 5 | the ammonia deck above you, the brown hydrosulfide deck below |
| Saturn | 25 to 50 | among cream-colored billows, inside thin haze. 95 is above the haze |
| Uranus | 10 to 25 | between heaps of methane ice |
| | -25 to -17 | under the haze layer, in blue-green light |
| Neptune | 0 to 10 | blue haze below, white streaks above |
| HD 189733 b | 900 to 1100 | white rock dust under a deep blue sky |

A gray, even picture means that you are inside a cloud. Move 10 km up or down, or change `seed`.

## A scene file

```json
{"flight": "jupiter", "lat": 8, "east": 30, "utc": "2026-12-24T09:12Z", "height_km": 36,
 "camera": {"az": 358, "el": 4, "hfov": 60}, "seed": 84,
 "weather": {"wind_m_s": 60, "wind_from": 268, "clouds": [
  {"type": "ammonia-deck", "cover": 0.45}, {"type": "hydrosulfide-deck"},
  {"type": "jupiter-storm", "shape": "storm-b", "at": [358, 230]}, {"type": "ammonia-cirrus"}]}}
```

`"light": [HEIGHT, AZIMUTH]` sets the Sun by hand instead of `utc`. The caption says so. `haze` changes the optical depth of the haze, `spp` the rays per pixel. Every cloud layer takes the settings of [weather.md](weather.md), with `base_bar` instead of `base_m`: the pressure at its base.

**Lightning** of Jupiter is stronger than on Earth: `"lightning": {"flashes": 3, "shutter_s": 10, "energy_mj": 6000}`. Galileo saw up to 16000 MJ of light in one flash, Juno flashes from 0.1 to 100 MJ. Let the Sun stand 5 to 9 degrees below the horizon.

## Add a planet

A planet of ours gets `air` and `weather` in its `body.json`. A planet of another star gets a `flight` with both in `library/worlds/NAME.json`, see `hd-189733.json`. On top of the keys in [weather.md](weather.md):

| Key of `air` | Meaning |
|---|---|
| `deepest_bar` | the lowest level that is drawn. Choose it well below the deepest cloud |
| `gas_height_m` | scale height. `gas_optical_depth` is the scattering of all gas above `deepest_bar` |
| `top_m`, `radius_m` | top of the drawn air above the lowest level, and radius of the planet |
| `abyss` | share of red, green and blue light that comes back from below the lowest level |
| `absorber` | a gas that swallows colors: `gas` names a file in `library/gases/`, `km_amagat` its amount above `deepest_bar`. With `condenses_bar` and `above` only a share of it is left over the level where it freezes |
| `rings_seen` beside `air` | edges, optical depths and brightness of rings |

`library/gases/` holds methane and hot sodium vapor. A new gas is a list of [wavelength in nm, optical depth per km-amagat] from 390 to 720 nm with its source. Then run `python solar.py check NAME` and look at a preview.

## What is real and what is not

Measured: pressures and optical depths of haze and cloud layers, as means over wide areas, the amount of methane, ring edges, the Sun, the star of HD 189733 and the blue color of its planet. Modeled: shape, size and place of every single cloud. No spacecraft has photographed clouds from inside the air of a giant planet, and the shapes come from storms that a weather model grew for Earth. Say this with every picture.

Simplified: one scale height serves for all depths, so heights are right to about a fifth. The planet is a sphere. Methane absorption between a few measured points is an estimate. Far from the camera the pattern of the clouds repeats. Lightning is a glow, its channel is not drawn.

## Sources

Jupiter [2012.06740](https://arxiv.org/pdf/2012.06740). Saturn [1601.02978](https://arxiv.org/pdf/1601.02978), rings [PDS Ring-Moon Systems Node](https://pds-rings.seti.org/saturn/saturn_rings_table.html). Uranus and Neptune [Irwin et al. 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9286428/), streaks [Voyager 2](https://www.jpl.nasa.gov/images/pia00058-neptune-clouds-showing-vertical-relief/). Methane [2311.16422](https://arxiv.org/pdf/2311.16422). HD 189733 b [Evans et al. 2013](https://www.arxiv.org/abs/1307.3239), [Inglis et al. 2024](https://arxiv.org/abs/2409.11395). Lightning [Galileo](https://authors.library.caltech.edu/35931), [Juno](https://authors.library.caltech.edu/102143).
