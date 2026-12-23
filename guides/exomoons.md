# Moons like Earth at other stars

Stand on an invented moon with air, water and plants, under its own star and the giant planet it circles. The orbits, sizes, phases and colors of the light are computed. The world itself is made up, and every caption says so.

```sh
python solar.py ember-sunset --online                      # tested picture, about a minute
python solar.py ember-sunrise --online                     # the same place in the morning, the planet three quarters lit
python solar.py ember-night --online                       # lit by the full planet
python solar.py ember-eclipse --online                     # the planet hides the star, its rim glows
python solar.py ember-diamond --online                     # the star comes out again
python solar.py ember-shore --online                       # evening on a beach, with breaking waves
python solar.py ember-sunset --size 2560 1600 --online     # larger. Set "spp": 40 in a copy of the scene for a clean final
```

The land is borrowed: height data of a real place on Earth, because no invented relief looks as good as eroded rock. Whatever is green there takes the plants of the other world.

## Scene

Start from `library/exomoons/scenes/ember-sunset.json`. It is an [Earth landscape](earth.md) with `world` in place of `utc`:

| Key | Meaning |
|---|---|
| `lat`, `east` | the place on Earth that lends its shape |
| `world.name` | a file in `library/exomoons/` |
| `world.lat`, `world.east` | where you stand on the moon. The planet hangs straight above 0, 0 and never moves. At 90 degrees east or west it sits on the horizon |
| `world.star_el`, `world.evening` | height of the star in degrees, evening unless `false`. Negative for twilight and night |
| `world.season` | turns the stars against the star of this world, in degrees along its year. Changes only dark skies |
| `world.turn` | turns the whole sky clockwise against the borrowed land |
| `plants` | plants at a chosen place: `type`, `at` [azimuth, meters], `height_m`. Types: `parasol`, `plume`, `fern`, `rosette`, `cushion`, `lantern` |
| `grass`, `stone_share`, `cloud_seed` | amount of undergrowth, share of bare ground under stones, other clouds with the same plants |
| `rills`, `crumble`, `shade` | depth of the gullies on slopes, roughness of loose soil, how far the camera opens the shadows |
| `surf` | breaking waves at a shore, `{"height_m": 1.4}`, see [earth.md](earth.md) |
| `crop`, `exposure` | render only a part of the frame, as shares [left, top, right, bottom], at the exposure of another picture. The cheap way to check details at full size |

The phase of the planet follows from the place. In the evening the star is in the west, so a place at 45 degrees east shows a crescent about 45 degrees from the setting star. Near 0 east the planet is half lit and overhead. Never paint a full planet next to the star.

## Another system

Copy `library/exomoons/ember.json`. `python solar.py check NAME` computes year, day, light and sizes, and refuses a moon inside the Roche limit or beyond 0.49 Hill radii, where it would not stay. For plants like ours choose a planet distance with 0.7 to 1.1 times the light of Earth.

## What is modeled

- **Star.** A black body of `teff_k`, limb darkening, its true width. A star of 3400 K gives light like a lamp. The camera takes away a small part of that tint.
- **Air.** The same ray march as on Earth. A red star has little blue to scatter, so the sky is gray to sand colored, not deep blue.
- **Planet.** A flattened globe with bands across its spin axis, soft terminator and a thin forward scattering haze. Its night side looks like the sky in front of it, as with our Moon by day.
- **Night.** Below the horizon the star no longer lights the ground, but the planet does. Its light is summed over its lit disk, about 1.6% of full starlight for Ember. When the planet is full, the moon you stand on casts its shadow on the clouds, with the soft edge that the width of the star gives it. The sky is then still too bright for stars.
- **Eclipse.** The star passes behind the planet once a day, as seen from most places that see the planet. The light left over follows from the part of the star that shows, darker toward its edge. Sunlight that hydrogen and haze above the cloud tops scatter forward draws a thin arc along the rim, and lights the ground about as much as our full Moon. The arc ends a few degrees from the star, because farther along the rim the planet shades its own air. The cloud top pressure (0.5 bar) and the amount of haze are assumed. The bending of light in that air is left out.
- **Stars.** In the dark the sky shows the real stars around the Sun, as if this world were near.
- **Slopes and soil.** Gullies down to 5 m, crumbs and gravel follow the slope of the height data. They are modeled, not measured.
- **Plants.** Leaves are nearly black at every visible wavelength and show by the shine of their skin. Real spectra of plants at red stars are unknown. Black is one of several possibilities.

Missing: surf, light bent through the air of the planet, and moons with air of another chemistry.

## Sources

[Heller et al. 2014](https://arxiv.org/abs/1408.6164) (habitable moons). [Domingos et al. 2006](https://doi.org/10.1111/j.1365-2966.2006.11104.x) (stable orbits). [Kiang et al. 2007](https://arxiv.org/abs/astro-ph/0701391) (color of plants at other stars). Light and air: see [weather.md](weather.md).
