# Solar Render for agents

You turn a request into a physically correct picture. The toolkit does the astronomy, the terrain and the rendering. Choose the shot and report the automatic checks and assumptions accurately. Run everything from the repository root on Linux with Python 3.12 or newer and g++.

## The short path

```sh
python3 solar.py setup                      # once, a minute or two 
python3 solar.py find comet landing         # words from the request, answers with ready commands
python3 solar.py bennu --online             # any body: place, time, light and camera are chosen for you
python3 solar.py zeel braid --final         # tested fictional scene, offline
```

That is enough for most requests. `python3 solar.py shots` lists tested pictures. Run one by its name, and add any option to change it, for example `python3 solar.py curiosity-gale --lens 90 2 40`.

1. **Find it.** `find` searches bodies, places, models, exoplanets, nebulas, studies, tested shots and guides. `list` shows all names, `places BODY` the named sites.
2. **Fix what the user fixed.** `--at`, `--utc` and `--look` keep the place, minute and target they asked for. Leave out the rest and it is chosen. Add `--plan` for numbers without a picture. If the target is below the horizon, the message names a time and place that work. Never move, resize or re-phase a sky object.
3. **Render once at the requested quality.** The default is preview. Go straight to `--final` for a known preset when a final is wanted. Skip setup if the environment already works. Use `--plan` alone when the user asks only for settings.
4. **Read the short result.** For a normal job, exit 0 and no REVIEW means the automatic checks passed. Deliver the image and the useful facts from its caption. Reuse a cached result. No routine image viewing, source reading, log reading or full test run is needed.
5. **Investigate exceptions only.** A REVIEW names an issue with a saved image. Check that specific issue, using [review](guides/review.md) when necessary. A diagnostic on stderr means the job failed. Inspect a frame when the request depends on a visual judgment the checks cannot make. Never claim to have viewed an image based on statistics alone.

`--online` lets the toolkit download the few kilobytes to megabytes a new place needs. They are cached, so a second render is offline. Identical requests return the finished result at once.

## Which option for which picture

| The user wants | Use |
|---|---|
| Turbulent gas with scattered light | `dust rift` or `dust shell --turn 20`. For optional video or the browser viewer see [expeditions](guides/expeditions.md) |
| Fictional Zeel with dark red grass | `zeel braid`, `zeel rush`, `zeel vent`, `zeel ice`, `zeel moor`, `zeel veil --shutter 8` |
| Compare ideal telescope optics on the same stars | `nursery --telescope jwst`, `hst` or `roman`, see [optics](guides/expeditions.md) |
| To stand on a moon, planet, asteroid or comet | `BODY --at LAT EAST` or `--at NAME`, `--utc TIME`, `--look BODY` |
| A close look at a planet from there | add `--view detail` |
| A landscape of present-day Earth, with its real weather | `earth --at LAT EAST --utc TIME`, see [guides/earth.md](guides/earth.md) |
| A beach with breaking waves | `beach-surf`, or `surf` in any Earth or exomoon scene, see [guides/earth.md](guides/earth.md) |
| Storms, lightning, rain, snow, fog, special clouds, rings around the Sun, the sky of Mars | `--weather NAME` or `weather` in a scene file, see [guides/weather.md](guides/weather.md) |
| To know when and where a target is well placed | `scout BODY --look TARGET --utc START --days 30 --online` |
| A lander or rover in the scene | `--model NAME` stands it in front of the camera. `--model NAME,EAST,NORTH,HEADING` puts it where you say |
| Hypothetical corundum rain, silicate clouds, Saturn’s rings or an invented bipolar nebula | `ruby-storm`, `ruby-and-sapphire`, `glass-current`, `ring-break` or `indigo-hourglass`. Keep the assumptions in the caption. |
| Mineral clouds of a hot Jupiter as science supports them, without gem colors | `corundum-haze`, see [guides/mist.md](guides/mist.md) |
| Mountains on an invented world, more or fewer stones, sand ripples | `--save job.json`, then change `surface` as [guides/ground-scenes.md](guides/ground-scenes.md) lists |
| Another direction or lens | `--lens AZIMUTH ELEVATION FIELD` |
| To fly among the clouds of Jupiter, Saturn, Uranus, Neptune or a hot Jupiter | `jupiter --altitude KM`, also `--at`, `--utc`, `--lens`, `--weather`, and `--real-light` for the true brightness, see [guides/flights.md](guides/flights.md) |
| Clouds of a certain look, several layers, invented weather | the table "From a look to numbers" in [guides/weather.md](guides/weather.md) |
| Stars and the Milky Way | A time when Sun and planet are down, then `--lens`, or `--look milky-way`. In sunlight the sky stays black, as in real photos |
| A long exposure, star trails | `--shutter SECONDS`, with `--track` for sharp stars. `--fstop` and `--iso` fix the brightness, otherwise it is automatic |
| A planet around another star | `toi-700-d`, with `--at`, `--utc` and `--look` as above. The star stands above longitude 0 |
| An Earth-like moon of a giant planet, alien plants | `ember-sunset`, then edit a copy of its scene, see [guides/exomoons.md](guides/exomoons.md) |
| A sky far from the Sun | `trappist-1-e --look milky-way`. Also `above-the-disk-b`, `galactic-halo-b`, `andromeda-disk-b`, `orion-neighbor-b`, which are invented planets. Say so |
| A whole galaxy from any side | `galaxy m51 --tilt 60 --turn 30`, about 20 seconds. `galaxy` alone lists the names, see [galaxies/README.md](galaxies/README.md) |
| A body seen from a spacecraft or a planet's center | `flyby --file job.json`, see [observations/README.md](observations/README.md) |
| An asteroid and its moons from space | `hover kleopatra --beside cleoselene`, `psyche-portrait`, also `--utc`, `--tilt`, `--turn`, `--roll`, `--zoom`, `--what-if bare-metal` or `metal-compounds` for a labeled speculative look, `--stretch 3` for stronger colors, or low above a place with `--at`, `--altitude` and `--lens`, see [guides/asteroids.md](guides/asteroids.md) |
| A comet with its tails | `earth --look hale-bopp --utc TIME`, `find comet` lists them, see [guides/spectacles.md](guides/spectacles.md) |
| Aurora | `earth --at LAT EAST --utc TIME --aurora curtains`, on a dark night, same guide. Jupiter and Saturn: `jupiter-aurora`, `jupiter-aurora-ultraviolet`, `saturn-aurora`, tested shots |
| A volcano of Io, the jets of Enceladus | `io --plume prometheus`, from space with `flyby`, same guide |
| Zodiacal light | It is in every dark sky near the Sun. `false-dusk` is a tested shot |
| A black hole, with jets if you like | `blackhole m87`, `blackhole m87-jet`, `blackhole quasar`, also `--tilt`, `--turn`, `--zoom`. `blackhole` alone lists them, see [black_holes/README.md](black_holes/README.md) |
| Lava, ancient Earth, a fall into a black hole, a galaxy cluster | a study from `list` |
| A 3D model of their own | `adopt FILE.glb NAME --length METERS`, see [CONTRIBUTING.md](CONTRIBUTING.md) |
| Something else | extend the toolkit, see below |

## Save effort

- Do not read the source to use the toolkit. This page, `find`, `--plan` and the error messages are enough for most pictures.
- For an unfamiliar composition, try one preview before committing to a large batch. Use the same working directory to benefit from the cache.
- Use the scout instead of rendering many dates.
- Keep logs on disk and use `--json` only for machine input.

## Where things are

`bodies/` holds one folder per world ([index](bodies/README.md)). `library/` holds models, clouds, weather, comets, auroras, plumes, black holes, exoplanets, exomoons, nebulas and the tested shots. `observations/` gets real data and documents how to adopt more. `engine/` renders. `galaxies/` holds whole galaxies built from telescope images, and lensing by clusters. `black_holes/` renders black holes from any side. `guides/` explains scenes, Earth landscapes, weather, science and review. `gallery/` is an archive, not an input.

## When something is missing

If the terrain, model or physics you need does not exist, say so, then build the smallest reusable piece and put it where [CONTRIBUTING.md](CONTRIBUTING.md) says. Do not work around a gap in a single picture. Improve the shared part, test it, and check that the presets did not change by accident. Offer the user to send it back as a pull request, or file a request.

Never invent observations. Never present synthetic relief as measured. Keep private prompts, keys and personal files out of Git and out of shared metadata.
