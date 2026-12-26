# Add something to the toolkit

Solar Render grows by small, checked additions. Each kind has one place, one template and one command that checks it. An agent can do all of it from this page.

Not building it yourself? [Open a request](https://github.com/TiLe08/Solar-Render/issues/new?template=addition.yml) and describe the picture you want to be able to make. Open ideas are in [library/WANTED.md](library/WANTED.md).

## Where things go

| You have | Put it in | Start with | Done when |
|---|---|---|---|
| A 3D model, such as a lander or rover | `library/models/NAME/` | `python solar.py adopt FILE.glb NAME --length METERS`, or `new model NAME` for one you write | It stands on the ground in a render |
| A planetary system from a paper | `library/worlds/NAME.json` | `python solar.py new world NAME` | Its star and siblings appear in a render |
| Shapes of heaped clouds and storms | `library/clouds/grown/NAME.cloud` | `python -m engine.grown grow ...`, then `pack` | They look right near and far, at most 2 MB each, see [guides/weather.md](guides/weather.md) |
| An invented moon with air and plants | `library/exomoons/NAME.json` | copy `ember.json` | `python solar.py check NAME` finds a stable orbit, see [guides/exomoons.md](guides/exomoons.md) |
| A plant of another world | `engine/earth/flora.hpp`, `PLANTS` in `engine/landscape.py` | copy a neighbor | It stands in a scene through `plants` and shows no flat facets at full size |
| A type of cloud | `library/clouds/NAME.json` | `python solar.py new cloud NAME` | `--weather` with it looks right near and far, see [guides/weather.md](guides/weather.md) |
| Ready weather | `library/weather/NAME.json` | `python solar.py new weather NAME` | `--weather NAME` renders |
| A gas that colors the air | `library/gases/NAME.json` | copy `methane.json` | The sky or the clouds below it take the color seen from space |
| A planet to fly in | `air` with `deepest_bar` and `weather` in `body.json`, or `flight` in `library/worlds/NAME.json` | [guides/flights.md](guides/flights.md) | `python solar.py NAME` shows clouds, not even gray |
| The air of a world | `air` in its `body.json` | [guides/weather.md](guides/weather.md) | Its sky has the color seen by a lander |
| A nebula | `library/nebulas/NAME.json` | `python solar.py new nebula NAME` | A planet near it shows its shape, and the checker finds its published magnitude |
| A galaxy | `galaxies/NAME/galaxy.json` | `python solar.py new galaxy NAME` | `check` compares its light with published photometry. Look at it from above, tilted and edge-on |
| A comet with a tail | `library/comets/NAME.json` | `python -m observations.comets NAME "C/2020 F3" 2020-07-06` | It looks like photographs of that week, see [guides/spectacles.md](guides/spectacles.md) |
| A kind of aurora, a plume | `library/auroras/`, `library/plumes/` | `python solar.py new aurora NAME`, `new plume NAME` | It looks like photographs of the real thing |
| A black hole | `library/black-holes/NAME.json` | `python solar.py new blackhole NAME` | `python solar.py blackhole NAME` shows it, see [black_holes/README.md](black_holes/README.md) |
| A body the toolkit lacks | `bodies/NAME/body.json` | `python solar.py new body NAME` | It works as a place and as a sky object |
| An asteroid or comet | `bodies/NAME/body.json` | `python solar.py new asteroid NAME` | Same, and its orbit agrees with JPL Horizons |
| A picture others should be able to repeat | `library/shots.json` | copy a line | `python solar.py NAME` renders it |
| A better map or elevation product | the `disk.map` or `elevation` entry of an existing `body.json` | [observations/README.md](observations/README.md) | The new source shows up in the evidence JSON |
| A named landing site or landmark | `places` in `body.json` | latitude and east longitude | `--at NAME` finds it |
| An era, such as the Cretaceous | `bodies/earth/ERA/` | copy the layout of `bodies/earth/devonian/` | The study runs from `python solar.py ERA` |
| Another study of black holes or galaxies | `black_holes/` or `galaxies/` | copy a neighbor | Same |
| A renderer feature | `engine/` | a failing test | Old presets stay the same, or the pull request shows what changed |

Do not create a folder for a single picture. A finished picture is a scene JSON in `bodies/NAME/scenes/`, and everything reusable about it belongs in the places above.

## Steps

1. Search the table and `python solar.py list` first. Extend an entry before adding a second one.
2. Run the `new` command. Fill in every TODO. Sources need an address, a credit and a license that allows redistribution. If the license is unclear, link to the source and do not copy the file.
3. Run `python solar.py check NAME`. It tests units, size, ground contact, colors, license fields and, for a planetary system, Kepler's third law.
4. Run `python -m engine.bundle --sync` so that the file inventory knows the new files.
5. Render it and open the picture. Use [guides/review.md](guides/review.md).
6. Run `python -m unittest discover -s tests`. Add a test when you add code.
7. Open a pull request. State what is measured and what is assumed.

## Models

`adopt` reads binary glTF (.glb), STL and OBJ. It keeps smooth surfaces and pictures, puts the feet on the ground and scales the longest side to `--length`. Take that number from the mission page, not from the file. `--turn` rotates the model until its front points to +y. NASA offers many as .glb, some packed with Draco, which needs `python -m pip install DracoPy`. Read who made the model and under which terms before you add it.

To write a model by hand, use a Wavefront OBJ file in meters with its origin on the ground, at the center of the footprint, and +y as the front. Set `up` to `y` if the file uses that convention, and `scale` if it is not in meters. Colors are linear RGB per material in `model.json`, with an optional `image` beside it. `size_m` is the real width, depth and height from your source. The check compares it with the mesh, which catches wrong units at once. Keep it under 400,000 triangles and 20 MB. A generated model, like [apollo-lm](library/models/apollo-lm/build.py), should ship its script.

```sh
python solar.py moon --at apollo17 --utc 1972-12-11T21:00Z --lens 300 4 45 --model apollo-lm,-16,11,150 --online
```

The numbers after the name are meters east, meters north, and the heading in degrees.

## Nebulas and galaxies

A real galaxy is built from telescope images with one command. [galaxies/README.md](galaxies/README.md) says how.

Nebulas are models with measured totals. State position, distance, size and brightness from one source, and list the random structure under `assumptions`. A nebula takes `shell` (0 to 1, a hollow ball), `filaments`, `oxygen` (blue-green middle) and `dust`.

## Worlds around other stars

`place` puts the system into the Galaxy, so that its night sky is right. Use `ra`, `dec`, `distance_pc` for a real star. An invented planet needs `"invented": true` and may use `galactic_kpc`, or `galaxy` with `radius_kpc`, `angle_deg`, `height_kpc`, or `near` a nebula with `away_pc`.

Copy star radius and temperature, planet radii, periods, distances and epochs from one published fit. Do not mix papers. List under `assumptions` everything nobody has measured, which always includes the ground. The first example is [trappist-1](library/worlds/trappist-1.json).

## Bodies

The numeric ID is the JPL one. `disk.color` is the mean linear albedo color seen from space. `ground` holds defaults for a camera on the surface. `surface` changes how the ground between measured heights looks, see [ground-scenes.md](guides/ground-scenes.md). An irregular body uses `shape` with a SPICE DSK plate model, a round one uses `elevation`. After adding a map, run `python -m observations.atlas NAME`, which ships a reduced copy so that others can render without a download. Positions come from the kernels in `observations/ephemeris.py`. A small body outside those brings an `orbit` and a `spin`:

- `orbit.horizons` is the Horizons name, such as `DES=2101955;`. `from`, `to` and `step_days` set the table, `close` adds a dense part for a near pass. `python -m observations.orbits NAME` fetches it once and ships about 100 KB. A moon of an asteroid uses `around` instead, with `distance_km` for a circle over the equator, or `elements` for a measured orbit, as in [skamandrios](bodies/skamandrios/body.json). `known` gives the first and last day on which the place on that orbit can be trusted. Outside them every caption says so.
- `spin` is the pole in degrees (J2000) and `meridian`, the angle at J2000 and the turn in degrees per day, both from the same source as the shape.
- `shape.gm_km3s2` is the gravity parameter. The toolkit computes which way is down from it.
- `shape.blocks` strews boulders over the body when it hangs in the sky of a neighbor: `per_km2` blocks larger than `size_m`, the `slope` of the counts, the `largest_m` one and the paper as `credit`. Shape models leave them out, and without them a rubble pile looks like polished stone.
- `shape.file` names a small mesh in `data/shapes` with `v` (corners in km) and `t` (triangles), for models that are not SPICE files, such as those of DAMIT. The surface must be closed. `shape.invented` makes a whole shape for a moon that nobody has resolved.
- `shape.relief` adds invented craters and rough ground to a coarse model: `craters` 0 to 1, `largest_km`, `rough` 0 to 3, `seed` and `history` (true for new bodies: craters laid down by age). Set `largest_km` no larger than what the model resolves, so that nothing measured is covered. See [guides/asteroids.md](guides/asteroids.md).
- `assumptions` is a list of sentences for the caption: what nobody has measured.
- `visit` is a date when somebody was there. Searches without `--utc` start then.
- `ground.boulders` from 0 to 4 adds rocks of 3 to 30 m, for rubble piles.

## Rules that keep the toolkit trustworthy

- Never move, resize or re-phase a sky object to improve a composition. Move the camera, the site or the time.
- Never present invented detail as data. Say it in the `note`, `accuracy` or `assumptions` field.
- Never commit private prompts, keys, personal photos or files you may not redistribute.
- Prefer original archives over copies, and small derived files over raw ones.
