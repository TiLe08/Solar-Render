# Library

Reusable things that are not bodies of the solar system.

- `shots.json` holds tested commands with a name. `python solar.py shots` lists them, `python solar.py NAME` runs one.
- `models/` holds 3D models that stand on the terrain with correct shadows: `apollo-lm`, `curiosity`, `perseverance`, `ingenuity`, `mer` (Spirit and Opportunity), `insight` and `viking-lander`. Use `--model NAME`, `--model NAME,EAST,NORTH,HEADING` or a `models` list in a scene JSON. The Mars models are by NASA/JPL-Caltech.
- `python solar.py adopt FILE.glb NAME --length METERS` turns a downloaded model into an entry.
- `worlds/` holds planets around other stars. Use the system name plus the planet letter as the place, for example `python solar.py trappist-1-e --at 10 60 --utc 2027-05-01T00:00Z`.
- `worlds/` also holds four invented planets, marked `"invented": true`, that show the sky above the Milky Way, in its halo, in Andromeda and beside the Orion Nebula.
- `exomoons/` holds invented moons like Earth with their star and planet, and `exomoons/scenes/` pictures of them, see [guides/exomoons.md](../guides/exomoons.md).
- `clouds/` holds types of cloud, `clouds/grown/` shapes that a weather model grew, and `weather/` ready mixtures of them. Use `--weather NAME`, see [guides/weather.md](../guides/weather.md).
- `comets/`, `auroras/` and `plumes/` hold lights and eruptions for the sky, see [guides/spectacles.md](../guides/spectacles.md). `black-holes/` belongs to [black_holes/README.md](../black_holes/README.md).
- `gases/` holds gases that swallow colors, for the air of giant planets, see [guides/flights.md](../guides/flights.md).
- `nebulas/` holds glowing clouds with measured place, size and brightness. Aim at one with `--look orion`.
- [WANTED.md](WANTED.md) lists what would help most next.

`python solar.py check` validates everything. [CONTRIBUTING.md](../CONTRIBUTING.md) explains how to add an entry.
