# Library

Reusable things that are not bodies of the solar system.

- `models/` holds 3D models that stand on the terrain with correct shadows. Use `--model NAME,EAST,NORTH,HEADING` or a `models` list in a scene JSON.
- `worlds/` holds planets around other stars. Use the system name plus the planet letter as the place, for example `python solar.py trappist-1-e --at 10 60 --utc 2027-05-01T00:00Z`.
- `worlds/` also holds four invented planets, marked `"invented": true`, that show the sky above the Milky Way, in its halo, in Andromeda and beside the Orion Nebula.
- `clouds/` holds types of cloud and `weather/` ready mixtures of them. Use `--weather NAME`, see [guides/weather.md](../guides/weather.md).
- `nebulas/` holds glowing clouds with measured place, size and brightness. Aim at one with `--look orion`.
- [WANTED.md](WANTED.md) lists what would help most next.

`python solar.py check` validates everything. [CONTRIBUTING.md](../CONTRIBUTING.md) explains how to add an entry.
