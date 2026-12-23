# Black holes

## A picture from any side

```sh
python3 solar.py blackhole                              # names
python3 solar.py blackhole m87                          # as it lies in the sky of Earth
python3 solar.py blackhole amber-giant --tilt 60 --turn 90 --final
python3 solar.py blackhole gaia-bh1 --turn 180 --zoom 2
```

`--tilt` 0 looks down on the axis, 90 at the edge of the disk. `--turn` walks around, `--zoom` comes closer, `--stops` changes the exposure. A preview takes 5 to 30 seconds, a final about two to five minutes. The JSON beside the picture lists sizes, sources and assumptions. Deliver them with the picture.

| Kind | What you see | Examples |
|---|---|---|
| `bare` | No gas. Real stars and the Milky Way of that place, bent around the shadow | `gaia-bh1` |
| `disk` | A thin, opaque disk in visible light | `cygnus-x1`, `amber-giant` (invented), `quasar` with jets |
| `radio gas` | Thin, transparent gas as the Event Horizon Telescope sees it, in false color | `m87`, `sgr-a`, `m87-jet` with the foot of the jet |

## What is computed

- Each ray follows the exact equations of light around a rotating black hole (Kerr metric). The shadow of a hole without spin comes out 10.39 gravitational radii wide, as theory demands. M87* gets the 40 microarcseconds that were measured.
- The disk is as hot as Page and Thorne 1974 compute for its mass, spin and inflow. Its glow is a black body, shifted by motion and gravity. The side that turns toward you is brighter. That is real, not an error.
- A star behind the hole appears at least twice, and brighter where the hole magnifies it.
- Eddies in the gas are invented. They wind up as the inner gas runs ahead of the outer gas.
- Jets widen with a power of the distance, as measured in M87, and shine mostly at their edges. The one that comes toward you is brighter, because it moves at more than half the speed of light. Their knots, spirals and total brightness are invented.
- A disk outshines all stars by far, so its pictures have a black sky.

## Add one

`python3 solar.py new blackhole NAME`, fill in the file in `library/black-holes`, then `python3 solar.py check NAME`. Give a disk either `share_of_limit`, the inflow as a share of the Eddington limit, or `hottest_kelvin`. Lengths are in gravitational radii, 1.48 km for each solar mass. `jet` adds two streams to a hole with gas: `width` at 10 radii, `flare`, `length`, `brightness` (1 is about as bright as a good part of the disk), `slope`, `speed` as a share of light, `edge`, `spiral` and `color`. `behind` names the galactic longitude and latitude behind the hole.

## Special studies

- [last_sky](last_sky/README.md): the view while falling in, with a movie.
- [lensing](lensing/README.md): a giant star behind a compact lens.
