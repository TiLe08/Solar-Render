# Comets, aurora, plumes and zodiacal light

All of them stand in the landscape at the right place in the sky, behind hills and in front of or behind clouds. None needs a setting beyond its name.

## Comets

```sh
python3 solar.py earth --at 36.98 -110.10 --utc 1997-04-06T03:10Z --look hale-bopp --weather clear --online
python3 solar.py mars --utc 2014-10-19T18:20Z --look siding-spring --online
```

- `python3 solar.py find comet` lists them. The orbit comes from JPL, so the comet is where it was. A comet brighter than magnitude 3.5 is in every night sky of its weeks without being asked for.
- Choose a minute with the Sun 8 to 15 degrees below the horizon and the comet still up. `--plan` prints both.
- The dust tail is made of grains released day by day and pushed by sunlight (Finson and Probstein 1968), so it bends and spreads by itself. The gas tail points away from the Sun. Comet McNaught gets its stripes from grains that break apart.
- Brightness follows a simple law whose two numbers were chosen by hand from reports.
- Add one: `python3 -m observations.comets NAME "C/2020 F3" 2020-07-06` fetches the orbit and writes the file. Then set brightness and tails by comparing with photographs.

## Aurora

```sh
python3 solar.py earth --at 69.698 18.62 --utc 2025-03-22T22:00Z --aurora curtains --lens 248 30 80 --weather clear --online
python3 solar.py earth --at 36.98 -110.10 --utc 2024-05-11T06:00Z --aurora great-storm --weather clear --online
```

- Kinds: `quiet-arc`, `curtains`, `substorm`, `great-storm`. `--aurora curtains,6` moves the oval to where it stands at Kp 6. Without `--lens` the camera looks where the most light is.
- At Kp 3 stay near 65 to 70 degrees of magnetic latitude. If the aurora stays below the horizon, the output says so. The Sun must be more than 8 degrees down.
- The curtains follow the magnetic field and the lower edge lies where electrons of that energy stop. Green is oxygen near 110 km, red is oxygen above 200 km, the pink edge is nitrogen.
- The kind is chosen. It is never a record of that night. Say so.
- A kind is a file in `library/auroras`. A sheet has `mlat` (degrees poleward of the edge of the oval), `flux` in mW/m2, `energy_kev`, `width_km`, `folds`, `rays`, `soft` (red tops) and `glow`.

## Plumes

```sh
python3 solar.py io --plume prometheus --online                      # from the ground
python3 solar.py flyby --file bodies/io/scenes/tvashtar.json --online          # from space
python3 solar.py flyby --file bodies/enceladus/scenes/jets-from-space.json --online
```

- Grains fly on ballistic paths in the real gravity of the moon. That alone gives the umbrella of Io and the tall sheets of Enceladus.
- Plumes are thin. They show best against a black sky with the Sun behind them, or an hour after sunset, when only the plume is still in sunlight.
- Files are in `library/plumes`: vents, speed, spread, angle and thickness.

## Zodiacal light

It is in every night sky near the Sun, from a dust cloud in the shape measured by the COBE satellite, with the brightness of Leinert et al. 1998 (within about 25 percent beyond 30 degrees from the Sun). To show it, look to the west 90 minutes after sunset in spring or to the east before sunrise in autumn, with no Moon, for example `--lens 270 20 80`.
