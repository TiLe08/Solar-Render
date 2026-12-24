# Bodies

One folder per world. `body.json` is everything the toolkit knows about it. Stand on any body that has a ground, and look at any other.

```sh
python solar.py phobos --at stickney --look mars --online
python solar.py places mars
```

| Folder | ID | In the sky | Terrain | Named places | Also here |
|---|---|---|---|---|---|
| `sun` | 10 | uniform color | no surface |  | arcade.hpp |
| `mercury` | 199 | mission map | measured, 665 m | caloris rembrandt |  |
| `venus` | 299 | uniform color | measured, 4.6 km, lava slabs synthetic | maxwell venera13 |  |
| `moon` | 301 | mission map | measured, 1.5 m, 5 m, 10 m, 118 m | apollo11 apollo12 apollo14 apollo15 apollo16 apollo17 shackleton-rim tycho copernicus | lunar.py, scenes |
| `earth` | 399 | mission map | measured, see [guides/earth.md](../guides/earth.md) | see `places earth` | devonian, hadean, zanclean |
| `phobos` | 401 | mission map | shape model | stickney |  |
| `deimos` | 402 | mission map | shape model |  |  |
| `mars` | 499 | mission map | measured, 1 m, 20 m, 200 m | olympus-mons gale jezero viking1 hellas valles-marineris pathfinder insight | scenes |
| `io` | 501 | mission map | synthetic | loki pele pillan | dis_mons, pillan, scenes |
| `europa` | 502 | mission map | measured at five places, 180 m to 3 km, elsewhere synthetic | conamara pwyll yelland-ridges rhadamanthys cilix agenor | scenes |
| `ganymede` | 503 | mission map | synthetic |  |  |
| `callisto` | 504 | mission map | synthetic | valhalla |  |
| `jupiter` | 599 | mission map | no surface |  |  |
| `mimas` | 601 | mission map | synthetic | herschel |  |
| `enceladus` | 602 | mission map | measured, 200 m |  | jets.hpp, polar.hpp, scenes |
| `tethys` | 603 | mission map | synthetic | odysseus |  |
| `dione` | 604 | mission map | synthetic |  |  |
| `rhea` | 605 | mission map | synthetic |  |  |
| `titan` | 606 | uniform color | synthetic | huygens belet ligeia-shore | occultation.hpp |
| `iapetus` | 608 | mission map | synthetic | ridge |  |
| `saturn` | 699 | mission map | no surface |  |  |
| `ariel` | 701 | uniform color | synthetic |  |  |
| `umbriel` | 702 | uniform color | synthetic |  |  |
| `titania` | 703 | uniform color | synthetic |  |  |
| `oberon` | 704 | uniform color | synthetic |  |  |
| `miranda` | 705 | uniform color | synthetic | verona-rupes |  |
| `uranus` | 799 | uniform color | no surface |  |  |
| `triton` | 801 | mission map | synthetic | hili mahilani | scenes |
| `neptune` | 899 | uniform color | no surface |  | scenes |
| `charon` | 901 | mission map | measured, 300 m |  |  |
| `pluto` | 999 | mission map | measured, 300 m | sputnik tenzing-montes | scenes |

Asteroids, dwarf planets and a comet. Their orbits are small tables in `data/orbits`, made from JPL Horizons. Down is where the real gravity of the shape and its spin point, so a cliff on 67P stands as it does there.

| Folder | ID | In the sky | Terrain | Named places | Also here |
|---|---|---|---|---|---|
| `ceres` | 2000001 | mission map | measured | occator ahuna-mons |  |
| `vesta` | 2000004 | mission map | measured | marcia rheasilvia |  |
| `eros` | 2000433 | uniform color | shape model | near-landing |  |
| `churyumov-gerasimenko` | 1000012 | uniform color | shape model | agilkia |  |
| `ryugu` | 2162173 | uniform color | shape model | first-touchdown |  |
| `didymos` | 920065803 | uniform color | shape model |  |  |
| `bennu` | 2101955 | mission map | shape model | nightingale |  |
| `itokawa` | 2025143 | uniform color | shape model | muses-sea |  |
| `apophis` | 2099942 | uniform color | shape model |  |  |
| `dimorphos` | 120065803 | uniform color | shape model | dart-impact |  |
| `kleopatra` | 2000216 | uniform color | shape model from Earth, small relief invented |  |  |
| `alexhelios` | 120000216 | uniform color | invented |  |  |
| `cleoselene` | 220000216 | uniform color | invented |  |  |
| `hektor` | 2000624 | uniform color | shape model from Earth, small relief invented |  |  |
| `skamandrios` | 120000624 | uniform color | invented |  |  |

Synthetic terrain means that no global elevation product was found in the public archives. The relief is then plausible, not real, and the evidence file says so. Elevation of Pluto and Charon covers only the side New Horizons saw.

Subfolders hold special physics for one place or age, such as lava at Pillan or Earth before life. `scenes/` holds ready scene files. To add a body, a map or a place, see [CONTRIBUTING.md](../CONTRIBUTING.md).
