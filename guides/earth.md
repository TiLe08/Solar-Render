# Landscapes of present-day Earth

Stand anywhere between 80 south and 84 north, at any hour since 1940 that the weather archive holds. The terrain, the color of the ground, the position of trees, the weather and the sky are measured. The renderer adds what the data can not resolve, and says so.

```sh
python solar.py scout earth --at 45.98 7.78 --online                       # free views nearby, with the best direction
python solar.py earth --at 45.98 7.78 --utc 2024-08-10T05:30Z --plan --online   # numbers and warnings, no picture
python solar.py earth --at 45.98 7.78 --utc 2024-08-10T05:30Z --online          # preview
python solar.py earth --at eibsee --utc 2024-09-20T08:00Z --lens 165 9 60 --final
python solar.py surface --file bodies/earth/scenes/vermont-autumn.json
```

A new place downloads up to about 100 MB and takes one to two minutes. After that it is cached, and other lenses, hours and weather at the same spot need almost nothing. A preview takes 5 to 30 seconds on four cores, a final 2 to 8 minutes, longest with big storms.

## Choose the shot

1. **Pick the spot first.** A few meters decide whether a slope hides the mountain. `scout earth` tries spots within 900 m. Move the camera, never the terrain.
2. **Without `--lens` or `--look`** the camera faces the most open or most mountainous direction away from the glare. `--look sun` and `--look moon` frame a sunset or a moonrise. Refraction is included, so the Sun sets when it really does.
3. **Keep the real weather** if the user named a date. If a cloud bank spoils an undated picture, try another day with `--plan`: the summary lists low, middle and high cloud, wind and temperature. `"weather": "clear"` or a changed value is allowed when you say so.
4. **Night:** choose the Sun more than 18 degrees down. The Milky Way needs the Moon down too. `--look milky-way` aims at its bright middle.

## Scene file

`--save job.json` writes one. Only the first four keys are required.

| Key | Meaning |
|---|---|
| `landscape`, `lat`, `east`, `utc` | `"earth"`, WGS84 degrees, `2024-08-10T05:30Z` |
| `camera` | `az`, `el`, `hfov` in degrees, azimuth clockwise from north |
| `compose` | instead of a camera: `{"target": 10}` for the Sun, `301` for the Moon, `"milky-way"` for the middle of the Galaxy, `"view": "detail"` to fill the frame |
| `weather` | `"real"`, `"clear"`, a preset such as `"thunderstorm"`, or changes such as `{"cloud_low": 0.4, "wind_m_s": 8}`. Own clouds, fog, rain and snow: [weather.md](weather.md) |
| `color` | `"season"` uses satellite passes near the date, `"year"` a cloud-free yearly mean |
| `models` | library models, as in [ground-scenes.md](ground-scenes.md) |
| `eye` | camera height in m, 1.6 if absent |
| `aod` | haze, optical depth at 550 nm. 0.05 is crisp, 0.4 is thick |
| `winter`, `snow_load` | snow on the ground, and how much of it lies on the trees, from 0 to 1. Both are chosen from date, snow depth, temperature and wind |
| `snowfall`, `leafless`, `needle`, `tree_height` | fresh snow, bare branches and share of conifers from 0 to 1, height in m |
| `grass`, `grass_height`, `stones`, `roughness`, `clearing` | amount and size of the modeled detail, and the free radius around the camera |
| `massive` | 1 for thick sandstone or granite that breaks along tall upright joints, 0 for thin-bedded rock. If absent, 1 in bare dry land and 0.35 elsewhere |
| `rills`, `crumble`, `shade` | gullies that water cut into slopes (0 to 2, off if absent), extra roughness of loose soil (0 to 4, off if absent), and how far the camera opens the shadows (0 to 0.8) |
| `surf` | breaking waves at the shore, off if absent: `{"height_m": 1.4}`. Also `period_s` (9), `time_s` to pick another moment and `sand`, the color of dry sand as red, green, blue. See below |
| `scrub`, `stone_share` | low shrubs on dry ground (0 to 2, from the leaf area in the weather record if absent) and share of the ground under stones (0 to 0.5) |
| `stops`, `seed`, `width`, `height`, `spp`, `linear` | exposure, variation, size, samples, float output |

## Shores

`"surf": {"height_m": 1.4}` lets swell of that height reach the shore. Waves slow down, steepen and break where they are too tall for the depth. They leave foam that tears into laces and run up the beach over wet sand. `python solar.py beach-surf --online` is a tested shot.

- The shore line comes from the height data. The sea floor is a smooth profile (Dean 1977), the beach near the water is replaced by a gentle slope of sand, and all waves are invented.
- Where cliffs stand in the sea there is no beach, only foam at their foot.
- The best view is along the beach from 2 to 10 m above the water. Try `time_s` from 0 to 30 until a breaker stands well.
- One moment is frozen. Long exposures do not blur the water, and waves do not throw a hollow lip or spray.
- Sea means ground below 0.35 m that is wider than 200 m. Lakes above sea level get no surf.

## Measured

| What | Source | Detail |
|---|---|---|
| Height | USGS 3DEP in the United States, elsewhere Copernicus GLO-30, far away Mapzen terrain tiles | 10 m, 30 m, 1 km |
| Ground color | Sentinel-2 surface reflectance within 40 days of the date. Before 2018 the same season of 2021 | 10 m |
| Land cover | ESA WorldCover 2021 | 10 m |
| Trees | Meta and WRI canopy height. Each crown within 1 km stands where it was seen | 1 m |
| Clouds, wind, temperature, humidity, air pressure, ozone, snow depth | ERA5 | hourly, 28 km |
| Sun and Moon | JPL Horizons, or SPICE kernels offline | 0.003 degrees |
| Stars, Milky Way | Gaia DR3, Hipparcos, Tycho-2 | see [observations](../observations/README.md) |

The 30 m heights come from radar and include part of a forest canopy. The mean tree height is taken off where the tree map reaches.

Slopes that lay in mountain shadow during a satellite pass have no usable color. They take the yearly mean, and if that is dark too, the color of the lit land around them.

## Modeled

- **Rock, soil and relief finer than the height data.** Steep rock is carved in three dimensions: ledges, overhangs, open joints, alcoves, and fallen blocks at the foot. Their sizes are plausible, but they are not the real ones, and the rock type is unknown to the renderer.
- **Clouds.** Amount, base and water come from the record. Thickness, type and the shape and place of each cloud are invented. The type follows from height, amount and the energy of the air: cumulus, storm, a sheet of cells or a veil of ice. `seed` moves the clouds.
- **Plants.** Crown shape, species, grass and shrubs. Conifer share follows the vegetation type of ERA5, latitude and altitude.
- **Haze.** Clean background air that swells with humidity, desert dust over desert. Smoke, smog and Saharan outbreaks are not known. Set `aod`.
- **Waves.** Slopes from wind speed after Cox and Munk (1954). No surf, swell or tide.
- **Snow.** From the satellite color if a pass was usable, otherwise from ERA5 snow depth. Places that clouds hid in winter take the share of snow that their neighbors with the same forest and slope show. Drifts, wind ripples and hollows around trees are invented. How much snow lies on the trees is a guess from temperature and wind.

## Physics

- Rays run through a spherical atmosphere with Rayleigh scattering, aerosol and ozone at twelve wavelengths, with repeated scattering in the manner of Bruneton and Neyret (2008) and Hillaire (2020). Blue twilight comes from ozone, red sunsets from the long path.
- Refraction raises and flattens the low Sun and Moon (Saemundsson 1986) for the pressure and temperature of the hour. Ground curvature uses the usual factor 0.87.
- Leaves reflect and transmit. Water reflects by Fresnel with wind roughness. Light under clouds follows a two-stream estimate.
- The Moon lights the ground with its real phase. With neither Sun nor Moon, stars and airglow remain.
- Exposure is automatic. White balance takes away part of a strong tint of the light, as cameras and eyes do. Large bright areas are held back by up to about a stop. Use `--linear` for light without any of this.

## Not there yet

Star trails and fixed camera settings. Houses, roads, bridges and city light. Total solar eclipses (refused). Surf. Palms, cacti and crops as own shapes. Arches, because height data hold one height per spot. The scene notes name whatever applies to yours. Contributions: [WANTED.md](../library/WANTED.md).

## Review

Use [review.md](review.md), and check in addition:

- Does the skyline match a photograph or a map of the place? Height data blunt sharp summits.
- Is the season right? Look at `color.passes` in image.json for the dates of the satellite scenes used.
- Do cloud shadows, sky and ground brightness fit together? Under full cloud there are no hard shadows.
- Put the picture beside real photographs of the same place, and judge the whole before the parts: distance, light, haze, how crowded the ground is. For a butte, stand 2 to 5 km away so that its slope of debris is in the frame.
- Is something famous missing because the toolkit has no buildings? Say so.

## Sources

Copernicus DEM (ESA, Airbus). USGS 3DEP. ESA WorldCover 2021 v200, CC BY 4.0. Contains modified Copernicus Sentinel data. Tolan et al. 2024, *Remote Sensing of Environment* 300, 113888 (canopy height, CC BY 4.0). Hersbach et al. 2020, *Q. J. R. Meteorol. Soc.* 146, 1999 (ERA5). Bruneton and Neyret 2008, *Computer Graphics Forum* 27, 1079. Hillaire 2020, *Computer Graphics Forum* 39, 13. Cox and Munk 1954, *J. Opt. Soc. Am.* 44, 838. image.json lists the exact files of each picture. Keep the credits with the picture.
