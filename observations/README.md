# Observation data

How the toolkit gets real measurements, and how to add more. Nothing here needs an account or a key.

| Module | What it does |
|---|---|
| `atlas.py` | Reads `bodies/*/body.json`. Gives the disk map, the terrain around a site and named places |
| `sky.py` | Where the Sun and other bodies stand. Uses JPL Horizons, and falls back to `ephemeris.py` |
| `ephemeris.py` | The same answer computed from public SPICE kernels, 1900 to 2099, for the Sun, the planets, Pluto and their larger moons |
| `orbits.py` | Small bodies: fetches a compact orbit table from JPL Horizons once, and reads it offline |
| `scout.py` | Finds when and where a target is well placed. Costs milliseconds, so use it before rendering |
| `earth.py` | Present-day Earth around one spot: height, ground color, land cover and single trees, from open archives |
| `satellite.py` | Sentinel-2 passes near a date with a cloud mask, for the color of the season |
| `weather.py` | ERA5 weather of any hour since 1940 at one point. Reads only the needed 100 kB blocks |
| `raster.py` | Reads small windows of huge GeoTIFF mosaics by HTTP range. `Field` samples one at any latitude and longitude |
| `shape.py` | Reads plate models of irregular bodies from SPICE DSK files, and computes their surface gravity |
| `remote.py` | Byte-range reader with a cache on disk in `.build/remote`. Records the address, revision and a digest of what was read |
| `clouds.py` | Real clouds for Earth seen from space, from weather satellites. Four days ship, one for each season. With `--online` any day since September 2021 is built on demand |
| `galaxy.py` | Skies from any place in or outside the Galaxy, nebulas |
| `worlds.py` | Skies of planets around other stars, from published orbits |
| `maps.py` | Imports your own already projected raster as a local pack |
| `terrain.py`, `prepare.py` | Older strip downloads for Moon and Mars packs |

## Add an elevation product or a map

Find a global, equirectangular or polar stereographic GeoTIFF on a server that supports byte ranges. The USGS archives are the best start: `https://asc-pds-services.s3.us-west-2.amazonaws.com/mosaic/` and `wms_basemaps/`, `https://asc-astropedia.s3.us-west-2.amazonaws.com/`, and kernels and shape models under `https://asc-isisdata.s3.us-west-2.amazonaws.com/usgs_data/`. Append `?list-type=2&prefix=mosaic/Mars` to the server root to list files.

Then add an entry to the body, finest product first:

```json
"elevation": [
 {"url": "https://.../site_1m.tif", "near": [-4.59, 137.44, 0.2], "credit": "who measured it, with resolution"},
 {"url": "https://.../polar_5m.tif", "beyond": -87, "credit": "..."},
 {"url": "https://.../global.tif", "scale": 0.5, "offset": 0, "credit": "..."}
]
```

`near` is latitude, east longitude and half width in degrees. `beyond` limits a polar product. `inside` gives the exact bounds [south, west, north, east] of a local map. With `"island": true` nothing measured lies around it: the ground carries on smoothly from its edge, and the invented relief of the world grows in, as for the five Galileo maps of Europa. `detail_m` states the true resolution where a map is stored on a finer grid than it resolves, and invented relief fills in below it. `scale` and `offset` turn stored values into meters above the reference sphere or areoid. Gaps in one product are filled from the next. Before you trust it, sample a point you know:

```sh
python -c "import numpy as np; from observations.raster import Field; print(Field('URL', True, scale=.5).sample(np.array([20.19]), np.array([30.77])))"
```

Test two places on different sides of the planet, and compare with a second product where one exists. The typical mistakes are longitude (0 to 360 against -180 to 180, west against east), a stored scale of 0.5 m, and kilometers instead of meters. The three lunar products in `bodies/moon/body.json` agree within about 4 m at the points we compared.

A disk map takes `url`, `west` (longitude of the left edge), `credit`, and optionally `encoding` (`sRGB` for photographs), `contrast` below 1 to calm a stretched mosaic, and `member` for a file inside a ZIP. Run `python -m observations.atlas NAME` afterwards and look at `data/disks/NAME.jpg`.

## Stars

`stars.py` draws 130,000 stars down to magnitude 9 with proper motion, aberration and color. Positions come from Hipparcos and Tycho-2, distances mostly from Gaia DR3. The light of the other 1.8 billion Gaia stars forms a color map with cells of a quarter degree. Glowing hydrogen comes from the all-sky H alpha map of Finkbeiner (2003). The planets appear as points when they are not drawn as disks. `data/stars/gaia.py` and `data/stars/build.py` rebuild both files. This work has made use of data from the European Space Agency mission Gaia, processed by the Gaia Data Processing and Analysis Consortium (DPAC).

- Brightness is physical, relative to sunlight at that distance. A sunlit scene needs roughly 2,000 times more exposure before bright stars show.
- With no Sun and no lit planet, the ground is lit by the stars themselves and the camera exposes for the sky.
- Color is what a camera with daylight white balance records. The eye sees the Milky Way gray, because it is too faint for color vision.
- Checks: Venus from Washington in 1987 within 0.03 degrees (Meeus). The mean light of the sky is 101 tenth-magnitude stars per square degree, 14 percent above the 89 of Leinert et al. (1998).
- Zodiacal light comes from a model dust cloud (`observations/zodiacal.py`), comets from JPL orbits (`observations/comets.py`).
- Limits: airglow and the green oxygen light of bright nebulas are missing in the sky seen from the solar system. Planet magnitudes assume a diffuse globe.

## Skies far from the Sun

`galaxy.py` moves the observer.

- **Up to 300 parsecs** the measured maps stay, and every star shifts by its own distance. The Sun becomes a star. Stars too faint for our catalog but bright from there are drawn at random, with the measured numbers per volume, color and brightness.
- **Farther away** a model replaces the maps. It adds up disk, bar, halo, spiral arms, dust and gas along every line of sight, from the measurements in `galaxies/milky-way` and `galaxies/andromeda`. From outside a galaxy, its map built from telescope images takes over, see [galaxies/README.md](../galaxies/README.md). Seen from the Sun, its mean light is within 10 percent of the Gaia map, and within 20 percent at every galactic latitude.
- **Single clouds, arms and stars inside a galaxy are random.** Nobody has seen our Galaxy from outside. Its picture from there has the measured bar, light profile and nearest large arm, with clouds and clusters borrowed from M83. Say so with every picture.
- Nebulas in `library/nebulas` have measured place, size and total light. Their shape in depth is random. They show from places more than 300 parsecs away from the Sun.
- How a planetary system is turned around the line to the Sun is unknown for most exoplanets, so the sky may be rotated by any angle around that line. `pole_galactic` sets it if known.

## Long exposures

`"photo": {"shutter_s": 7200, "fstop": 2.8, "iso": 100, "track": false}` in a scene, or `--shutter`, `--fstop`, `--iso`, `--track`. Brightness follows ISO 12232 for a sensor in real sunlight. The Apollo film settings (f/11, 1/250 s, ISO 160) give a well exposed Moon. Without `iso` it is chosen for you, and the report names it.

- Stars and Milky Way turn with the measured rotation of the body, around the stated minute as the middle of the exposure.
- Sun, planets and shadows stand still at that minute. That is wrong for hours of daylight.
- `track` keeps the stars sharp and the ground too, like the two joined exposures of a landscape photographer.
- Film grain, sensor noise and dark current are not modeled.

## How exact is the sky

`tests/test_places.py` compares `ephemeris.py` with every stored Horizons reply whose kernels are cached. In December 2026 it was also compared with live replies for 33 pairs of bodies in 2015 and 2027:

| Seen from | Largest difference in the sky |
|---|---|
| Mercury, Venus, Moon, Mars (Sun), large moons of Jupiter and Saturn, Iapetus, Titan | 0.001 degrees |
| Earth, 1950 to 2044 | 0.003 degrees |
| Mimas | 0.011 degrees |
| Phobos, Deimos | 0.022 degrees |
| Moons of Uranus, Triton, Amalthea, Thebe | 0.053 degrees |
| Pluto and Charon, 2015 and 2027 | 0.06 degrees, and up to 0.22 degrees in 1950 |

Rotation follows the 2015 IAU report through `data/kernels/pck00011.tpc`. When NAIF publishes a newer set, replace that file and repeat the comparison, because old prime meridians turn whole moons by degrees. The reported sub-observer latitude on Amalthea and Thebe differs from Horizons although their positions and the sky seen from them agree. The cause is not known, so do not quote that number. Kernels and Horizons measure `pole_pa` and `solar_pa` from different norths. Only their difference is used, and that agrees within 0.02 degrees. Spacecraft positions, comets and asteroids need Horizons itself, which requires access to ssd.jpl.nasa.gov.

Moons of asteroids are not in Horizons. Their orbits are fits to telescope positions, described in the `orbit.credit` of each `body.json`. Check a published orbit against the positions in the same paper before using it: the distance of Skamandrios printed in 2014 (623.5 km) fits neither those positions nor the mass of Hektor, 960 km fits both.

# Mission data and flybys

## Spacecraft geometry

```sh
python solar.py voyager
python solar.py artemis --online
python solar.py artemis --final
python solar.py flyby --file bodies/moon/scenes/artemis.json --plan --json
```

Use a single JSON object. The first example below uses the center of the Earth. For a spacecraft supply its negative Horizons ID. The observer ID, the target ID and the UTC must match a supported [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/manual.html) solution. Resolution is one minute in this interface. The location is the observer center at reception, with light time in the apparent subpoints. North is the projection of body north at the center of the disk. Camera boresight, focal length, exposure and roll are choices. Reproducing an instrument frame would also require attitude, distortion, spectral response and calibration.

```json
{"body":301,"center":399,"utc":"2025-01-07T00:00Z","map":"lroc-lola","exposure":2.2}
```

For a new geometry use `--online`. The [observer API](https://ssd-api.jpl.nasa.gov/doc/horizons.html) receives only the observer, target, time and query settings. The original reply is cached. Optional `table` selects an existing cache key, including a ground site as in bodies/neptune/scenes/from-triton.json. Inspect the stored URL for the actual observing site. The parser checks identities, epoch, native longitude direction, phase and angular diameter. It converts planetodetic subpoints to radial vectors using the equatorial and polar radii. The phase check is within 0.1° and the diameter tolerance is the larger of 0.001 times the diameter and 0.00001°. These are consistency checks on a single source. Strongly irregular bodies and missing orientation models need other geometry.

**A map or an explicit illustrative color is required.** Only use `"color":[0.5,0.5,0.5]` for a uniform geometry study. Use `"map":"user_name"` for a global color pack. This path traces a finite-distance oblate figure with bilinear longitude wrap and Lambert shading. It omits atmosphere, stars, weather, local terrain and cast shadows. Rings and their shadows appear where `body.json` has `rings_seen`, which is Saturn so far. `aurora` adds the auroras of Jupiter and Saturn, see [guides/spectacles.md](../guides/spectacles.md). Adjust `hfov` in degrees to change the lens. With no override, the equatorial disk occupies about 85% of the square frame. Normal and high quality use 640 and 1920 pixels respectively. The default Voyager example is a geometry check and does not recreate a Voyager camera frame.

## Lunar relief

The `lroc-lola` option for body 301 uses [NASA Goddard SVS, CGI Moon Kit](https://svs.gsfc.nasa.gov/4720/), Ernie Wright, NASA/GSFC, LROC and LOLA teams. The 2019 4096 × 2048 color product is a white-balanced relative reflectance proxy based on three WAC bands with filled polar regions. The global 5760 × 2880 unsigned LOLA grid is decoded in half-meters relative to 1727.4 km, then expressed as height above 1737.4 km. The map spacing is about 1.90 km at the equator. Both products have longitude zero at the center. File URLs and hashes are recorded. The image is a multi-epoch reconstruction.

The numerical surface intersection marches through a bounding sphere and bisects the first sampled height crossing. A second ray samples occlusion toward a point Sun. Normals come from local east and north slopes. Surface scattering blends Lambert and Lommel-Seeliger terms with fixed weights. Tiny ridges, partial penumbra, Earthshine and opposition effects are unresolved. Exposure and display response are relative. The toolkit does not claim calibrated brightness. The gridded terrain can only constrain features on the scale of the source data.

## Bring a registered map

Use a north-up, east-right, equal-angle, equirectangular image on a planetocentric grid. Supply a scalar or RGB TIFF, PNG or numeric NPY, already projected and stripped of missing values. Use the actual mission product label to determine datum, scale, epoch, orientation and pixel registration. A raw camera image, west-positive mosaic or instrument DN array must first be calibrated and projected. Use separate files for each layer. The manifest below is a template for an existing public NASA product.

```json
{
  "file":"lroc_color_poles_4k.tif", "body":301, "kind":"albedo",
  "grid":[-180,90,11.377777777777778], "encoding":"srgb",
  "scale":0.00392156862745098, "offset":0,
  "product":"NASA SVS 4720 LROC color with polar fill", "epoch":"2019 release, multi-epoch",
  "url":"https://assets.science.nasa.gov/content/dam/science/cds/svs/a000000/a004700/a004720/lroc_color_poles_4k.tif",
  "sha256":"918649a7f8ed2f1329b2cd95bb0d25483befdcb60ae1a66db681a637cc21344f"
}
```

Run `python -m observations.maps user_moon requests/map.json`. File paths are relative to the manifest. Each grid contains the western pixel edge expressed in degrees east, the northern edge in degrees north and pixels per degree. Scale and offset convert stored values into the specified encoding. Set `nodata` to the product sentinel before scaling when applicable. The importer refuses missing samples, mismatched checksums, mixed bodies and duplicate layers. A digest checks the supplied bytes. Verify calibration and publication rights independently.

| Kind | Encoding after scaling | Use |
|---|---|---|
| dem | meters | Regional or global height grid for surface or survey |
| rgb | relative, 1–255 | Surface color modulation |
| albedo | linear or srgb, 0–1 | Global 2:1 body color for flyby |

To combine regional maps run `python -m observations.maps user_region requests/heights.json requests/colors.json`, then use `"pack":"user_region"` with the surface command. For albedo use `"map":"user_moon"` with flyby. Generated packs are private by default. Per-product URLs, epochs and checksums are retained. The toolkit cannot infer whether time-variable surface features survived from the map date to the requested epoch.

## Other physical models

Use `--file` on stellar for a compatible fitted model, on cluster for a lens configuration, or on an Expedition study for a camera-settings JSON. Consult [stellar input conventions](../black_holes/lensing/README.md), [cluster coordinates](../galaxies/cluster_lens/README.md) or [Expedition cameras](../engine/closeup/README.md) only for the selected domain. A changed model needs new evidence. The example name alone never establishes a real alignment.
