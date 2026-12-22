# Mission data and flybys

## Spacecraft geometry

```sh
python solar.py voyager
python solar.py artemis --online
python solar.py artemis --final
python solar.py flyby --file examples/artemis.json --plan --json
```

Use a single JSON object. The first example below uses the center of the Earth. For a spacecraft supply its negative Horizons ID. The observer ID, the target ID and the UTC must match a supported [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/manual.html) solution. Resolution is one minute in this interface. The location is the observer center at reception, with light time in the apparent subpoints. North is the projection of body north at the center of the disk. Camera boresight, focal length, exposure and roll are choices. Reproducing an instrument frame would also require attitude, distortion, spectral response and calibration.

```json
{"body":301,"center":399,"utc":"2025-01-07T00:00Z","map":"lroc-lola","exposure":2.2}
```

For a new geometry use `--online`. The [observer API](https://ssd-api.jpl.nasa.gov/doc/horizons.html) receives only the observer, target, time and query settings. The original reply is cached. Optional `table` selects an existing cache key, including a ground site as in examples/flyby.json. Inspect the stored URL for the actual observing site. The parser checks identities, epoch, native longitude direction, phase and angular diameter. It converts planetodetic subpoints to radial vectors using the equatorial and polar radii. The phase check is within 0.1° and the diameter tolerance is the larger of 0.001 times the diameter and 0.00001°. These are consistency checks on a single source. Strongly irregular bodies and missing orientation models need other geometry.

**A map or an explicit illustrative color is required.** Only use `"color":[0.5,0.5,0.5]` for a uniform geometry study. Use `"map":"user_name"` for a global color pack. This path traces a finite-distance oblate figure with bilinear longitude wrap and Lambert shading. It omits rings, atmosphere, stars, weather, local terrain and cast shadows. Adjust `hfov` in degrees to change the lens. With no override, the equatorial disk occupies about 85% of the square frame. Normal and high quality use 640 and 1920 pixels respectively. The default Voyager example is a geometry check and does not recreate a Voyager camera frame.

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

Run `python maps.py user_moon requests/map.json`. File paths are relative to the manifest. Each grid contains the western pixel edge expressed in degrees east, the northern edge in degrees north and pixels per degree. Scale and offset convert stored values into the specified encoding. Set `nodata` to the product sentinel before scaling when applicable. The importer refuses missing samples, mismatched checksums, mixed bodies and duplicate layers. A digest checks the supplied bytes. Verify calibration and publication rights independently.

| Kind | Encoding after scaling | Use |
|---|---|---|
| dem | meters | Regional or global height grid for surface or survey |
| rgb | relative, 1–255 | Surface color modulation |
| albedo | linear or srgb, 0–1 | Global 2:1 body color for flyby |

To combine regional maps run `python maps.py user_region requests/heights.json requests/colors.json`, then use `"pack":"user_region"` with the surface command. For albedo use `"map":"user_moon"` with flyby. Generated packs are private by default. Per-product URLs, epochs and checksums are retained. The toolkit cannot infer whether time-variable surface features survived from the map date to the requested epoch.

## Other physical models

Use `--file` on stellar for a compatible fitted model, on cluster for a lens configuration, or on an Expedition study for a camera-settings JSON. Consult [stellar input conventions](lensing/README.md), [cluster coordinates](toolkit/cluster_lens/README.md) or [Expedition cameras](expedition/README.md) only for the selected domain. A changed model needs new evidence. The example name alone never establishes a real alignment.
