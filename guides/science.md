# Science and data guide

## How to read the reconstruction

The selected Hili observation is 1989-08-25 09:10 UTC. Station 0 is about 21 km southeast of the nominal plume, at 57.8585121° S, 35.4327471° E. The lens faces azimuth 322°, pitch +6°, horizontal field 69°. The compass and timing rely on a nominal anchor. The Gazetteer lists 35° E, other literature quotes 28° E and 38° E. A degree there spans roughly 13 km. The actual vent and shape cannot be localized to the precision implied by the numerical camera coordinates.

The two Horizons observer tables give topocentric Sun and Neptune azimuth and elevation, apparent angular size, range, phase, illuminated fraction, pole and solar position angles. The engine converts vectors to east–north–up and uses the difference of position angles to align an oblate planet. It intersects view rays with the spheroid and shades normals using the phase-derived Sun. Nominal eye height is 1.6 m over the Horizons reference ellipsoid and 1.6 m over the local render surface. Absolute DEM height is not added to the Horizons site. The ground patch approximates a spherical tangent surface, bilinear projection and second-order curvature. Native DEM spacing is coarser than the 155 m internal grid. Grid interpolation cannot add observations.

Hili station 0 has Neptune azimuth 322.837°, elevation 26.407°, angular diameter 8.018° and model illuminated fraction 15.57%. The incident solar flux is approximately 1.49 W/m². Output is exposed for local daylight. Flux is reported separately. Mapped brightness is a weak relative surface modulation. The renderer does not derive height from image luminance. The original PIA18668 color composite is enhanced, has low-resolution areas and an engraved graticule. Crops assume a 0°-centered, east-right cylindrical map. Thin strips across grid lines are interpolated. The composite can contain lighting, shadows and plume contamination. Meter-scale ice, wind texture, individual rocks, local relief and plume density are hypotheses. The plume is integrated along rays using noise in a vertical column and a widening westward layer near 8 km high, with a modeled 110 km extent. The cited topography study reports that plume-region stereo did not reliably resolve local terrain.

A pale blue-green Neptune, atmospheric limb and faint rings are simplified visual models. The exposure does not artificially amplify its rings. No historical weather map, individual ring arcs, spectroscopy, absolute radiometry, precise BRDF, multiple scattering, refraction, eclipses, night lighting, star field, lens calibration or historical instruments are reproduced. Planetary cloud bands and the Earth view are schematic. Generic terrain uses shared rock and ice shaders. The current model is most useful for relatively airless, sunlit solid surfaces. Dense atmospheres, arbitrary 3D assets, subsurface and orbital imagery need additional rendering work. Close-up extrapolations should be labeled as reconstructions. The C++ terrain marcher trades accuracy for speed and may miss thin objects, extremely steep edges or distant ridges outside its patch. Reusing the seed stabilizes textures, without making different stations a survey-grade registered 3D scene.

## Extending coverage

Use a custom object from ground-scenes.md. Set pack to auto for DEM strips on Mars (up to 86° planetocentric) or the Moon (up to 87°). Automatic downloads are opt-in via --online. Existing strips can be reused offline. The server must support byte ranges. Mars topography is relative to the areoid. The code converts planetodetic input to approximate planetocentric map latitude using Horizons radii. For a published planetocentric latitude φ, input atan2(a² sin φ, c² cos φ) with the ellipsoid's equatorial and polar radii a and c. The Moon uses the mean Earth convention.

For another map use a local data/NAME.npz and pass pack set to NAME. Use north-up east-positive equirectangular rasters, pixel edges for bounds, planetocentric coordinates, finite values and at least 40 km coverage on all sides at ordinary planetary radii. Run the following template from the repository root.

```python
import numpy as np, json
# Supply the real arrays, source information and coordinates first.
np.savez_compressed("data/NAME.npz", body=body_id,
    dem=height_m, dem_grid=[west_deg, north_deg, pixels_per_degree],
    rgb=image_rgb, rgb_grid=[west_deg, north_deg, pixels_per_degree],
    sources=json.dumps([{"url": source_url, "sha256": source_sha256}]))
```

Either raster may be omitted with its grid. DEM uses meters and RGB uses 3 channels from 1 to 255. Remove no-data values, never convert missing heights to zero without disclosure. Additional packs are interpreted as data supplied by the author. A pack's evidence and registration require independent review. To add a feature type update the accepted list in engine/run.py, serialization in view.py and geometry or scattering in render.cpp. The compiler cache changes when the C++ changes. Rebuilding the initial three image packs from source is optional with python prepare.py. The prepared files avoid large transfers. Source files are reproducible to the extent that upstream products remain unchanged.

## Data and further reading

- JPL Horizons, https://ssd.jpl.nasa.gov/horizons/manual.html and https://ssd-api.jpl.nasa.gov/doc/horizons.html . The raw observer responses retain the generating URLs.
- NASA/JPL-Caltech/Lunar & Planetary Institute, Paul Schenk, Voyager 2 PIA18668, https://science.nasa.gov/photojournal/map-of-triton/ . Map context at https://astrogeology.usgs.gov/search/map/triton_voyager_2_global_color_mosaic_600m .
- USGS / IAU Gazetteer https://planetarynames.wr.usgs.gov/Feature/2504 and https://planetarynames.wr.usgs.gov/Feature/3590 . Alternative reported positions in https://www.sciencedirect.com/science/article/pii/S0019103521004796 and https://ntrs.nasa.gov/citations/20260000631 .
- Schenk et al. 2021, https://doi.org/10.3390/rs13173476 . For plume observations see https://www.jpl.nasa.gov/images/pia14448-tritons-dark-plume/ .
- Neptune color https://www.ox.ac.uk/news/2024-01-05-new-images-reveal-what-neptune-and-uranus-really-look-0 and ring context https://science.nasa.gov/photojournal/rings-of-neptune/ .
- NASA Goddard Scientific Visualization Studio, LRO LOLA and LROC, https://svs.gsfc.nasa.gov/4720/ . Apollo site https://nssdc.gsfc.nasa.gov/planetary/lunar/apolloland.html .
- NASA Planetary Data System, MGS MOLA MEGDR, https://pds-geosciences.wustl.edu/missions/mgs/megdr.html . Regional elevations include interpolated cells. Product labels are adjacent to the source files.

## Local fragments

The near field uses tilted, partially buried rock and ice fragments at seven overlapping scales, with smaller chips around parent stones. A binary bounding volume hierarchy prunes ray tests. Clipped ellipsoids provide a conservative bound for additional three-dimensional fracture and roughness detail on larger stones. Shadow queries stop at the first blocker. The ground and the raised bodies shade one another. The geometry is deterministic for the same seed, site and settings. The general renderer uses local coordinates and regenerates the population after moving a station. Intersections between neighbouring fragments can occur. The contact geometry, angularity, size distribution, deposits, albedo and scattering are assumptions. Even the measured DEM mode extrapolates below map resolution. The separate [Io study](../bodies/io/dis_mons/README.md) shares this geometry and uses its own surface grid and camera response.

## Longitude correction

Scene inputs are positive east. The native Horizons site header is checked against that input before using the observer table. This fixes earlier mirrored longitudes for west-positive targets. The Enceladus, Europa and Io catalog entries keep the physical locations previously returned by JPL, with corrected east labels. The Mars example keeps the MOLA footprint at 77.45° E and uses 09:00 UTC for daylight at that site. Recheck custom scenes created with earlier versions, especially cached observer data. See the [JPL site conventions](https://ssd.jpl.nasa.gov/horizons/manual.html).

## Visibility and camera checks

For multiple samples, the surface renderer stratifies the solar disk in solid angle. Direct illumination, terrain shadows and stone shadows use the same incident ray. One sample uses the central ray. Square sample counts also stratify the pixel into square cells. The photo profile applies a separable [0.12, 0.76, 0.12] point spread in linear RGB and a common highlight shoulder based on the peak channel. These are illustrative optics.

In the surface evidence, disk_samples counts in-frame rays that hit the spheroid, clear_samples excludes terrain, fragments and nearer opaque disks, and sunlit_samples requires positive incidence too. Dividing by the sample count per pixel gives sunlit_pixel_equivalent. A clipped disk can still have zero blocked fraction. Haze, plumes, rings and optical response affect final visibility beyond this geometric measurement.

Automatic composition flags obstruction, fewer than four equivalent sunlit pixels or less than 2% foreground for landscape mode. Image checks flag more than 2% of pixels reaching a channel maximum and more than 99.5% near black. Inspect the PNG to interpret these heuristics. Neither the checksum report nor the absence of warnings establishes photorealism.
