# Solar Surface • prompt to scene

Plan a scene from a natural-language request and check it against the numerical renderer. See AGENTS.md for the run sequence. Keep private prompts outside the public repository.

## Stellar lensing

For a resolved star behind a nonrotating compact lens, use the [finite-source renderer](../black_holes/lensing/README.md). Start with `python -m black_holes.lensing.render preview` and inspect the companion JSON files. Separate the inferred stellar properties and orbital fit from the chosen local camera position. The example assumes a single black hole. Its source remains a candidate.

## Instructions to the scene planner

Translate the request into one JSON object or a JSON array, without comments. For private runs only, preserve the prompt in `prompt`. Record assumptions, sources and limitations in `notes`. Distinguish an observed feature from a plausible reconstruction. Verify geographic conventions, epoch and evidence using primary sources. Choose a physically viable viewpoint and lens. Never prescribe an artificial position, phase, size or tilt for a celestial body. If the camera cannot see a requested object, report this and offer an alternate viewpoint or time. Confirm geometry from output metadata when possible. Never claim unresolved detail was observed. If a necessary effect has no renderer, say which extension would be needed. Do not silently substitute another effect.

1. For a cached location set `site` to `hili`, `mahilani` or `apollo17`. The two Triton sites have `station` 0–5, Apollo has station 0. `frame` 0 is the main view, 1 wider, 2 a detail and 3 a sky close-up. Use `count` up to 24 for a sweep of a Triton site or up to 4 for Apollo. A sweep excludes explicit camera, frame and station. Hili station 0 is closest to the reference. Triton dates default to 1989-08-25T09:10Z, Apollo to 1972-12-11T19:55Z. If changing a plume epoch specify `features` explicitly. An empty array removes the default plume.
2. For a different site omit `site` and `station`. Set integer `body` to the JPL Horizons major body ID, `lat` to planetodetic degrees north, `east` to standard positive east longitude in degrees, and `utc` to YYYY-MM-DDTHH:MMZ. Horizons must support that surface and epoch. Do not enter planetocentric Mars coordinates without converting them first. Use `targets` as a list of sky objects like [{"id":599}]. The Sun is automatic. A target accepts optional `color` in approximate linear RGB and `rings` as [inner_km,outer_km,opacity_0_to_1]. Generic targets have simplified cloud shading. Never include a star or the observer body in targets. Moon 301, Mars 499, Io 501, Europa 502, Enceladus 602, Titan 606, Triton 801, Pluto 999, Charon 901. Earth 399, Jupiter 599, Saturn 699 and Neptune 899 are common sky targets.
3. For Moon and Mars use `pack` set to `auto` for topography. For another world omit pack for simulated terrain or provide the basename of a prepared data pack. `strict` true requires an elevation raster. It cannot certify every scene detail. Do not use a fictitious pack. New coordinates and dates normally require online mode.
4. Set `camera` to an object containing `az` (degrees clockwise from north), `el` (degrees above local horizontal) and `hfov` (horizontal degrees, 1 to 145). Rectilinear lens. Eye height 1.6 m. Default aspect 5:4. Vertical field = 2 atan(height / width × tan(hfov / 2)). For an array of scenes use different positions, times or lenses. Hold seed fixed across a series. A custom job uses one camera per array item.
5. Optional `material` is ice or rock. `albedo` and `sky_rgb` are linear RGB triplets in [0,1]. `roughness` 0–2 scales unresolved relief, `haze` 0–4 sets the horizon and sky effect. Airless worlds should use 0. A world with `air` in its body.json, such as Mars, takes `weather` instead: `"clear"`, a preset name or settings, see [weather.md](weather.md). Its sky is then computed and `haze` and `sky_rgb` are ignored. `exposure` is a relative multiplier. Use daylight. Deep night is unsupported. Use `fragment_density` from 0 to 4 to control modeled rock abundance independently of roughness. Zero disables the separate three-dimensional fragments. A value of 1 is the reference rocky distribution. Base defaults multiply the smaller of roughness and 1 by 0.27 for ice or 1 for rock. Record the choice as an assumption unless site data constrain it. Optional `seed` is an unsigned 32-bit integer. Optional `name` labels a scene.
6. Optional `features` replaces defaults. Each entry must carry `type` (plume, crater, hill, ridge), local `east` and `north` distances from the camera in meters, positive `radius` and `height` in meters. Crater height means depth. Ridge and plume accept `az` and `length` for axis or downwind direction and scale in meters. Plumes accept optical `density`. These are approximations. A Triton plume model is inappropriate for a vacuum ballistic eruption. Group primitives where defensible. Use a new terrain raster or extend the C++ shader when a primitive is inadequate.
7. Width, height and samples per pixel (`spp`) default to the CLI settings. Only set these if requested. `linear` true also saves float32 relative linear RGB arrays. Never embed executable code in scene data.

8. Optional `surface` draws the ground with everything the engine knows: gullies, craters, ripples, broken rock walls, stones as real shapes, and light from the whole sky. The one-line commands always set it. An older scene without it keeps the older ground. Measured heights stay as they are, everything finer is invented. All settings follow from the kind of world, so a job from `--save` lists them ready to change. Per body, put `"surface": {...}` with only the values that differ into `body.json`.

| Setting | Range | Effect |
|---|---|---|
| `gullies` | 0 to 2 | Ravines and spurs on slopes. Only where liquid or wind worked |
| `ripples` | 0 to 1 | Share of flat ground under wind ripples. `wind` is the direction in degrees |
| `bedrock` | 0 to 1 | Share of flat ground where cracked rock shows |
| `cliffs` | 0 to 1 | Ledges, joints and overhangs on steep faces. 0 for rubble piles |
| `mountains` | 0 to 9000 | Height in meters of invented mountains around, used only where no heights are measured |
| `stones` | 0 to 0.5 | Share of the ground under stones. Mars landing sites: Viking 2 0.16, Pathfinder 0.19, Viking 1 0.07, Spirit 0.05, InSight 0.03, Phoenix 0.02 |
| `kinds` | four or five shares | angular, slab, worn, bubbly, and as an optional fifth pebble |
| `colors` | linear RGB list | Shades of the stones |
| `dust` | 0 to 1 | Patches of dark sand and bright dust |
| `opposition` | 0 to 2 | Brightening with the Sun behind the camera |
| `stone_m` | [small, large] | Diameters in meters of stones that a river sorted, as at the Huygens site. Leave it out for broken rock |
| `lineae` | 0 to 1 | Double ridges, bands and troughs in ice, as on Europa |
| `chaos` | 0 to 1 | Share of the country broken into drifting ice blocks with rubble between them |
| `slabs` | 0 to 1 | Share of thin, cracked lava sheets with dark soil in the low places, as at the Venera sites |
| `dunes` | 0 to 400 | Height in meters of long dunes along `wind`, 27 times as far apart as they are high |
| `liquid` | 0 to 200 | A calm sea of liquid methane, this many meters below the ground at the camera. The camera walks to a shore. For worlds under a thick haze |

A part of a world can differ from the rest. `"regions": [{"near": [LAT, EAST, KM], "surface": {...}, "ground": {...}}]` in `body.json` changes settings within that distance, as for the dunes, the shore and the landing site on Titan. `basis` names the paper behind such a shape, and it appears in `notes.md`. Without measured heights the camera picks a spot with an open view in its direction, so another `--lens` azimuth can stand elsewhere in the same country.

Side light at 15 to 50 degrees shows rock walls best. With the Sun behind the camera they look flat, as in real photos.

## Ready to paste

```json
[
  {"site":"hili","station":0,"frame":0},
  {"site":"apollo17","strict":true},
  {"body":499,"lat":18.42,"east":77.45,"utc":"2025-01-02T09:00Z","pack":"auto","strict":true,"camera":{"az":45,"el":3,"hfov":70},"albedo":[0.28,0.134,0.068],"sky_rgb":[1,0.52,0.30],"exposure":2.4,"haze":1.8}
]
```

## A planet above a landmark

Use the [Dis Mons example](../bodies/io/dis_mons/README.md) to solve for a station and to test how changing the landmark height alters the predicted gap. Distinguish the direction to the planet center from the lower geometric limb and the visible sunlit shape. Keep site and epoch in the evidence. Report unknown summit heights and elevations along the line of sight. A good ephemeris alone does not establish a clear view.

For other targets, `--inspect-sky` reports additional oblate geometry when pole and radii are available. `central_lower_limb_elevation_deg` gives the vertical great-circle elevation directly under the center, undefined at zenith and nadir. `plane_clearance_km` measures signed distance from the modeled body to each camera plane and local horizontal. Positive numbers on every plane mean the complete spheroid fits. Terrain occultation still requires a rendered mask. Rings and atmospheric extensions are excluded.

## Unified agent command

Run `python solar.py surface --file bodies/triton/scenes/hili-neptune.json`. Use a preset directly for less work, such as `python solar.py apollo17 --strict --target earth`. Add `--view detail` for a close-up. The agent command defaults to 640 × 512 with 1 sample, standard to 1200 × 960 with 4 samples and final to 1920 × 1536 with 9 samples. Explicit width, height and spp in a file take precedence over quality defaults. Keep them out of reusable jobs. `--size WIDTH HEIGHT` overrides both dimensions. Preserve aspect ratio when scaling up. Use `--linear` for exposed float32 RGB before display processing.

- `"stars":true` adds the real sky for that place and minute, in true brightness. `"stops":3` exposes eight times longer than automatic. `"photo"` sets shutter time, aperture and ISO, see [long exposures](../observations/README.md#long-exposures). Scenes made with `--at` or `--look` set `stars` already. Older scene files stay as they were.
- `"boulders":1` adds rocks of 3 to 30 m, from 0 to 4. The asteroids set it already. `"models":[{"name":"curiosity","east":-3,"north":8,"az":120}]` stands models on the ground.
- `"compose":{"target":899,"view":"landscape"}` fits an existing sky disk with foreground. The detail option aims to cover 60% of the short dimension. Omit camera and frame when using compose. A disk crossing the local horizontal or a lens outside 1–145° needs manual treatment. Account for rings and other features separately.
- `"profile":"photo"` enables mild optical spread and a common highlight scale. `"classic"` keeps the per-channel display response of engine/run.py.
- `"survey_m":15500` specifies an elevated camera in meters above the DEM at the scene center. See bodies/moon/scenes/apollo-survey.json. The camera must point into the patch. No additional relief, fragments or sky disks are rendered. A conservative range bound rejects incomplete coverage. Solar direction is taken from the ground observer. This is a local terrain study with a hypothetical observer. For an actual spacecraft position use [flyby](../observations/README.md).

Use `--plan` to see a short geometry summary, or redirect `--plan --json` to a local file for programmatic analysis. Each successful job writes plan.json. The scene field can be copied into a new request. For one or more fixed cameras in one batch use engine/run.py. Check the actual map source even with strict enabled.
