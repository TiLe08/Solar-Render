# Solar Render

Stand anywhere in the solar system, on Earth, planets, moons, asteroids and a comet, at any minute from 1900 to 2099, and take a physically correct picture. Real terrain from mission elevation data, real maps on the planets overhead, real sky geometry. On Earth also the real weather, trees and season. It runs on an ordinary CPU, without a GPU, an API key or an image model.

Give a coding agent [this repository](https://github.com/TiLe08/Solar-Render) and describe the view:

> Use Solar Render and follow AGENTS.md. Land a probe on Phobos and photograph Mars low over the horizon.

The agent gets there with one command, and may leave out everything you did not ask for:

```sh
python solar.py phobos --at 30 300 --utc 2027-05-01T10:34Z --look mars --online
python solar.py bennu --online                                          # place, time and camera are chosen
python solar.py find curiosity rover                                    # what is there, with ready commands
```

**Agents start with [AGENTS.md](AGENTS.md).** People who want to add something start with [CONTRIBUTING.md](CONTRIBUTING.md).

## Cosmic weather

Try `python solar.py ruby-storm` for a hypothetical corundum storm on HAT-P-7 b, `python solar.py glass-current` for silicate clouds on HD 189733 b or `python solar.py ring-break` for Saturn from the southern cloud tops. All three [flights](guides/flights.md) run offline. Their captions distinguish the published inputs from the imagined weather. Use `python solar.py indigo-hourglass` for a fictional bipolar nebula.

## Fictional scenes and telescope optics

Run `python solar.py zeel braid` for a red highland valley or `python solar.py nursery --telescope jwst` for a compact star cluster. Try `python solar.py dust shell` for a 3D volume with multiple scattering. All three work offline. See [the six landscapes and telescope controls](guides/expeditions.md).

The job checks its output automatically. Use the returned path when it succeeds. Investigate specific REVIEW messages as needed. Run a known shot directly at the quality you want. Repeating it reuses the verified result.

## What is inside

| Folder | Contents |
|---|---|
| [`bodies/`](bodies/README.md) | One folder per world: the Sun, eight planets, Pluto, 22 moons, ten asteroids and dwarf planets, the moons of three of them and comet 67P, with maps, terrain sources, ground and named places. Special physics such as Io's lava or ancient Earth sits with its body |
| [`library/`](library/README.md) | 3D models such as the Apollo Lunar Module and five Mars missions, planets around other stars such as TRAPPIST-1, nebulas, and [tested shots](library/shots.json) to start from |
| [`observations/`](observations/README.md) | Sky geometry, elevation, mosaics and shape models from public archives, and how to adopt more |
| `engine/` | The renderers and camera |
| [`galaxies/`](galaxies/README.md) | Real galaxies in 3D from telescope images, for pictures from any side. Gravitational lensing by clusters |
| `black_holes/` | Black holes from any side, with bent light and glowing disks ([guide](black_holes/README.md)) |
| `guides/` | [Scene settings](guides/ground-scenes.md), [Earth landscapes](guides/earth.md), [weather](guides/weather.md), [asteroids and their moons](guides/asteroids.md), [science notes](guides/science.md), [review checklist](guides/review.md) |
| `gallery/` | Archived finished pictures |

## Quick start

```sh
python3 solar.py setup          # creates .venv with NumPy, Pillow and SciPy, then checks everything
python solar.py shots           # tested pictures, each run by its name
python solar.py hili --target neptune                                   # offline
python solar.py moon --at shackleton-rim --look earth --online          # the scout picks a date
python solar.py earth --at stowe-vermont --utc 2023-10-12T14:00Z --online     # autumn, with the clouds of that hour
python solar.py moon --at 5 60 --utc 2025-03-14T06:58Z --look earth --online   # a lunar eclipse, seen from the Moon
```

The machine needs Linux, Python 3.12 or newer, g++ and OpenMP. `solar.py` finds its own `.venv`, so you do not have to activate it. `--online` fetches only the pieces of public products that a scene needs and keeps them in `.build`. To leave out the large gallery in a Git checkout:

```sh
git clone --filter=blob:none --depth 1 --sparse https://github.com/TiLe08/Solar-Render.git
cd Solar-Render
git sparse-checkout set --no-cone '/*' '!/gallery/*' '/gallery/footprint-results.txt'
```

## Any place

| Option | Meaning |
|---|---|
| `--at LAT EAST` or `--at NAME` | Where the camera stands. `python solar.py places` lists names |
| `--utc 2027-05-01T10:34Z` | When |
| `--look BODY` | Sky object to frame. Without a date or place the scout finds a good one |
| `--view detail` | Fill the frame with it |
| `--lens AZ EL FIELD` | Aim by hand, in degrees |
| `--stops N` | Expose N factors of two longer than automatic |
| `--shutter 7200` | Keep the shutter open for two hours. Stars leave trails as the ground turns. Add `--track` to follow them |
| `--fstop 2.8 --iso 1600` | Aperture and sensitivity. Without `--iso`, the picture is exposed well for the chosen time |
| `--look milky-way` | Also `andromeda`, `orion`, `carina` and the other nebulas, or `home` for our Sun |
| `--also BODY ...` | More sky objects |
| `--model NAME` | Stand a library model in front of the camera. Add `,EAST,NORTH,HEADING` to place it yourself |
| `--save job.json` | Write the complete scene for editing |
| `--plan` | Numbers only, no picture |
| `--quality preview, standard, final` | 640, 1200 or 1920 pixels wide |

What it handles: nested terrain out to 500 km or the edge of a small body, irregular moons, craters below the resolution of the data, eclipses, nights lit by a planet or by the stars alone, 130,000 real stars, the Milky Way in color, skies of other stars and galaxies, nebulas, long exposures, ring shadows, and the opaque skies of Venus and Titan.

[Present-day Earth](guides/earth.md) has its own renderer with air, twilight, clouds, water, snow and plants. It reads the height, ground color, tree map and hourly weather of the chosen place. [Clouds, storms, fog, rain and snow](guides/weather.md) are volumes that you can also set by hand, and the same engine gives Mars its dusty sky and blue sunset.

What it does not: buildings and roads, airglow, and terrain finer than the data. Everything finer is modeled and labeled so. See [WANTED.md](library/WANTED.md).

## Ready scenes and studies

Run `python solar.py NAME` with a name below. Append `--plan` for a check without rendering. Use `--final` for delivery resolution. The first call to a recipe marked with † needs `--online` to download public, checksum-pinned products. Keep the same workspace to reuse them. The original scripts remain available for films, batch jobs and specialized camera controls.

| Names | What you get | Limits and dependencies |
|---|---|---|
| `hili`, `mahilani` | Voyager-era Triton and Neptune | Relative image map, modeled plumes and relief |
| `apollo17`, `mars`, `survey` | Lunar and Martian terrain, elevated lunar survey | LOLA or MOLA with finite map resolution |
| `io`, `europa`, `enceladus`, `pluto` | Ground-level daylight | Computed sky, synthetic terrain |
| `artemis` † | [Artemis I perspective](observations/README.md) with LROC and LOLA | 46 MB on first use, assumed camera |
| `voyager`, `flyby` | Triton from Voyager 2, Neptune from Triton | Geometry demonstrations with uniform reflectance. Custom maps supported |
| `jets`, `titan`, `miranda`, `glacier`, `solar-euv` | [Close-up studies](engine/closeup/Viewpoints.md) | SciPy, illustrative scenes, false-color Sun |
| `pillan`, `pillan-wide`, `pillan-near` † | [Io lava and dust](bodies/io/pillan/README.md) | SciPy, assumed flow and cliff |
| `dis-mons` † | [Jupiter over Io](bodies/io/dis_mons/README.md) | SciPy, JunoCam and HST, inferred mountain |
| `devonian`, `hadean`, `zanclean` | Ancient Earth: [riverbank](bodies/earth/devonian/README.md), [young Moon](bodies/earth/hadean/README.md), [megaflood](bodies/earth/zanclean/README.md) | Embree 4 runtime. Hadean also needs SciPy |
| `last-sky` | [Black hole infall](black_holes/last_sky/README.md) | SciPy, ImageMagick convert, synthetic sky |
| `stellar` | [Gaia candidate stellar lens](black_holes/lensing/README.md) | Hypothetical alignment based on one fit |
| `cluster` | [Lensed quasar](galaxies/cluster_lens/README.md) | SciPy, synthetic cluster, numerical image checks |

For SciPy use `python -m pip install scipy==1.17.0`. Install optional system libraries only for the selected study. The Earth scenes require libembree4.so.4 and roughly 6 GiB or more of available RAM. Use `python solar.py list` to see the study names at the command line.

## Results

The default location is `results/NAME-KEY`. Each directory contains PNGs, a caption with sources (`notes.md`), a plan, a report, engine notes and any native metadata. Use `python solar.py verify DIRECTORY` to check a saved job. Status 2 with REVIEW means the files exist but merit inspection. A diagnostic on stderr indicates an input or execution error. Use a fresh destination with `--out` for a separate copy. Keep private prompts out of shared metadata.

## Build and test

```sh
python -m unittest discover -s tests -v
python -m engine.cloud --scene Starter --quality Preview --out results-check
# With SciPy installed, enable the compiled lens checks
bash galaxies/cluster_lens/build.sh
python -m unittest discover -s tests -p test_cluster_lens.py -v
python solar.py check          # validates bodies, models and worlds
python -m engine.bundle       # writes a compact ZIP
```

Build a distribution only from a reviewed clean copy. The packer reads exactly the public paths in bundle.txt plus the inventory itself. It writes Solar-Render.zip with checksums and omits the large gallery, personal requests, generated outputs and build caches. A ZIP can be unpacked without Git. Keep a pristine copy to share.

## GitHub Actions catalog

The following workflows and batch commands have their own quality settings. For the unified local command use the examples above.

For an eye-level reconstruction of the 1997 lava falls on Io, open [Pillan ground view](https://github.com/TiLe08/Solar-Render/actions/workflows/pillan-ground.yml). For the earlier June scenario with a high overlook, use [Pillan Patera](https://github.com/TiLe08/Solar-Render/actions/workflows/pillan.yml). The [model guide](bodies/io/pillan/README.md) explains the Galileo observations, thermal model, ballistic dust and uncertain local relief.

Open [Solar Render in GitHub Actions](https://github.com/TiLe08/Solar-Render/actions/workflows/render.yml). With repository write access and Actions enabled, choose **Run workflow**, select a scene and quality, and run it on `main`. Start with **Starter** and **Preview**. This produces two views of Hili on Triton and one of the Apollo 17 region on the Moon. The workflow uses a standard hosted Linux CPU, no keys and no Colab session.

Open the completed run to see its geometry summary. Download **first.png** or **contact.jpg** individually under Artifacts. The batch archive contains all PNGs, JSON evidence files, framing predictions, the job list and the report. Artifacts expire after seven days. The source and built-in scientific inputs stay in Git.

The public workflow accepts fixed examples only. Do not include private prompts, credentials, personal photos or private results in commits, issues or workflow logs. Pushes changing the renderer, data, tests or workflow run tests only. Catalog renders start manually.

| Scene | Output |
|---|---|
| Hili, Hili-6, Hili-24 | One view, six stations or four framings from each station |
| Mahilani | A second Triton plume using a different Voyager crop |
| Apollo-17, Mars | Orbital elevations from LOLA or MOLA with modeled detail |
| Europa, Io, Enceladus, Pluto | Experimental synthetic surfaces with computed sky geometry |
| Worlds | Five examples including Mars and the four experimental surfaces |

Preview is 640 × 512 at one sample per pixel. Standard is 960 × 768 at two samples. Final is 1600 × 1280 at four samples. Quality is constant across the selected batch. Runtime depends on geometry and CPU availability.

### Batch examples

Use Python 3.12 and g++ with OpenMP. From the repository root run

```bash
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python -m engine.cloud --scene Starter --quality Preview
python -m engine.run --file bodies/starter.json --inspect-sky
python -m engine.run --prompt "Hili count=24" --width 640 --spp 1 --out proofs
python -m engine.run --prompt "Apollo 17" --width 1600 --spp 4 --strict --out finals
```

All examples use cached scientific inputs. To use a new location or epoch, write a scene JSON and pass `--file requests/scene.json --online` to `python -m engine.run`. This sends target IDs, locations and times to JPL Horizons and may retrieve regional height data from NASA or PDS when requested. Use `--resolve` for syntax and job expansion or `--inspect-sky` for a geometry check without compiling or rendering. Frame margins describe the enclosing angular disk before terrain or atmospheric effects. A negative margin indicates possible cropping. The sky check does not validate terrain availability.

Rerun an identical job in the same output directory to reuse completed, hash-verified PNGs. Read batch.json for failures. Use a fresh directory for a different batch.

## What the pictures can establish

Positions, sizes, phases and tilts come from JPL. Terrain is measured where the evidence file names an elevation product, down to its stated spacing. Rocks, small craters, plumes, clouds and surface color at your feet are models. `--strict` refuses to render without elevation data. These pictures are reconstructions, not photographs. Read the [science notes](guides/science.md) for sources and limits.
