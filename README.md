# Solar Render

Give a coding agent [this repository](https://github.com/TiLe08/Solar-Render) or the compact ZIP and describe the view. Start with a prompt like this.

> Use Solar Render and follow AGENTS.md. Show the Moon from Artemis I on November 25, 2022 at 12:00 UTC. Use real topography, check the lighting and send the finished image with its evidence.

The agent needs a Linux environment with Python 3.12, g++ and OpenMP. The software runs on a CPU. No API key, GPU or model service is required. The agent interprets the request. The toolkit computes the scene, renders it and checks the files.

**Start with [AGENTS.md](AGENTS.md).** One command selects a renderer, plans the shot, creates a preview and checks it. An identical request reuses verified results. Normal output fits in a few lines. The evidence, numerical checks and engine logs stay in the result directory.

## Quick start

From the repository or extracted toolkit root, use an existing compatible environment or install the dependencies locally.

```sh
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python solar.py doctor
python solar.py hili --target neptune --size 640 400
python solar.py hili --target neptune --size 1920 1200 --final
```

To get a small checkout with Git, omit the archived gallery while keeping the reference fixture.

```sh
git clone --filter=blob:none --depth 1 --sparse https://github.com/TiLe08/Solar-Render.git
cd Solar-Render
git sparse-checkout set --no-cone '/*' '!/reconstructions/*' '/reconstructions/footprint-results.txt'
```

## Choose a scene

Run `python solar.py NAME` with a name below. Append `--plan` for a check without rendering. Add `--final` once the preview works. The first call to a recipe marked with † needs `--online` to download public, checksum-pinned products. Keep the same workspace to reuse them. The original scripts remain available for films, batch jobs and specialized camera controls.

| Names | What you get | Limits and dependencies |
|---|---|---|
| `hili`, `mahilani` | Voyager-era Triton and Neptune | Relative image map, modeled plumes and relief |
| `apollo17`, `mars`, `survey` | Lunar and Martian terrain, elevated lunar survey | LOLA or MOLA with finite map resolution |
| `io`, `europa`, `enceladus`, `pluto` | Ground-level daylight | Computed sky, synthetic terrain |
| `artemis` † | [Artemis I perspective](OBSERVATIONS.md) with LROC and LOLA | 46 MB on first use, assumed camera |
| `voyager`, `flyby` | Triton from Voyager 2, Neptune from Triton | Geometry demonstrations with uniform reflectance. Custom maps supported |
| `jets`, `titan`, `miranda`, `glacier`, `solar-euv` | [Expedition](expedition/Viewpoints.md) | SciPy, illustrative scenes, false-color Sun |
| `pillan`, `pillan-wide`, `pillan-near` † | [Io lava and dust](pillan/README.md) | SciPy, assumed flow and cliff |
| `dis-mons` † | [Jupiter over Io](dis_mons/README.md) | SciPy, JunoCam and HST, inferred mountain |
| `devonian`, `hadean`, `zanclean` | Ancient Earth scenarios | Embree 4 runtime. Hadean also needs SciPy |
| `last-sky` | [Black hole infall](last-sky/README.md) | SciPy, ImageMagick convert, synthetic sky |
| `stellar` | [Gaia candidate stellar lens](lensing/README.md) | Hypothetical alignment based on one fit |
| `cluster` | [Lensed quasar](toolkit/cluster_lens/README.md) | SciPy, synthetic cluster, numerical image checks |

For SciPy use `python -m pip install scipy==1.17.0`. Install optional system libraries only for the selected study. The Earth scenes require libembree4.so.4 and roughly 6 GiB or more of available RAM. Use `python solar.py list` to see the study names at the command line.

## Custom work

- [Ground scenes](PLANNER.md) use JPL Horizons and local data packs. The local agent command adds automatic landscape and detail framing, optional linear RGB and obstruction counts.
- [Mission data and flybys](OBSERVATIONS.md) covers spacecraft IDs, map import, coverage limits, numerical checks and local reuse.
- [Science notes](SCIENCE.md) distinguish measurements, inferred properties and illustrative detail. An ephemeris cannot supply missing geology, evolving clouds or weather. The built-in studies cover particular physical regimes. A new one may need new data and a new solver.

The default location is `results/NAME-KEY`. Each directory contains PNGs, a plan, a report, engine notes and any native metadata. Use `python solar.py verify DIRECTORY` to check a saved job. Status 2 with REVIEW means the files exist but merit inspection. A diagnostic on stderr indicates an input or execution error. Use a fresh destination with `--out` for a separate copy. Keep private prompts out of shared metadata.

## Build and test

```sh
python -m unittest discover -s tests -v
python cloud.py --scene Starter --quality Preview --out results-check
# With SciPy installed, enable the compiled lens checks and Expedition tests
bash toolkit/cluster_lens/build.sh
python -m unittest discover -s tests -p test_cluster_lens.py -v
(cd expedition && python -m unittest discover -s tests -v)
python bundle.py
```

Build a distribution only from a reviewed clean copy. The packer reads exactly the public paths in bundle.txt plus the inventory itself. It writes Solar-Render.zip with checksums and omits the large gallery, personal requests, generated outputs and build caches. A ZIP can be unpacked without Git. Keep a pristine copy to share.

## GitHub catalog and legacy tools

The following workflows and batch commands have their own quality settings. For the unified local command use the examples above.

For an eye-level reconstruction of the 1997 lava falls on Io, open [Pillan ground view](https://github.com/TiLe08/Solar-Render/actions/workflows/pillan-ground.yml). For the earlier June scenario with a high overlook, use [Pillan Patera](https://github.com/TiLe08/Solar-Render/actions/workflows/pillan.yml). The [model guide](pillan/README.md) explains the Galileo observations, thermal model, ballistic dust and uncertain local relief.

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
python cloud.py --scene Starter --quality Preview
python run.py --file examples/starter.json --inspect-sky
python run.py --prompt "Hili count=24" --width 640 --spp 1 --out proofs
python run.py --prompt "Apollo 17" --width 1600 --spp 4 --strict --out finals
```

All examples use cached scientific inputs. To use a new location or epoch, write a scene JSON and pass `--file requests/scene.json --online` to run.py. This sends target IDs, locations and times to JPL Horizons and may retrieve regional height data from NASA or PDS when requested. Use `--resolve` for syntax and job expansion or `--inspect-sky` for a geometry check without compiling or rendering. Frame margins describe the enclosing angular disk before terrain or atmospheric effects. A negative margin indicates possible cropping. The sky check does not validate terrain availability.

Rerun an identical job in the same output directory to reuse completed, hash-verified PNGs. Read batch.json for failures. Use a fresh directory for a different batch.

## What the images can establish

Hili and Mahilani use Voyager-derived relative surface colors. Their local relief and plume appearance are simulated. The Moon and Mars examples include measured elevation products with interpolation and modeled sub-grid relief. The other examples have illustrative ground. Use `--strict` to require an elevation raster. It cannot certify subpixel details, atmosphere, colors, radiometry or the visibility of objects behind local terrain.

Read [Science and data guide](SCIENCE.md) for source credits, coordinate systems, limitations and extending coverage. These images are reconstructions.

## Surface detail

The renderer now places solid boulders, gravel and chips on the near terrain, with shadows and varying dust coverage. Set `fragment_density` in scene JSON between 0 and 4. Set it to 0 for a comparison without these objects. Both the choice of density and all small-scale locations are model assumptions. See [science notes](SCIENCE.md) for the longitude fix and changes to the example scenes.

For the 3840 × 2400 Dis Mons view of Jupiter, use [the dedicated Io reconstruction](dis_mons/README.md). It has a separate data preparation step. The general Io catalog preset is a different location.

For Jupiter above the mountain, [the two-profile comparison](dis_mons/README.md#jupiter-just-above-the-summit) renders both a sharp illustrative summit and a wider reconstruction at the same camera. It saves the measured pixel gap and a height sensitivity table alongside each image. The general framing report now checks the projected body using its pole and both radii when available.

## Ancient Earth

The optional [Givetian riverbank renderer](devonian/README.md) models one possible evening around 386 million years ago. It adds orbital scenarios beyond ephemeris coverage, atmospheric disk compression, a terrain clearance scan and a PNG contrast check. Rendering the 3D vegetation, gravel and water needs the Embree 4 CPU runtime. The catalog workflow and its dependencies are unchanged.


[The Zanclean flood at Noto](zanclean/README.md) combines a published slope map and seismic transect with a hypothetical exposed canyon and a gravity-driven cascade. See the [rendered frames, technical report and geometry checks](https://github.com/TiLe08/Solar-Render/tree/main/reconstructions) for both ancient Earth scenes.

[Hadean summit and cloud sea](hadean/README.md) compares a thick post-impact atmosphere with an explicitly speculative lower column. The optional renderer solves a station against a refracted lunar limb, integrates a cloud layer and checks the developed images.

## Black hole optics

[The Last Sky](last-sky/README.md) traces light to a camera falling through the event horizon of a nonrotating black hole. Run `bash last-sky/make.sh preview` to check the ring geometry and render a still from inside the horizon. The optional film follows the descent and turns the camera sideways as the sky narrows to a band. The background galaxy and score are synthetic.

[One giant, two images](lensing/README.md) traces a finite stellar photosphere around a hypothetical Schwarzschild lens. Run `python -m lensing.render preview` to see the ring and separated images of TIC 147346546. The extension also renders full-resolution stills and a ten-second camera pass.

## Expedition

The [Expedition extension](expedition/README.md) adds five offline views, including Enceladus with four emitting fractures, Titan in backlight, Uranus over Miranda, glacial terrain on Pluto and a false-color solar arcade. See the [viewpoint notes](expedition/Viewpoints.md) for sources and assumptions. Install `expedition/requirements.txt` and run `python expedition/render.py Enceladus --width 800` to preview the south polar plumes.

## Galaxies and strong gravitational lensing

The [cluster lens toolkit](toolkit/cluster_lens/README.md) traces extended galaxies, solves for multiple quasar images and predicts their magnifications and relative arrival times. Its [supercluster example](projects/supercluster/scene.json) uses a synthetic cluster core with an observationally motivated angular scale. It runs offline as an optional module.
