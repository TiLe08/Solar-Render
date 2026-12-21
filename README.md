# Solar Render

A numerical CPU renderer for ground-level planetary reconstructions. Python resolves ephemerides and projects orbital data. A C++ renderer traces the surface, sky disks and plumes. Each image has a JSON file with its sources, camera, geometry and assumptions.

## Render in your browser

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

## A new scene from natural language

Give the brief to a coding assistant with this repository. It can use [the scene guide](PLANNER.md) and [the development workflow](AGENTS.md) to check data coverage, write scene JSON in its workspace, inspect the framing and render. The command-line text matcher only recognizes named presets and a few controls. For detailed requests use explicit JSON. A GitHub connection does not give the renderer a language model.

## Run in a Linux environment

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


[The Zanclean flood at Noto](zanclean/README.md) combines a published slope map and seismic transect with a hypothetical exposed canyon and a gravity-driven cascade. See the [rendered frames, technical report and geometry checks](reconstructions/README.md) for both ancient Earth scenes.

[Hadean summit and cloud sea](hadean/README.md) compares a thick post-impact atmosphere with an explicitly speculative lower column. The optional renderer solves a station against a refracted lunar limb, integrates a cloud layer and checks the developed images.

## Black hole optics

[The Last Sky](last-sky/README.md) traces light to a camera falling through the event horizon of a nonrotating black hole. Run `bash last-sky/make.sh preview` to check the ring geometry and render a still from inside the horizon. The optional film follows the descent and turns the camera sideways as the sky narrows to a band. The background galaxy and score are synthetic.

[One giant, two images](lensing/README.md) traces a finite stellar photosphere around a hypothetical Schwarzschild lens. Run `python -m lensing.render preview` to see the ring and separated images of TIC 147346546. The extension also renders full-resolution stills and a ten-second camera pass.

## Expedition

The [Expedition extension](expedition/README.md) adds five offline views, including Enceladus with four emitting fractures, Titan in backlight, Uranus over Miranda, glacial terrain on Pluto and a false-color solar arcade. See the [viewpoint notes](expedition/Viewpoints.md) for sources and assumptions. Install `expedition/requirements.txt` and run `python expedition/render.py Enceladus --width 800` to preview the south polar plumes.

## Galaxies and strong gravitational lensing

The [cluster lens toolkit](toolkit/cluster_lens/README.md) traces extended galaxies, solves for multiple quasar images and predicts their magnifications and relative arrival times. Its [supercluster example](projects/supercluster/scene.json) uses a synthetic cluster core with an observationally motivated angular scale. It runs offline as an optional module.
