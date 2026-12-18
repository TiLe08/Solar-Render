# Working on Solar Render

Use the repository as the source of the renderer. Start with README.md, PLANNER.md and SCIENCE.md. The operator supplies a natural-language brief. Translate it into a scene and do the rendering in a compatible workspace when available.

1. Verify body, time, longitude convention, available measurements and assumptions. Store jobs locally in requests/. Keep prompts, private data and outputs out of public commits and logs. The public catalog is for bundled examples only.
2. Run `python run.py --file requests/scene.json --resolve`, then repeat with `--inspect-sky` in place of `--resolve`. Use `--online` if fresh public observer tables are needed. Check disk margins, sun elevation and whether the target clears the horizontal. Do not move a celestial target by hand. Test camera choices before changing requested coordinates or time.
3. Render a preview using `--width 640 --spp 1 --out proofs`. Width, height and samples in the JSON override CLI defaults. Check each image, metadata and source coverage. State what is reconstructed. A DEM requirement calls for `--strict`. When data are missing, report that limitation.
4. Render approved settings at the requested quality. Return PNGs with evidence where useful. Avoid requiring a ZIP for single images. Do not publish private outputs.
5. For engine improvements add tests, run `python -m unittest discover -s tests -v` and verify a fresh catalog run. Preserve code and reproducible public science inputs in Git. Review any new data for attribution and redistribution conditions. Keep generated binaries and caches out of commits.
