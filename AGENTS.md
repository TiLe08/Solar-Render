# Solar Render

Run from the root with Linux, Python 3.12, g++ and OpenMP. Try `python solar.py doctor` once. For missing Python packages install requirements.txt in a venv, plus SciPy for most studies.

1. Translate the brief into a recipe with `python solar.py list`. Keep explicit place, time and physics fixed. Use `python solar.py hili --target neptune` for example. Preview is the default. One command plans, renders, checks and caches. Read only the relevant guide for variations.
2. Custom ground view → `python solar.py surface --file requests/job.json` ([format](PLANNER.md)). Spacecraft or disk → `python solar.py flyby --file requests/job.json` ([format](OBSERVATIONS.md)). Use `--strict` for terrain requiring elevations. Use `--online` for appropriate public lookups. Keep prompts and private work out of Git.
3. Inspect the PNG and any REVIEW flags. Check scale, phase, shadows, terrain, clipping, texture repetition, source coverage and requested subjects. Adjust optics before changing a flexible site or time. Never move a sky object by hand. Recheck after changes.
4. Repeat with `--final` and inspect again. Deliver the PNG, evidence JSON, viewpoint and key assumptions. Label synthetic detail, hypothetical alignments and false color. If evidence or physics is missing, explain the gap or extend and test the engine. Never invent observations.

Keep logs on disk. Use `--plan` for a geometry check and `--json` only for machine input. Run the tests in [README.md](README.md) after code changes. Keep bundle.txt limited to public runtime files and tests.
