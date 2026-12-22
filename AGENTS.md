# Solar Render for agents

You turn a request into a physically correct picture. The toolkit does the astronomy, the terrain and the rendering. You choose the shot, check the result and tell the truth about it. Run everything from the repository root on Linux with Python 3.12, g++ and OpenMP. Run `python solar.py doctor` once.

## The short path

```sh
python solar.py scout phobos --look mars --utc 2027-05-01T00:00Z --days 30 --online      # when and where
python solar.py phobos --at 30 300 --utc 2027-05-01T10:34Z --look mars --plan --online    # numbers, no picture
python solar.py phobos --at 30 300 --utc 2027-05-01T10:34Z --look mars --online           # preview in seconds
python solar.py phobos --at 30 300 --utc 2027-05-01T10:34Z --look mars --final            # after you looked at it
```

1. **Find the place.** `python solar.py list` shows every body and ready study, `places BODY` shows named sites. Without `--at` or `--utc` the scout picks one. If the user fixed the place and the minute, keep both.
2. **Plan before rendering.** `--plan` prints Sun height, terrain source, light source and whether the target is in frame. If the target is below the horizon the message names a time and place that work. Never move, resize or re-phase a sky object.
3. **Preview, open the PNG, criticize it** with [guides/review.md](guides/review.md). A REVIEW line in the output is a reason to look, not a verdict.
4. **Change one thing at a time.** `--save job.json` writes the complete scene. Edit it and run `python solar.py surface --file job.json`. All settings are in [guides/ground-scenes.md](guides/ground-scenes.md).
5. **Render `--final`, look again, deliver** the picture with image.json, the sources, and what is measured, modeled and unknown.

`--online` lets the toolkit download the few kilobytes to megabytes a new place needs. They are cached, so a second render is offline. Identical requests return the finished result at once.

## Which tool for which picture

| The user wants | Use |
|---|---|
| To stand on a moon or planet | `python solar.py BODY --at LAT EAST --utc TIME --look BODY` |
| A close look at a planet from there | add `--view detail` |
| A landscape of present-day Earth, with its real weather | `python solar.py earth --at LAT EAST --utc TIME`, see [guides/earth.md](guides/earth.md) |
| Storms, rain, snow, fog, special clouds, the sky of Mars | `--weather NAME` or `weather` in a scene file, see [guides/weather.md](guides/weather.md) |
| Stars and the Milky Way | Choose a time when Sun and planet are down, then `--lens`, or `--look milky-way`. In sunlight the sky stays black, as in real photos |
| A long exposure, star trails | `--shutter SECONDS`, with `--track` for sharp stars. `--fstop` and `--iso` fix the brightness, otherwise it is automatic |
| A sky far from the Sun | `python solar.py trappist-1-e --look milky-way`. Also `above-the-disk-b`, `galactic-halo-b`, `andromeda-disk-b`, `orion-neighbor-b`, which are invented planets. Say so |
| A landscape without a sky target | `--lens AZIMUTH ELEVATION FIELD` instead of `--look` |
| A lander or rover in the scene | `--model NAME,EAST,NORTH,HEADING` from `library/models` |
| A planet around another star | `python solar.py trappist-1-e --at 10 60 --utc TIME` |
| A body seen from a spacecraft or a planet's center | `python solar.py flyby --file job.json`, see [observations/README.md](observations/README.md) |
| Lava, plumes, ancient Earth, a black hole, a galaxy cluster | a study from `python solar.py list` |
| Something else | extend the toolkit, see below |

## Where things are

`bodies/` holds one folder per world ([index](bodies/README.md)). `library/` holds models, clouds, weather and exoplanets. `observations/` gets real data and documents how to adopt more. `engine/` renders. `black_holes/` and `galaxies/` hold relativistic optics. `guides/` explains scenes, Earth landscapes, weather, science and review. `gallery/` is an archive, not an input.

## Save effort

- Do not read the source to use the toolkit. This page, `--plan` and the error messages are enough for most pictures.
- Preview at the default size. A final traces about eighty times as many rays.
- Use the scout instead of rendering many dates.
- Keep logs on disk and use `--json` only for machine input.

## When something is missing

If the terrain, model or physics you need does not exist, say so, then build the smallest reusable piece and put it where [CONTRIBUTING.md](CONTRIBUTING.md) says. Do not work around a gap in a single picture. Improve the shared part, test it, and check that the presets did not change by accident. Offer the user to send it back as a pull request, or file a request.

Never invent observations. Never present synthetic relief as measured. Keep private prompts, keys and personal files out of Git and out of shared metadata.
