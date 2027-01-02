# Review a picture before you deliver it

Use this checklist for a flagged issue, a new visual effect or a specific visual request. For routine jobs, rely on the short result and the stored report. Check only the relevant section. The automatic checks cover file integrity, clipping, darkness and supported geometry tests. They cannot judge aesthetic quality.

**As a planetary scientist**

- Is this the right side of the planet, with the right tilt, phase and size? Compare `sub_east`, `sub_lat` and `phase` in plan.json with the picture.
- Do shadows on the ground, on rocks and on the disk agree on one Sun?
- Does the ground fit the body? Craters on old airless surfaces, none on Io, Europa or Titan. Rocks of plausible size and number.
- Is the terrain measured or synthetic here, and does the caption say so? `terrain.spacing_m` is the finest detail that is real.
- Are unmapped regions of a disk, such as the far side of Pluto or Triton's north, in view? They are filled with a flat color.

- On Earth: is the season right, does the skyline match the place, and are missing buildings mentioned? More in [earth.md](earth.md).

**As a physicist**

- Black sky and hard shadows without air. No Sun, planet or star visible from the ground of Venus or Titan.
- Is the brightness plausible for one exposure? A sunlit planet and a dark moon can not both be perfectly exposed.
- Are there stars above a sunlit landscape? Then the exposure is wrong. Say so if someone asks for both: one exposure can not show them.
- Galaxy portrait: any ring, hole or straight seam is a leftover of a foreground star or an image edge. Fix it in `galaxies/build.py`, never in the picture.
- Does a sky from another star or galaxy say what is measured and what is random? Is an invented planet called invented?
- In a long exposure, do trails circle the pole of that body, and do trails get shorter toward it?
- During an eclipse or at night, does `light.kind` name the source you expect?
- Clouds, haze, wind and light on Earth belong to one weather situation.
- Plumes, falling water and dust follow gravity and pressure of that body.

**As somebody who dislikes CGI**

- Repeated rocks, tiling patterns, straight terrain edges, visible polygons, noise at shadow borders. Raise `--quality`, change `seed`, or move the camera.
- Stones that hover, stand on a tip or lie evenly spaced, slopes as smooth as plaster, cracks that look drawn. Try another Sun height first, then the `surface` settings in [ground-scenes.md](ground-scenes.md).
- Everything equally sharp, equally bright or perfectly centered looks fake. Try a lower target, a longer lens or lower light.
- Very wide lenses stretch planets near the frame edge.

Fix what you find with the scene JSON, `python solar.py scout` or a change to the engine. Then look again. If the fix would help the next picture too, put it into the toolkit as [CONTRIBUTING.md](../CONTRIBUTING.md) describes.

Deliver the picture together with place, time and lens, the sources from image.json, what is measured, what is modeled, and what you could not verify.
