# Ancient Earth reference images

| Scene | Full-size JPEG | Inputs and verification | Source |
| --- | --- | --- | --- |
| Zanclean overspill into Noto Canyon | [Noto.jpg](Noto.jpg) | [Noto.json](Noto.json) | [Canyon and water](../bodies/earth/zanclean/README.md) |
| Middle Devonian riverbank at dusk | [Bellvale-dusk.jpg](Bellvale-dusk.jpg) | [Bellvale-dusk.json](Bellvale-dusk.json) | [Riverbank and lunar sky](../bodies/earth/devonian/README.md) |

See [Noto-field-notes.pdf](Noto-field-notes.pdf) for the survey interpretation, sightline test, limits of the waterfall hypothesis and changes to the earlier scene.

## Original PNGs

The originals directory stores the lossless files in numbered pieces to fit the upload transport. The JPEGs are for convenient viewing on GitHub. From a checkout run the following in a directory where the new images should be written, adjusting the path to the script as needed.

```sh
python gallery/restore.py
```

The Python standard library is sufficient. The script checks sequence and SHA-256, accepts matching existing files and refuses to replace a different file of the same name. To restore one image add its stem as an argument. Rebuild the field notes from the folder containing both restored PNGs with `python reconstructions/report.py`. That optional step uses Pillow, NumPy, ReportLab and the Lora, DM Sans and DM Mono fonts if installed at the configured paths. The script can fall back to DejaVu.
