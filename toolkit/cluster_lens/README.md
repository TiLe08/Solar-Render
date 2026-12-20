# Galaxies and strong gravitational lensing

This optional CPU renderer traces background galaxies and a compact quasar through the same projected mass distribution. The foreground galaxies have their own light profiles. The synthetic example is a narrow view through the dense central cluster of a supercluster. It covers about 539 × 421 kpc at the lens, a fraction of the full network.

## Run

Use the repository root, Linux, Python 3.12 and g++ with OpenMP. Use an isolated environment. The base planetary renderer does not need these extra dependencies.

```bash
python -m pip install -r toolkit/cluster_lens/requirements.txt
bash toolkit/cluster_lens/build.sh
python -m unittest discover -s tests -p test_cluster_lens.py -v
python -m toolkit.cluster_lens.render --width 2048 --out proofs/cluster
python -m toolkit.cluster_lens.check proofs/cluster.json
python -m toolkit.cluster_lens.render --width 4096 --out proofs/final
python projects/supercluster/chart.py proofs/final
```

The PNG and companion JSON include the developed view and its numerical record. Add `--linear` to retain two float32 RGB arrays in relative flux per square arcsecond. The extended map precedes point sources and optics. The exposure includes points, camera blur, sky subtraction and noise. The 4096 × 3200 example needs about 300 MiB of extra disk for the arrays. The chart layout and interpretation are specific to the bundled geometry.

## New scenes

Copy [scene.json](../../projects/supercluster/scene.json) to a local working directory and pass its path with `--scene`. Use arcseconds from field center with x right and y down. Angles run clockwise from the x axis in radians. Change the source coordinates to explore caustic crossings. Inspect the JSON and rerun the winding test before reporting an image count. Look at a preview to check cropping. Changes in source location or halo parameters can change multiplicity sharply.

| Key | Values |
|---|---|
| halos | Rows of x, y, core and cut radii in kpc, velocity parameter in km/s |
| giants | Rows of x, y, luminosity relative to L*, angle and minor-to-major axis ratio |
| members, member_weights | Additional member count and optional host probabilities summing to one in giant order |
| tidal | External convergence and two shear components at the quasar redshift |
| quasar, quasar_mag | Unlensed x and y, then reference magnitude in the middle band |
| host | Half-light scale, axis ratio, angle, nominal magnitude and relative RGB |
| arcs | Source redshift, x, y, the five host fields and morphology |
| nearby | Same as arcs without redshift, rendered without lensing |
| stars | x, y, magnitude and RGB |

Choose disk, irregular or spheroid for galaxy morphology. Scale and magnitude refer to the smooth profile. Spiral arms, luminous knots, dust and finite stamp truncation affect the integrated light. The seeded background population is designed for the 94 arcsecond example. Widen its sampling bounds in light.py for wider fields.

## Physics and checks

Flat ΛCDM uses H₀ = 70 km/s/Mpc and Ωₘ = 0.3. Each spherical component has three-dimensional density σ²/(2πG) times the difference between 1/(r² + core²) and 1/(r² + cut²). Its total mass is πσ²(cut − core)/G. The sum of those masses includes the profiles to infinity and excludes the external field. It differs from a spherical overdensity mass such as M200. The cluster as a whole is asymmetric. Member velocity scales as L^0.25 and member radii as L^0.5. The extended environment enters as a local convergence and shear.

The C++ grid maps image angles to source angles by subtracting the reduced deflection scaled by the lens-to-source distance ratio for each source plane. Extended intensity is sampled directly, preserving surface brightness before convolution. Source structure is shared by all images. The point solver refines source residual minima and mass-center seeds with a separate analytic Python evaluation. Signed magnification is the reciprocal of the lens Jacobian determinant. Negative values indicate reversed parity. Observer delays use the geometric plus potential terms of the Fermat surface and the time-delay distance. Values are relative to the earliest identified image.

The checker compares finite differences of both potential and deflection against analytic derivatives. It counts signed windings around source positions on two grids, checks image locations and parities, and checks for a net degree of one. These finite checks can miss extremely close pairs or images outside the field. For a new geometry enlarge and refine the grids in model.py and check.py if needed. Images extremely close to a caustic require a finite-source treatment.

## Observational anchors and limitations

- [Schirmer et al. 2011](https://arxiv.org/abs/1102.4617) describe SCL2243−0935, its massive central cluster at z = 0.447 and a much more diffuse filament network. The example uses its redshift and approximate mass scale.
- [Sharon et al. 2020, Table 2 and section 4.3.37](https://doi.org/10.3847/1538-4365/ab5f13) give an effective Einstein radius of 23.1 arcseconds at source redshift 2. This was the calibration target. The code estimates area from pixels where the smaller eigenvalue is negative, including small disconnected regions. Matching this scalar does not constrain the detailed mass distribution.
- [Sharon et al. 2017](https://arxiv.org/abs/1609.08848) studied a different real cluster, SDSS J2222+2745, with a six-image quasar at z = 2.805. Only the source redshift and the concept of a resolved host are borrowed here.

The catalog, velocity parameters, member profiles, source placements and resulting nine-image alignment are fictional. Sources were deliberately selected near caustics. This is a rare configuration. The single-plane model omits line-of-sight lens coupling, microlensing, intrinsic variability and differential extinction. It does not predict the actual sky behind SCL2243. The steady-source approximation holds the quasar luminosity fixed across all model delays.

The display uses illustrative observer-frame colors and broad bands centered on 950, 720 and 510 nm mapped to red, green and blue. The virtual 2.4 m camera uses Fourier diffraction from an obstructed pupil, support vanes, pixel integration, jitter, photon noise, a read-noise approximation and a nonlinear stretch. Its counts and colors are illustrative. No individual instrument throughput, measured spectra or calibrated exposure is assumed. The unresolved points show a telescope response. Their apparent disks do not resolve the quasar.
