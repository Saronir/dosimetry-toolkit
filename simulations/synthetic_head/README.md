# A synthetic linac for engine tests

This example lets you test the source, field definition, coordinate signs, transport, scoring and readback independently. It runs locally with no DICOM, patient, TPS or manufacturer inputs. The synthetic photon source replaces the electron gun, target and upstream beam shaping. The head is static. It is deliberately uncommissioned.

## Get a first result

Run all commands from the root of the unpacked toolkit. Use Python 3.10 or newer. The base installation needs NumPy and Matplotlib.

```bash
conda activate dosimetry
python -m pip install -e .
python -m dosimetry head --out results/geometry --save-rays
```

Inspect `results/geometry/head.png`. The three most useful inputs are the [editable JSON](model.json), the [open field](open/model.egsinp) and the [asymmetric MLC field](stair/model.egsinp). The preview samples the source and counts rays that miss every tungsten component. It does not transport particles or write dose.

![Nominal geometry](head.png)

## Run EGSnrc

In your configured EGSnrc shell check the application and PEGS file. If the source directory is present but the executable has not been built, compile it with `(cd "$EGS_HOME/egs_app" && make)`. See the [EGSnrc project](https://github.com/nrc-cnrc/EGSnrc) for installation. The Python environment and the EGSnrc shell setup are independent.

```bash
command -v egs_app
ls "$HEN_HOUSE/pegs4/data/700icru.pegs4dat"
python -m dosimetry head --case open --histories 100000 --run --out results/first_field
python -m dosimetry head --workers 5 --histories 100000 --run --out results/all_fields
```

The runner stages each generated deck in an isolated temporary `EGS_HOME` on Linux and invokes `egs_app -i model -p 700icru`. It leaves your user-code directory untouched. The default is one worker. Five workers run the five fields concurrently. This does not split an individual shower or field. Each field uses the same photon model and its own RANMAR seed pair. Reusing the same first seed reproduces the stream for a given field. Histories are **per field** and must be a multiple of ten.

Keep each output directory new. A failure keeps the individual engine logs in the result folder. A completed job requires an engine success marker, the requested histories and seeds, matching source normalization, three expected media, matching cutoffs, a consistent water grid and nonzero deposition. The reader targets the egs_app log format used in [verification](VERIFICATION.md). A different EGSnrc release can require a log parser adjustment. Check the retained log before accepting a score.

For a stronger test with stock Linux EGSnrc libraries and g++, run both seeds below. The optional geometry check queries the actual compiled EGSnrc geometry before shower transport. Omit `--check-geometry` if your system lacks the C++ headers or shared library. The rest of the transport test still runs.

```bash
python -m dosimetry head --run --workers 5 --seed 1802 --histories 3000000 \
    --check-geometry --out results/seed-1802
python -m dosimetry head --run --workers 5 --seed 8127 --histories 3000000 \
    --compare-to results/seed-1802 --out results/seed-8127
```

Reopen the results at any time, including on a computer without EGSnrc. For the separately supplied results archive, use its two extracted directories in place of the paths below. Add `--case open` when checking just one field.

```bash
python -m dosimetry head-check results/seed-1802
python -m dosimetry head-check results/seed-1802 --repeat results/seed-8127
```

The checker recreates each requested deck, checks the deck and score digests, parses the saved engine log and reads the score. The repeat comparison also checks the executable and PEGS file digests, model equality and different seed pairs. File hashes check for accidental changes. They do not establish the physical accuracy of a model.

## Model and coordinates

Input dimensions use mm. The exporter converts geometry to cm for EGSnrc. The central ray travels along **+z**. The water entrance is at z = 0, the focal plane at −SSD, and the isocentre at SAD − SSD. Component z ranges in the JSON are distances **from the source**. The transverse origin is on the beam axis, x increases to the right, y increases upward in the plots, and positive collimator angle rotates +x toward +y. These local conventions have no patient registration.

| Component | Default |
|---|---|
| Photon source | Uniform disc of radius 0.6 mm, centred at z = −1000 mm |
| Energy distribution | Synthetic photon-number histogram from 0.05 to 6 MeV, mean 1.7155 MeV, uniform energy within each bin |
| Target for direction sampling | 160 × 160 mm square in the isocentre plane, shared by all fields |
| Primary collimator | 100–200 mm downstream, tungsten annulus with a focused air cone of radius 90 mm at isocentre |
| Y jaws | 290–350 mm downstream |
| X jaws | 370–430 mm downstream |
| MLC | 480–540 mm downstream, 40 pairs of 5 mm projected width |
| Phantom | 245 × 245 × 200 mm water, 49 × 49 × 40 voxels of 5 mm on each axis |
| Transport | egs_app with 700icru, air, tungsten and water. ECUT 0.700 MeV total, PCUT 0.010 MeV, exact boundary crossing, Rayleigh off |

The photon-number spectrum is the toolkit's original illustrative histogram. No spectral or angular fit to a clinical beam was used. A source point and target point define the emitted direction. A uniform target-area draw receives the solid-angle weight `A cos(θ) / r²`, with A the target area and r the distance between the two points. Off-axis fluence is therefore weighted. The material head performs the collimation. The primary, X jaws, Y jaws and MLC all have finite thickness. The coordinate of an ideal edge at distance d is its projected value times d/SAD.

The jaw and MLC sides lie in planes through the nominal focal centre. The EGSnrc implementation uses intersecting planes clipped by finite blocks. Row and tip subdivisions produce air inside a row's opening and tungsten outside it. Closed tips meet with no machining gap. The fully closed field uses a solid block. The model omits leaf rounding, tongue and groove, interleaf gaps, an explicit flattening filter, a monitor chamber and any mechanical motion. Photon and electron interactions in the components and phantom are handled by EGSnrc when `--run` is used.

| Case | Intended check | Nominal aperture |
|---|---|---:|
| `open` | Symmetry and central depth curve | 100 cm² |
| `offset` | Shift to (+20, −10) mm from asymmetric jaws | 36 cm² |
| `stair` | Leaf bank order and five off-centre steps | 32.25 cm² |
| `rotated` | Same opening after a +90° collimator rotation | 32.25 cm² |
| `closed` | No unobstructed geometric path. Material transport can still score dose | 0 cm² |

To change a field, copy `model.json` to a local work file, edit one or more named cases, and pass `--model my_head.json`. Keep the five case keys. Jaw order is [x lower, x upper, y lower, y upper]. Each tip pair is [lower x, upper x] in increasing y-row order. All values are signed isocentre coordinates. Each row requires one pair and two adjacent edges. The validation checks ordered layers, dimensions, source support, spectrum, leaf crossing and grid limits. If you edit the stepped field, update its rotated counterpart too before interpreting their correlation.

## Source export for another engine

`--save-rays` creates `primaries.npz` for a separate transport implementation. The separate `--rays` count defaults to 100,000. All histories are photons before collimation. The arrays are a NumPy sample independent of EGSnrc's RNG. They reproduce the source prescription statistically. The primary masks are a check on straight-line geometry. **Do not discard blocked primaries when simulating the material head**, since those histories can still contribute through scatter and transmission.

| Array | Meaning |
|---|---|
| `origin_mm` | N × 3 starting positions in the water entrance coordinate system |
| `direction` | N × 3 unit directions |
| `target_xy_mm` | N × 2 sampled target coordinates at isocentre |
| `energy_MeV` | Photon energies |
| `weight_sr` | Solid-angle sampling weights |
| `clear_FIELD` | One Boolean per ray for each selected field, true when the line misses all tungsten |

The geometric calculation projects both faces of each block back to isocentre and checks every intervening MLC row. For the point-source reference, unweighted target acceptance should match the exact jaw-clipped area divided by target area. The six-standard-error check is a sampling diagnostic. The optional C++ check independently calls EGSnrc boundary tracking for each finite-spot ray. A disagreement stops the job before transport.

## Viewer and scores

To inspect a static field in the existing viewer, use the pre-generated XML and CSV files.

```bash
cmake -S tools/linac-viewer -B tools/linac-viewer/build -DCMAKE_BUILD_TYPE=Release
cmake --build tools/linac-viewer/build --parallel 2
F=simulations/synthetic_head/rotated
tools/linac-viewer/build/linac-viewer "$F/machine.xml" "$F/delivery.csv" --rotate --frame 1
```

The two CSV frames repeat one static aperture and use a single arbitrary MU for visualization only. The viewer XML uses one combined jaw envelope. The separate jaw layers, primary collimator and material transport reside in the EGSnrc deck. For a 3D geometry inspection use `egs_view` on the deck if you have it installed.

The native water scores preserve EGSnrc dose per source fluence. There is no conversion to Gy/MU. The Python reader orders arrays as [z,y,x]. The main plot uses the same colour scale for all cases, normalized to the open field's central mean in the displayed slab. If open is absent, it uses the largest displayed slab pixel. Maps average the depth bins with centres from 20 mm up to but excluding 50 mm, or all bins for a shallower fixture. The central region uses centres with absolute x and y at most 10 mm, a 25 × 25 mm region at default resolution. Profiles use the same y strip. A low-statistics closed field may yield no usable signal.

`depth.csv` gives the central mean and a conservative error estimate obtained by averaging the voxel absolute standard errors under perfect positive correlation. Voxel covariance is unavailable. The plotted ratios do not propagate denominator uncertainty. `profile.csv` provides the unnormalized transverse mean and the plotted ratio. `water.json` lists centroids, high-voxel uncertainties, rotation tests and the closed/open central ratio. The batch progress columns of the generic egs_app executable can show zero while the separate dose scoring object accumulates energy. Check the final score and its uncertainties.

### Technical references

- [EGSnrc collimated source](https://nrc-cnrc.github.io/EGSnrc/doc/pirs898/classEGS__CollimatedSource.html)
- [Cone stacks](https://nrc-cnrc.github.io/EGSnrc/doc/pirs898/classEGS__ConeStack.html) and [intersecting planes](https://nrc-cnrc.github.io/EGSnrc/doc/pirs898/classEGS__IPlanes.html)
- [EGSnrc dose scoring](https://nrc-cnrc.github.io/EGSnrc/doc/pirs898/classEGS__DoseScoring.html)
- [Pinned EGSnrc source used for the tests](https://github.com/nrc-cnrc/EGSnrc/tree/bd49a47aae3938f49f4100b8e018091861408b19)
