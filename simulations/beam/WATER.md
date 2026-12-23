# TrueBeam 6X water validation

Use `water-study` to test the static [TrueBeam source and head](TRUEBEAM.md) in a 300 × 300 × 300 mm water tank at 1000 mm SSD. The study scores energy deposited in liquid water. It also tracks lateral charged-particle crossings. The detector-volume and source-visibility calculations run separately after transport.

Research only. The source lacks primary identifiers. The focused head has approximate dimensions, rectangular leaves and simplified material detail. A run without measured scans cannot establish agreement with a linac. No clinical tolerances, chamber corrections or absolute dose calibration are inferred.

See the [water benchmark guide](WATER_BENCHMARK.md) for the six input pairs, multiple-file examples, transport controls and automatic efficiency plots.

## Run with an existing A19 study

In the dosimetry environment, source the EGSnrc installation used for the matched study. The private scorer needs the EGSnrc source tree and plugins, a C++ compiler, the configured Fortran compiler and Make. The command builds an isolated copy under `/tmp` and leaves the installed user codes unchanged.

```bash
export PYTHONPATH="$PWD/src"
phsp=../phase_space/TrueBeam/6X/Varian_TrueBeam6MV_02.IAEAphsp

python -m dosimetry water-study --truebeam "$phsp" \
    --match results/a19-6x/summary.json \
    --records 5000000 --repeats 8 --workers 4 \
    --run --out results/water-6x
```

`--match` checks both source hashes and the recorded head, coordinates and SSD. It inherits the jaw and leaf positions, reference cube size and starting offset. If the A19 results are elsewhere, use their actual summary path. Without this option, the defaults are a 100 × 100 mm centered jaw opening, 60 parked leaf pairs, a 4 mm cube and offset 1. Standalone fields accept `--jaws-mm X1 X2 Y1 Y2` and `--leaves tips.json` in the same convention as `a19-study`. Use a fresh output directory for each field. Check the orientation and sign with an asymmetric test before interpreting asymmetric scans.

Eight jobs of five million records span the same 40 million records as four jobs of ten million starting at the same offset. The new seeds start at (11011, 9373). The two studies share upstream records and must not be pooled as independent samples. Jobs within the water study use disjoint slices. The default without explicit counts is eight jobs of one million. Use at least two jobs, at least 1,000 records per job in multiples of 100, and keep the requested jobs within the available records of each source part. Repeats are per part. There is no recycling.

Omit `--run` to stage decks and the collimator drawing. Temporary source pairs are created when transport begins. Four concurrent five-million-record jobs require about 500 MB of scratch space just for these pairs. Broad-volume transport uses the same source transformation, head materials, cutoffs and physics settings as the chamber study, with analogue transport by default. Use `--split 4` or `--xcse 4` independently or together to enable directional incident-photon splitting and local water XCSE. Keep all original source pairs until the jobs finish.

```bash
python -m dosimetry water-study --resume --workers 4 --out results/water-6x
python -m dosimetry water-study --analyze --out results/water-6x \
    --depths-mm 15 30 50 100 150 200 250 --width-mm 6 --slab-mm 4 \
    --report results/water-6x/narrow-strips
```

`--resume` verifies completed jobs and runs missing slices. `--analyze` verifies the decks, logs, engine metadata, seeds, records and job hashes and needs only the toolkit and study directory. Supply analysis options again for either command. A custom `--report` preserves earlier plots. Changing the aperture, grid or source requires new transport.

## Read the reports

The default destination is `OUT/report` without reference data and `OUT/comparison` with scans. `OUT/collimation.png` shows the aperture at 100 cm. Results include the following.

| Files | Quantities |
| --- | --- |
| `pdd.png`, `pdd.csv` | Full central-axis percent depth dose, buildup view, Gy per input record and uncertainties |
| `normalization.png`, `normalization.csv`, `pdd_sampled.csv` | Peak resampling, separate versus shared X/Y normalization and legacy sampled-maximum PDD |
| `profiles.png`, `profiles.csv` | Full X and Y profiles at 15, 50, 100, 150, 200 and 250 mm by default |
| `field_metrics.csv` | Left and right 20%, 50%, 80% edge positions, FWHM, 80–20% penumbras and available reference differences |
| `xy_difference.csv`, `residuals.png`, `comparison.csv` | X minus Y with paired uncertainty, or MC minus reference residual plots and point comparisons when supplied |
| `diagnostics.png`, `lcpe.csv`, `currents.csv` | Edge clearances, signed lateral energy transport and statistical flags |
| `volume_averaging.csv` | Water dose ratio for the reference cube and the A19 collecting-volume shape |
| `source_visibility.png`, `occlusion.csv` | Apparent source map, central and off-axis geometric obstruction, sensitivity to core radius |
| `summary.json` | Provenance, settings, sampled peak, PDD at 100 mm, diagnostics, comparison statistics and warnings |

The default grid is 2 mm in each dimension with a central voxel in X and Y and partial outer voxels. `--pitch-mm` and `--dz-mm` each accept 1, 2, 3, 4 or 5. The 2 mm grid gives 150 depth bins centered at 1, 3, …, 299 mm and 151 lateral bins per axis. Depth zero is the phantom surface. Depths refer to water, not distance from the target. The downstream tank boundary has limited backscatter.

The PDD averages a 10 mm square at each depth. Each profile averages over a 10 mm transverse strip and an 8 mm depth slab. `--width-mm` sets the square side and cross-strip width. `--slab-mm` sets the full slab thickness. Weights use actual intersected voxel volumes. The grid has finite resolution even for fractional intersections. Reduce the widths when studying steep gradients or small fields. Check convergence with a finer grid and increased statistics. The defaults suit the initial 10 × 10 cm geometry.

PDD normalization uses a local quadratic fit to pooled buildup dose. It searches 5–45 mm on a 0.25 mm evaluation grid, with tricube weights extending 13 mm on each side. This grid interpolates the fit and does not improve physical resolution. Raw voxel values can exceed 100%. The fit is specific to this research setup. Inspect the raw peak, fitted peak, boundary warning and the histogram of resampled peak depths. Whole jobs are resampled 1,500 times within input parts. Each draw selects a new fitted peak and uses its height to normalize the resampled PDD. The percentile interval reflects sampling only. The fitted and sampled peak selection excesses estimate how much larger a reselected peak is than a peak evaluated at the original fixed location. No bias correction is applied. If the fit lacks support the report falls back to the sampled peak and marks the uncertainty as conditional.

The X and Y profiles at a depth share the same square central dose over the profile slab. The individual central strips can differ from 100%. Paired propagation uses whole-job fluctuations, retaining the covariance of the strips and their common denominator. `normalization.csv` compares the X minus Y mean at absolute offsets 10–40 mm using individual central strips and the shared square. Interpret this fixed band in the context of the field size. Use `--analyze` with a new `--report` folder to update an existing v1 study without new transport.

With fewer than two contributing jobs at a point or its anchor, normalized uncertainty is withheld and that point is excluded from comparison statistics. Zero-deposit slices remain in the denominator. The original source history grouping, latent source variance, model errors and measurement uncertainty are outside these estimates. Source markers every 100 records validate the reader count. The uncertainty units here are whole jobs.

The code uses unique linear crossings relative to CAX. Missing or ambiguous crossings remain empty. An empty anchor, less than half of jobs contributing at CAX, or a relative CAX SE over 10% withholds that axis from the profile clearance screen. The 5% peak warning and 10% profile flag are software diagnostics. They are not acceptance criteria.

## Compare normalized scans

The existing [scan format](README.md) accepts `pdd`, `profile_x` and `profile_y`. The included scans are fabricated and useful only for exercising the import path.

```bash
python -m dosimetry water-study --analyze --out results/water-6x \
    --beam simulations/beam/synthetic.json --scans simulations/beam/scans.csv \
    --report results/water-6x/demo-comparison
```

For measurements, substitute your own beam metadata and normalized scan CSV. Match machine ID, beam ID, field size at the surface, flattened mode, liquid water and 1000 mm SSD. For shaped or asymmetric apertures supply matching `setup.jaws_mm` and `setup.tips_mm` in the scan metadata. The reader accepts the existing photon beam JSON and uses only its identity, provenance and setup here. The CSV header is

```csv
machine_id,beam_id,kind,field_x_mm,field_y_mm,depth_mm,position_mm,value
```

For PDD use position zero and include the peak at 100%. For each profile supply both sides and CAX at 100%. Only matching field sizes are used. Profile scan depths are added automatically. Adjust the slab if it would cross the surface or distal wall. Output factors are ignored. The residual sign is MC minus reference in percentage points. The MC is interpolated inside sampled centers, with each job interpolated before uncertainty propagation. Out-of-range points have an explicit status. Inspect spatial sampling before interpreting a reference penumbra.

`--export-grid` also writes `water.3ddose` and `grid.json`. The axes are in cm, with the surface at z = −10 cm and depth 100 mm at z = 0. The grid contains Gy per sampled phase-space record and fractional SE. Zero-score voxels use 1 as the relative-uncertainty sentinel. Only a matching conventional reference setup with comparator metadata can produce a grid bound for `beam-reference`. That separate command requires an independent calibration record to scale to Gy/MU.

## Three separate physics checks

1. **Lateral charged-particle equilibrium.** The default 12 mm radius is a nominal flattened 6 MV example from [AAPM TG-155](https://doi.org/10.1002/mp.15030), Table II. Use an independently determined `--tpr2010` fraction or `--dd10x` photon-only percentage to apply [Eqs. 7 and 8](https://discovery.ucl.ac.uk/id/eprint/10161409/1/TG-155-Final.pdf#page=13). The two estimates in cm are 8.369 × TPR₂₀,₁₀ − 4.382 and 0.07797 × %dd(10)ₓ − 4.112. Never substitute the mixed-beam PDD at 100 mm. Compare that radius with the nearest projected obstruction, including off-axis leaf notches, and the nearest resolved X/Y half-height edge. The report screens CAX, the PDD square, the cube and a conservative bounding rectangle around the complete modeled A19 body including its rear assembly. A 100 mm symmetric opening projects to 110 mm at 100 mm depth. This gives 55 mm clearance at the center before accounting for detector size.

   The native scorer records electron and positron kinetic energy at lateral voxel transitions through columns one, three and five voxels wide, centered at CAX. It excludes the end caps. For each approximately 10 mm depth band inspect individual faces, each axis and all four sides. The balance is (outgoing − incoming) / (outgoing + incoming). Positive means net outward kinetic energy. Fewer than ten crossings in either direction, fewer than four contributing jobs or a degenerate error estimate yields `sparse`. Flags beyond ±2 SE are exploratory and unadjusted for multiple comparisons. Opposing faces can cancel. Neither equal net energy nor a large edge clearance proves local equilibrium of particle spectra and directions.

2. **Partial source occlusion.** Forward photons passing within 10 mm of CAX at the uncollimated SAD plane are back-projected to the target plane in 0.05 mm bins. The code re-aims these apparent origins at each point and checks both faces of the focused jaws, both MLC faces and every crossed leaf boundary. The main estimate uses a 2 mm radial core, with 1 and 3 mm sensitivity columns. The fraction counts geometrically blocked photon origins. Fewer than 100 core photons gives an insufficient-sample flag. A blocked fraction between zero and one on CAX indicates partial visibility of the **sampled proxy**. Off-axis obstruction in the penumbra is expected. The source lacks primary labels, can contain scatter, and the core selection excludes the halo. These fractions cannot identify an exact focal spot or an absolute output loss. They never filter the transported records.

3. **Detector volume averaging.** The same water voxels are integrated over the reference cube and the air-space shape of the modeled A19 at each fully contained depth and at 100 mm. The mask follows the chamber axis along +X, includes the rounded nose and excludes the collector. The ratio uses paired jobs. Voxel overlap is approximate. The water-only ratio excludes wall, collector and gas perturbations and cannot replace the matched chamber calculation.

## Reproduce the software checks

```bash
python -m pytest -q tests/test_water_study.py
DOSIMETRY_TEST_CHAMBER=1 python -m pytest -q tests/test_water_study.py
```

The native test uses a generated mixed-particle IAEA fixture, compares every water voxel against a simultaneous stock EGSnrc dose scorer, checks charged-particle crossings, removes the fixture and exercises offline analysis. No vendor phase-space data are redistributed.
