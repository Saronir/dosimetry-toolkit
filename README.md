# Dosimetry Toolkit v0.8.0

## TrueBeam 6X water validation

Run [water-study](simulations/beam/WATER.md) to score a 30 cm water tank through the same static jaws and MLC. It exports a full PDD, X and Y profiles at six depths, paired uncertainty estimates and optional comparisons to normalized scans. Separate diagnostics cover lateral charged-particle transport, geometric source visibility and water averaging over the A19 cavity.

See the [water benchmark guide](simulations/beam/WATER_BENCHMARK.md) for all six IAEA files, shared X/Y normalization, peak estimation and paired comparisons of analogue transport, directional splitting, regional XCSE and their combination.

## TrueBeam 6X phase space

See the [TrueBeam 6X setup and run guide](simulations/beam/TRUEBEAM.md) for the paired IAEA downloads, a static jaw and 60-pair MLC model, and matched A19 scoring. The research model reports Gy per phase-space record and approximate uncertainties from disjoint record batches.

```bash
export PYTHONPATH="$PWD/src"
python -m dosimetry a19-study --truebeam ~/Downloads/Varian_TrueBeam6MV_02.IAEAphsp \
    --run --workers 4 --out results/a19-6x
```

## Correlated A19 transport

Run the [matched EGSnrc study](simulations/beam/MATCHED.md) to compare a central water cube, the same water averaged over the A19 collecting volume and the air cavity of the modelled chamber. Each repeat uses one shared particle history stream, local cross-section enhancement and all three correlated dose ratios. The runner writes comparison and convergence plots automatically.

```bash
PYTHONPATH=src python -m dosimetry a19-study --run --workers 4 --out results/a19-smoke
```

## Photon reference measurements and A19 chamber (development)

Import normalized water scans and independent output or A19 charge readings. Convert one matched static reference grid to Gy/MU and export a separate EGSnrc chamber model. The [beam guide](simulations/beam/README.md) covers the blank measurement template, certificate conventions, verification and model limits. These research commands leave the synthetic head, CT and arc scores unchanged.

```bash
PYTHONPATH=src python -m dosimetry beam-reference simulations/beam/synthetic.json \
    --scans simulations/beam/scans.csv --out results/beam-demo
PYTHONPATH=src python -m dosimetry a19 --out results/chamber
```

## CT voxel phantoms

Open a synthetic CT phantom with accumulated EGSnrc dose in the rotating linac viewer. The demo uses the v0.7 synthetic head and the same delivery as the water control. The [CT guide](simulations/ct/README.md) covers DICOM intake, fitting a mass-density curve from known inserts, material assignment, checks and limitations. The bundled calibration is illustrative and the head remains uncommissioned.

```bash
bash run-ct.sh view
```

![CT and dose in the arc viewer](simulations/ct/preview.png)

To recreate the synthetic DICOM series and measure the reference inserts, run the following in a Python 3.10+ environment. Viewers build on demand with CMake, a C++20 compiler, Qt Widgets and libxml2.

```bash
python -m pip install -e '.[ct]'
bash run-ct.sh make-demo
bash run-ct.sh compare
```

Use `bash run-arc.sh view` to open the original water control. Keep local scan-derived outputs private.

## Rotating linac and water dose

Run the [synthetic arc demo](simulations/arc/README.md) with the included EGSnrc scores. The Qt viewer links gantry motion, the beam’s-eye MLC aperture and three orthogonal water dose planes. It also supports geometry-only previews. The head and dose are synthetic research examples with no clinical calibration.

![Rotating head, dynamic MLC and cumulative water dose at 16 seconds](simulations/arc/preview.png)

From the extracted source directory, launch the demo and press **Space**. The first launch needs Python 3.10+, CMake, a C++20 compiler, Qt Widgets and libxml2 development headers. On Ubuntu, install missing build dependencies with `sudo apt install build-essential cmake libxml2-dev qtbase5-dev`. The included delivery plays without a local EGSnrc installation.

```bash
bash run-arc.sh view
```

With EGSnrc sourced, run and check a new experiment. The [arc guide](simulations/arc/README.md) covers controls, sign conventions, custom sweeps, verification, restart and frame export.

```bash
WORKERS=6 bash run-arc.sh run
bash run-arc.sh check
bash run-arc.sh view results/arc
```

## Adaptive MLC sampling

Compare uniform midpoints, random positions, stratified random positions and adaptive midpoints at the same aperture count and history budget. The [sampling guide](simulations/mlc_sampling/README.md) explains the opening integral, independent EGSnrc reference, split runs and comparison plots.

```bash
bash run-mlc-sampling.sh preview --pattern bands --states 25
# With the EGSnrc environment loaded
bash run-mlc-sampling.sh resume
bash run-mlc-sampling.sh check
```

## Moving MLC convergence

The [study guide and results](simulations/motion/study/README.md) cover statistical noise, motion discretization, individual gap profiles and beam-off travel. Version 0.6.1 includes the midpoint fix from v0.6.0. The default launcher uses this source directory even if the active environment has another toolkit version installed.

From the toolkit root with NumPy and Matplotlib, preview all three deliveries. This needs no Git setup or EGSnrc.

```bash
conda activate dosimetry
bash run-mlc-study.sh preview --pattern all
```

With the EGSnrc environment sourced and egs_app built, add transport and verify the resulting 987 scores. If the simulation stops, repeat the resume command.

```bash
bash run-mlc-study.sh resume
bash run-mlc-study.sh check
```

For a fresh run in a new folder, use `OUT=results/another-run bash run-mlc-study.sh run --pattern all`. Inspect `convergence.png`, `by_gap.csv` and `history.csv` in the output folder. Run `bash run-mlc-study.sh view bands` to open the synthetic motion in the existing [Qt viewer](tools/linac-viewer/README.md). This is fixed-gantry software testing only.

![The full synthetic MLC convergence study](simulations/motion/study/convergence.png)

## Synthetic moving leaves

Test a sliding gap, four gap widths and a five-position picket fence with a fixed gantry. The [moving MLC guide](simulations/motion/README.md) explains the geometry, optional EGSnrc runs and independent readback checks. These examples use an invented head for software testing only.

```bash
conda activate dosimetry
python -m pip install -e .
python -m dosimetry motion --out results/motion
```

Open `results/motion/motion.png` for the opening maps. The [reference figure](simulations/motion/motion.png) also shows water transport from 53 EGSnrc jobs.

## Synthetic linac and Monte Carlo tests

Run a complete beam and water test without a clinical plan, log file, vendor phase space, TPS or machine measurements. The [synthetic head guide](simulations/synthetic_head/README.md) covers the beam definition, editable inputs, optional source export, geometry checks, dose analysis and limitations.

![Synthetic head and its five field shapes](simulations/synthetic_head/head.png)

Run from this directory with Python 3.10 or newer.

```bash
conda activate dosimetry
python -m pip install -e .
python -m dosimetry head --out results/head_preview
```

The preview exports native egs_app decks, XML and CSV for the viewer, a source diagram and geometric checks. The [supplied model](simulations/synthetic_head/model.json) and five ready-made decks also work as starting points. Add `--save-rays` for an NPZ of incident photons.

With EGSnrc configured and `egs_app` built, run real transport as follows.

```bash
command -v egs_app
python -m dosimetry head --run --workers 5 --histories 100000 --out results/head_smoke
```

Each worker runs a separate static field. Use a fresh output directory for each run. Inspect `water.png`, `water.json`, the per-field engine logs and the native `.3ddose` files. The [test record](simulations/synthetic_head/VERIFICATION.md) describes the two 15-million-history runs used for the example below. No field is commissioned or calibrated to monitor units.

![EGSnrc water-dose example](simulations/synthetic_head/water.png)


## Review a trajectory log against its RT Plan

Use a local, authorized phantom dataset. The viewer, RP reconstruction and proxy are experimental research tools. The mapping came from the four-beam HD120 comparison. Independent machine measurements, TPS import, dose equivalence and clinical use remain unverified.

Run from the extracted repository root. The default build needs C++20, Qt Widgets, CMake and libxml2. Python 3.10 or later is required. The `logs` extra installs the binary decoder and its compatible pydicom 2.x. For only parsed NPZ files or existing mapped outputs, install `.[rtplan]` instead, which also accepts pydicom 3.x.

```bash
conda activate dosimetry
sudo apt install build-essential cmake libxml2-dev qtbase5-dev
python -m pip install -e '.[logs,test]'
python tools/linac-viewer/review.py --demo
```

The launcher builds the viewer and stores its playback session in a temporary directory until the window closes. The demo creates a synthetic source RP and matching log arrays there. A review of existing files only reads the input data. The viewer never exports an RP.

![Synthetic four-beam example with collimator rotation and planned outline](tools/linac-viewer/docs/preview.png)

### Open an existing full reconstruction

The original source RP and the full reconstruction directory are sufficient. That directory can be a numeric preview or an expected-only export because both mapped streams are retained. Use the full directory even when reviewing a proxy. A summary JSON alone has no leaf trajectories.

```bash
PLAN="../rtplans/RP.FV SRS Constancy.A5.dcm"
FULL="../trajectory_results/full_reconstruction_expected"
python tools/linac-viewer/review.py --plan "$PLAN" --mapped-dir "$FULL" \
    --accept-experimental-mapping
```

For the original parsed logs, replace `--mapped-dir "$FULL"` with `--manifest tools/rtplan/manifests/srs_constancy.json`. The manifest matches beams 1–4 to couch folders 0, 45, 315 and 270 respectively. Each trajectory entry can name a parser NPZ with its sibling summary or a single-beam VOSTL binary. For one beam use its explicit number and fraction group.

```bash
python tools/linac-viewer/review.py --plan "$PLAN" \
    --trajectory ../trajectory_results/srs_constancy/couch_0/trajectory.npz \
    --beam-number 1 --fraction-group 1 --accept-experimental-mapping
```

- **Recorded** and **Expected** use the same log clock. The blue outline shows the other stream or the original plan interpolated at normalized expected MU. Ambiguous plan grids disable the plan overlay.
- **RP angles** holds the planned collimator and couch fixed. The default uses mapped encoder values. **Rotate field** applies collimator rotation to the beam’s-eye view. The cumulative map stays in the collimator frame.
- Hover over a leaf pair for signed positions and gap. A negative gap remains in the data and contributes no opening at that instant. The open area includes jaw clipping. Frame numbers start at zero. The MU indicator refers to the following interval, separate from the hold code.
- The [viewer guide](tools/linac-viewer/README.md) covers retained sessions, MP4 and optional VTK. The [coordinate contract](tools/linac-viewer/docs/FORMAT.md) describes axis and timing assumptions.

### Check a saved research RP

The checker reads the saved DICOM and its original source, verifies the full-resolution arrays, and compares all reconstructed beams. It recomputes the proxy from the full maps when `--proxy` is set. Neither command writes DICOM. Use `--kind actual` with the corresponding actual file to check the recorded stream.

```bash
python tools/rtplan/check_reconstruction.py --source-plan "$PLAN" --mapped-dir "$FULL" \
    --kind expected --rp "$FULL/RP_RESEARCH_FULL_expected.dcm"

python tools/rtplan/check_reconstruction.py --source-plan "$PLAN" --mapped-dir "$FULL" \
    --kind expected --proxy \
    --rp ../trajectory_results/tps_proxy_expected/RP_RESEARCH_TPS_PROXY_expected.dcm
```

A numeric pass establishes agreement with the requested representation. The JSON also reports rotation reversals, negative gaps and hold-adjacent MU. An older file missing a checked Type 2 field still gets a numeric report, with exit status 2 and a list of missing attributes. Old maps without recorded hashes are flagged. Review the [RP workflow](tools/rtplan/README.md) and [proxy limitations](tools/rtplan/README_TPS_PROXY.md) for optional offline writing and hold handling.

### Reproduce the checks

```bash
python -m pytest -q
cmake -S tools/linac-viewer -B tools/linac-viewer/build -DCMAKE_BUILD_TYPE=Release
cmake --build tools/linac-viewer/build --parallel 2
ctest --test-dir tools/linac-viewer/build --output-on-failure
python tools/rtplan/tests/roundtrip_phantom.py --out ../trajectory_results/test_v04 \
    --size-matched --write-synthetic
```

Use a new output path. The last command writes and rereads only synthetic cases. See [verification results](VERIFICATION.md) for tested versions and remaining limits. Keep source, DICOM, playback sessions, plots and derived data under local data controls. The writer preserves patient and study associations, including the original RTSTRUCT reference. It does not anonymize the source or create a CT, structure set or dose.

## Photon source analysis and water benchmarks

Research-only source characterization and analytical, uncollided photon transport. Not a clinical dose calculation system, and not an IAEA repair/conversion utility.

## Installation (Ubuntu)

Activate your existing `dosimetry` environment, unzip this project, and from the directory containing `pyproject.toml`:

```bash
conda activate dosimetry
python -m pip install -e .
python -m unittest discover -s tests -v
```

## 1. Characterize your existing source

```bash
dosimetry analyze /path/to/Varian_TrueBeam6MV_01.IAEAphsp --z 100 --field 10 --out results/6X
```

Or run `python -m dosimetry` instead of `dosimetry`. The reader assumes 25 bytes per record, little endian: signed particle type (1 byte), then E, x, y, z, u, v (six 32-bit floats). Photon weight is assumed to be 1. Verify against your own IAEA header before using. Other IAEA layouts (including constant z and extra fields) require a different reader. A divisible file length is necessary, not sufficient, to validate layout. The sign of type encodes longitudinal direction; a negative E is a new-history marker. Only positive-type photons enter the calculation. No flags are invented, and no particle histories are reconstructed. Invalid directions/records are counted; energies outside NIST's range stop the calculation instead of silently extrapolating. The actual phase-space binary and header were not available for testing.

`--z 100` puts the water entrance plane 100 cm from the assumed target origin (100 cm SSD if the source coordinate origin is at the target). Vacuum-project each particle to that plane. All source profiles and spectra use the ungated, uncollimated projection. `--field 10` optionally restricts **only the depth calculation** to an ideal 10 x 10 cm² aperture at the water entrance, not physical jaws. For a nominal 10 cm isocentric field at SSD other than 100 cm, scale the entrance aperture as appropriate. `--score-half .5` scores a central 1 x 1 cm² square at every depth. Default depth extent is 30 cm at 0.5 cm sampling. `--gate .05 --min-counts 100` gates display of mean energy only; all data remain in CSV and transport is unaffected. `--strip .5` controls the transverse profile strip. `--center 1 --off-axis 12 18` define spectrum samples on that strip.

Optional `--histories N` uses your verified original primary history count for that exact file. Without it absolute columns represent contributions of the stored photons summed per scoring area, not clinical dose or dose/MU. See `metadata.json` for normalization, settings and diagnostics. Missing history flags prevent history-based uncertainty calculation; no error bars are inferred from independent particles.

Outputs: `profiles.csv`, `relative_profiles.png`, `mean_energy.png`, `spectrum.csv`, `spectrum.png`, `depth.csv`, `depth_kerma.png`, `depth_mean_energy.png`, and `metadata.json`. CSV units are in column names; normalization scope is in metadata. `geometric_ray_count` is the number of geometrical crossings before attenuation, not the number of physically surviving photons. Spectra are photon-number distributions; depth mean energy uses scalar-fluence weighting. The CSV mean energy profile includes both conventions.

## 2. Analytical water benchmark (no file required)

```bash
dosimetry synthetic --out results/parallel
dosimetry synthetic --ssd 100 --out results/point
dosimetry synthetic --ssd 100 --energies 0.5 1 2 4 6 --weights 0.25 0.30 0.25 0.15 0.05 --out results/custom
```

Default curves compare a 2 MeV beam with an illustrative discrete polyenergetic spectrum. The latter is NOT a fitted or commissioned TrueBeam 6X spectrum. Weights are photon-number probabilities (normalized automatically). Synthetic mode assumes one photon/cm² at entrance unless `--entrance-fluence` is provided. Omit `--ssd` for a parallel beam, supply it for a central-axis ideal point source. For these two idealized geometries, at normal incidence:

```
phi(E,d) = phi(E,0) * exp[-rho*(mu/rho)(E)*d] * G(d)
G(d) = 1 (parallel), or (SSD/(SSD+d))^2 (point)
Kcol(d) = 1.602176634e-10 * sum_E [phi(E,d)*E*(mu_en/rho)(E)]
```

Depth is in cm, density in g/cm³, E in MeV, and kerma in Gy. At 2 MeV, NIST water mu/rho = 0.04942 cm²/g and mu_en/rho = 0.02608 cm²/g. At 10 cm in 1 g/cm³ water, parallel normalized kerma = exp(-0.4942), about 61.0%; a point source at 100 cm SSD yields about 50.4%. These curves are not PDDs and are normalized to the entrance, not dmax.

## How the phase-space depth estimator works

For each forward photon, reconstruct w=sqrt(1-u²-v²), and slopes tx=u/w, ty=v/w. Project into the entrance plane, then propagate each straight ray to depth d: x(d)=x(0)+d*tx; y(d)=y(0)+d*ty. If the ray crosses the central square, its scalar fluence contribution is exp[-mu(E)*d/w]/(A*w). Multiply by E and the water mass energy-absorption coefficient to obtain its collision kerma contribution. The factor 1/w converts plane-crossing density to scalar fluence; d/w is the ray path length. Geometric divergence is already present in the ray positions, so do not multiply these results by another inverse-square correction. A conservative trajectory bounding-box prefilter avoids evaluating photons that cannot cross the square. The reader processes chunks, so RAM scales with chunk size, not file size. Runtime scales with depth samples and eligible rays; decrease `--chunk` if memory is tight. Depth curves omit all photon scatter, secondary electron transport, buildup and realistic jaw/MLC effects; even the uncollided collision kerma is not absorbed dose. Water is homogeneous and laterally unbounded.

## Code map

- `phase_space.py`: binary layout, chunked reader, geometry and diagnostics.
- `materials.py`: NIST water mass attenuation and mass energy-absorption coefficients, log-log interpolation, units.
- `profiles.py`: spatial profiles, spectra, display gate.
- `depth.py`: ray-based primary kerma and synthetic analytical benchmarks.
- `cli.py`: command-line options, plots, CSV and metadata.
- `tests/test_physics.py`: seven numerical/geometry/reader tests.
- `example_results/`: actual generated synthetic point-source output.

Sources: NIST liquid water table https://physics.nist.gov/PhysRefData/XrayMassCoef/ComTab/water.html ; IAEA binary sign convention as documented at https://opentopas.readthedocs.io/en/latest/parameters/scoring/phasespace.html .

## v0.2 — DOSXYZnrc benchmark and dose analysis

Research only. The input generator targets the documented PIRS-794 non-CT format. EGSnrc is not installed in the development runtime; the decks are **not run-tested**. The Python tests and fabricated-dose plotting workflow were executed. The provided demo is not a Monte Carlo calculation or a clinical beam model.

### First benchmark

```bash
python -m pip install -e .
python -m unittest discover -s tests -v
dosimetry benchmark --source parallel --histories 1000000 --out simulations
```

The default deck uses a normally incident 2 MeV parallel photon beam (source 0), a 10 x 10 cm² rectangular entrance field, homogeneous H2O700ICRU, x/y boundaries -15.25 to +15.25 cm (61 x 61 voxels of 0.5 cm), and z boundaries 0 to 30 cm (120 voxels of 0.25 cm). The odd lateral voxel count gives a voxel centred on x=y=0. The smaller grid compared with the original 40 cm proposal reduces the first run's cost. Use `--width 40.5 --lateral .5` or another grid for convergence. ECUT is total electron energy (0.700 MeV), PCUT 0.010 MeV. No variance reduction, EXACT boundary crossing, PRESTA-II. Check cutoffs against the installed PEGS file and verify medium and density in the log. The first run is a smoke test, not a high-precision dose calculation.

With an installed and configured EGSnrc (bash):

```bash
command -v dosxyznrc
printf 'EGS_HOME=%s\nHEN_HOUSE=%s\nEGS_CONFIG=%s\n' "$EGS_HOME" "$HEN_HOUSE" "$EGS_CONFIG"
```

If the executable is unavailable, check EGSnrc setup and compile DOSXYZnrc in the configured user-code directory before proceeding. The EGSnrc shell setup is distinct from the Python conda environment. See https://github.com/nrc-cnrc/EGSnrc and its getting-started guide. If `EGS_HOME` or `HEN_HOUSE` is empty, do not proceed until configured. Check that `700icru.pegs4dat` is installed and contains H2O700ICRU.

From the toolkit directory, with the environment configured:

```bash
cp simulations/water_parallel_2MeV.egsinp "$EGS_HOME/dosxyznrc/"
(cd "$EGS_HOME/dosxyznrc" && dosxyznrc -i water_parallel_2MeV -p 700icru)
dosimetry dose "$EGS_HOME/dosxyznrc/water_parallel_2MeV.3ddose" --energy 2 --out results/parallel_mc
```

Check `.egslst` for run completion, transport settings, voxel sizes, source, material, and dose normalization. Do not assume success merely because an output file exists. Use a fresh input stem for runs with different settings to preserve existing files.

Next, run the point source (source 3, field at entrance, 100 cm SSD):

```bash
dosimetry benchmark --source point --histories 1000000 --out simulations
cp simulations/water_point_2MeV.egsinp "$EGS_HOME/dosxyznrc/"
(cd "$EGS_HOME/dosxyznrc" && dosxyznrc -i water_point_2MeV -p 700icru)
dosimetry dose "$EGS_HOME/dosxyznrc/water_point_2MeV.3ddose" --energy 2 --ssd 100 --out results/point_mc
```

For a higher-statistics run, generate in a separate directory with `--histories 10000000` and rename the input stem before copying, then increase as needed based on voxel uncertainties. For independent replicates use different valid random seeds. Check dose convergence with smaller voxels, larger phantom, and lower transport cutoffs with compatible PEGS data. 

### Dose analysis without EGSnrc

```bash
dosimetry demo-dose --out results/FABRICATED_demo.3ddose
dosimetry dose results/FABRICATED_demo.3ddose --demo --energy 2 --out results/demo
```

The reader supports dense ASCII 3ddose only, not binary `.bindos`. Dose and relative uncertainty arrays are `[z,y,x]` with x-fastest ordering. Boundary arrays are in cm; the reader reports voxel-centre coordinates and depth relative to the first z boundary. `--x` and `--y` select a single voxel, no interpolation. If the axis lies on a voxel boundary, the voxel on the positive side is selected. The included benchmark avoids this ambiguity. `--depths` selects the containing depth voxel, and legends report its actual centre. Raw relative uncertainties are exported without propagating covariance into normalized dose curves. Dose units are preserved as stored; review EGSnrc source normalization before comparing absolute values.

`--energy` enables the primary kerma comparison, and `--ssd` must be set for the point-source benchmark. Both curves are normalized to the containing voxel centre at `--reference-depth` (default 5 cm), not to their separate maxima. This makes their shape differences interpretable without assuming matching dose normalizations. The comparison is central-axis only and does not model scatter, secondary electron transport or dose buildup. Do not interpret agreement as clinical validation.

Outputs include `pdd.png`, `profiles.png`, `isodose_map.png` (2D dose colour map), `depth_uncertainty.png`, `uncertainty_map.png`, CSVs, `dose_metadata.json`, and optional `kerma_comparison.png` / CSV. The example figures in `example_results/fabricated_dose` are explicitly synthetic software-test data.

References:
- DOSXYZnrc documented input records: https://github.com/nrc-cnrc/EGSnrc/blob/master/HEN_HOUSE/doc/src/pirs794-dosxyznrc/inputs/dosxyznrc.inp
- EGSnrc dose-file tools: https://github.com/nrc-cnrc/EGSnrc/wiki/Visualizing-or-parsing-3ddose-files

## v0.3 — automated runs, uncertainty, and polyenergetic sources

Upgrade from the new directory with `python -m pip uninstall -y dosimetry-toolkit` then `python -m pip install -e .` and `hash -r`. Check `dosimetry --help` (eight subcommands). Source the EGSnrc activation script in your current shell, not via `sh`. All previous v0.2 commands remain available.

```bash
dosimetry benchmark --source point --energy 2 --histories 100000000 --out simulations/100M
dosimetry run simulations/100M/water_point_2MeV.egsinp --workers 8 --analyze --detector-width 1.5 --out results/100M
```

`run` supports toolkit-generated homogeneous water decks with their JSON sidecar, not arbitrary externally generated decks. A unique stem is staged in `$EGS_HOME/dosxyznrc`; existing runs are not overwritten. Output directory must be empty. Worker logs, console output, copied input, combined dose and run metadata are preserved. `--workers 1` uses DOSXYZnrc directly; otherwise it calls `egs-parallel --batch cpu -n N -v -c ...`. No manual merging of `.3ddose` files. It blocks until the launcher returns, requires a parseable combined output with expected grid dimensions, and records requested histories/s (not independently verified completed histories/s). Review all EGSnrc logs for worker completion, actual histories, warnings, medium, source, cutoffs and normalization. A valid file does not prove full completion. Ctrl-C sends SIGTERM to the local launcher process group; inspect for remaining worker jobs and partial results. Staged files are retained for diagnosis. Use `--pegs` to select a compatible PEGS dataset. EGSnrc is not present in our test runtime: native transport, merging, and the polyenergetic input deck still require a smoke test on your installation.

### Benchmark performance

```bash
dosimetry benchmark --source point --histories 10000000 --out simulations/perf
dosimetry performance simulations/perf/water_point_2MeV.egsinp --workers 1 4 8 12 16 --repeats 2 --out results/performance
```

Runs sequentially by configuration, with identical requested histories and source settings. `performance.csv` records wall time, requested histories/s and median uncertainty. Repeats are for timing, not independent physics replicates (same input seeds). For actual independent simulations change seeds. Compare uncertainty as well as throughput; thermal and other workloads can affect timings. `--split N` and `--howfarless` opt into experimental variance reduction/transport choices, disabled by default. Benchmark separately against default transport; HOWFARLESS is restricted here to homogeneous water. Verify generated options and numerical agreement before trusting either. The generator already accepts `--lateral`, `--dz`, `--width`, `--depth` in cm (exact multiples required).

### Improved dose analysis and convergence

```bash
dosimetry dose /path/to/run.3ddose --energy 2 --ssd 100 --detector-width 1.5 --high-dose-threshold .5 --out results/analysis
dosimetry convergence /path/to/1M.3ddose /path/to/100M.3ddose --histories 1000000 100000000 --out results/convergence
```

Adds absolute-as-stored voxel dose error bars, high-dose uncertainty statistics, and optional volume-weighted square virtual detector depth curves (partial voxel overlap, each original depth slab). Homogeneous-water only; this is not an ion chamber model. Detector uncertainty CSV gives a conservative upper bound assuming perfect positive correlation: covariance is unavailable from `.3ddose`, so it is not a measured uncertainty or independent-voxel estimate. Normalized-dose uncertainties are not propagated. Convergence uses the largest-run high-dose mask consistently and assumes identical grid, physics and dose normalization; the largest run is noisy, not a ground truth. The relative RMS comparison is meaningful only under those assumptions.

### Polyenergetic sources (Step 5)

Start with an illustrative histogram, not a fitted spectrum:

```bash
dosimetry benchmark --source point --illustrative-spectrum --histories 1000000 --out simulations/poly
dosimetry run simulations/poly/water_point_poly.egsinp --workers 8 --analyze --detector-width 1.5 --out results/poly
```

Or use your recovered spectrum from `dosimetry analyze`:

```bash
dosimetry benchmark --source point --spectrum-csv results/6X/spectrum.csv --spectrum-region central --histories 10000000 --out simulations/6X_like
dosimetry run simulations/6X_like/water_point_poly.egsinp --workers 8 --analyze --out results/6X_like
```

The CSV uses `E_low_MeV`, `E_high_MeV` and `central_counts` (or `all_counts`, `offaxis_counts`). These are photon NUMBER counts, not energy fluence. The converter strips empty leading/trailing bins, preserves internal empty bins, and rejects occupied bins extending below PCUT (0.01 MeV), above 20 MeV, or over 200 bins to avoid default compiled spectrum limit. If the lowest occupied bin straddles PCUT, rebin original particles above PCUT or explicitly remove that bin and record the lost counts; no silent clipping. Check the actual PEGS energy limits and DOSXYZnrc `$NENSRC` / inverse-CDF sampling warnings in the log. Rare bins may be missed by the native sampler. Current DOSXYZnrc code reads the spectrum using fixed widths (I10,F15.0,I5, then 2F20.0); writer uses mode 0, counts/bin, normalized. The deck sets ENFLAG=1, and uses an absolute spectrum path; the runner stages a fresh spectrum copy and updates the path, so moving the toolkit is safe when using the runner. If running manually after moving the source files, regenerate the deck or update the absolute path. The generated input follows current srcxyznrc (no separate IOUTSP record); older versions may differ. `--analyze` computes a polyenergetic primary kerma comparison using eight-point Gauss-Legendre quadrature per bin. Manual `dose` supports `--spectrum-csv ... --spectrum-region central` in place of `--energy`. Spectral comparison is a histogram model, not the original joint energy-position-angle distribution, does not model the flattening filter, head scatter, or jaws, and cannot be used for clinical dose/MU or clinical PSQA. Use independent measurements for eventual commissioning.

### v0.3 verification and source references

`python -m unittest discover -s tests -v` includes regression tests, spectrum formatting, PCUT rejection, detector overlap and uncertainty bound, and mocked serial/parallel runner success and missing-output failure. Mocked jobs do not transport particles. Those older tests use a mocked DOSXYZnrc runner. The synthetic linac tests above run the separate egs_app executable. References: https://github.com/nrc-cnrc/EGSnrc/blob/master/HEN_HOUSE/user_codes/dosxyznrc/srcxyznrc.mortran (current source spectrum input); https://github.com/nrc-cnrc/EGSnrc/blob/master/HEN_HOUSE/doc/src/pirs794-dosxyznrc/inputs/dosxyznrc.inp (deck records); https://github.com/nrc-cnrc/EGSnrc/discussions/1079 (parallel command example).
