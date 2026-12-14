# Dosimetry toolkit — v0.1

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

`python -m unittest discover -s tests -v` includes regression tests, spectrum formatting, PCUT rejection, detector overlap and uncertainty bound, and mocked serial/parallel runner success and missing-output failure. Mocked jobs do not transport particles. Native EGSnrc execution remains untested here. References: https://github.com/nrc-cnrc/EGSnrc/blob/master/HEN_HOUSE/user_codes/dosxyznrc/srcxyznrc.mortran (current source spectrum input); https://github.com/nrc-cnrc/EGSnrc/blob/master/HEN_HOUSE/doc/src/pirs794-dosxyznrc/inputs/dosxyznrc.inp (deck records); https://github.com/nrc-cnrc/EGSnrc/discussions/1079 (parallel command example).
