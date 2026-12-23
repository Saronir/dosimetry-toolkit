# Matched water and A19 transport

This is a Monte Carlo research experiment. One invocation of `egs_chamber` per repeat scores three geometries with a common source and correlated histories. This page describes the synthetic source. For a cylindrical IAEA input, follow the [TrueBeam 6X guide](TRUEBEAM.md) for the different dose units and uncertainty model. Neither source calibrates a treatment unit or changes the reference, CT or arc workflows.

## Run

Use the toolkit root on Linux with NumPy and Matplotlib. Source EGSnrc and build `egs_chamber` for transport. No custom PEGS file or Python package is needed beyond the toolkit dependencies.

```bash
export PYTHONPATH="$PWD/src"
command -v egs_chamber
python -m dosimetry a19-study --run --workers 4 --out results/a19-smoke
xdg-open results/a19-smoke/comparison.png
```

The default is four independent jobs of 250,000 primary histories, a short systems check. `--histories` always means **per job**. Increasing workers changes concurrency only. To reproduce the full numerical example and its independent control, run the following in new output directories.

```bash
python -m dosimetry a19-study --run --workers 8 \
    --histories 2000000 --repeats 24 --seed 6011 --xcse 64 \
    --out results/matched
python -m dosimetry a19-study --run --workers 4 \
    --histories 1000000 --repeats 8 --seed 7117 --xcse 1 \
    --out results/unit
```

The first RANMAR seed advances by one per job. The second is 9373. Use disjoint seed ranges for independent studies. Keep the full set of repeats. A failed job cannot be silently dropped.

| Option | Effect |
|---|---|
| No mode flag | Write the study description and native inputs only |
| `--run` | Create a study, run all jobs, verify, combine and plot |
| `--resume` | Read saved settings, verify completed jobs, rerun incomplete jobs from the start, then analyze |
| `--analyze` | Verify and replot all saved results using Python alone |
| `--energy-mev` | Monoenergetic photon energy in MeV, default 2 |
| `--cube-mm` | Water reference cube side in mm, default 4. Smaller volumes usually need more histories |
| `--xcse` | Local photon cross-section multiplier, 1 to 512. One disables enhancement and range roulette |
| `--workers` | Concurrent isolated engine processes, default 1 |

Resume and analysis use the settings in the study directory. Run only one writer per directory. Interrupted jobs with no completion record are restarted. If a completed file has changed, investigate the mismatch or use a new directory.

```bash
python -m dosimetry a19-study --resume --workers 4 --out results/matched
python -m dosimetry a19-study --analyze --out results/matched
```

To replot the supplied results archive in a fresh folder, extract the ZIP and point `--out` to the directory containing `study.json` for the chosen run. Analysis can run on a different computer.

## What is scored

The beam is a point source at z = −110 cm, aimed at a 10 × 10 cm square at the surface of a 30 cm water cube. The SSD is 100 cm. Each score is centred at the origin, 10 cm deep. The chamber axis points along +x. Geometry, media and transport settings are shared with the [A19 example](README.md#a19-transport-experiment), including total ECUT 0.521 MeV and PCUT 0.010 MeV.

| Score | Medium and scored region | Default mass |
|---|---|---:|
| `water_ref` | Homogeneous water in a 4 mm cube, a finite approximation to a point | 0.064 g |
| `water_mask` | Homogeneous water in the eight regions occupied by the A19 gas. The shell, central collector and stem are replaced by water. Their volumes remain outside the score | 0.620 g |
| `a19_gas` | Air in the same eight regions, surrounded by the C552 chamber model | 0.00074697 g |

The physical insert retains the fitted nose, simplified rear assembly and omitted cable described in the A19 guide. The water twin changes only media and scoring mass. The water-to-air ratios include medium differences and the modeled chamber response. They cannot separate individual wall, electrode, stem or replacement effects. The finite water ratio can also depend on the reference cube size. None of these ratios is a measured correction, a TG-51 beam quality factor or an output in Gy/MU. No chamber certificate or electrometer factors are applied.

## How correlated sampling works

The first calculation geometry, `ipss`, captures incoming particles in water. Its score must be zero. There are three dose results. A smaller water box surrounds every location where the three inserts differ. On entry to that box, the parent geometry `water_ref` invokes native subgeometry replay with a saved random-number state. The same entering particles are transported in all three inserts. The code requests all three pairs via `correlated geometries` so the engine records products of scores from the same primary history. Split particles count toward their original history.

The XCSE region is a 7.4 × 3.6 × 3.6 cm box centred at x = 1.1 cm. It includes both replay surfaces and all three inserts. Global regions 0 and 1 (outer air and bulk water) have unit weight factor. Every region from 2 onward has the requested enhancement. For factors above one the range-based Russian roulette survival probability for qualifying tracks is 1/XCSE, with Esave set to ECUT. A unit factor leaves the common sampling intact.

The runner checks the expanded region list and factors, subgeometry list, source, media names, cutoffs, seeds, number of histories, fluence, zero capture score, completion and native dose and ratio results. The tested upstream version logs a missing subgeometry message for each non-parent and zero correlated **positioning** estimators. Those refer to unused options. The replay group under `water_ref` and the three native dose ratios must still be present.

## Uncertainty calculation

The analysis reads the final four-geometry scoring array and three pair sums from the ASCII `.egsdat` checkpoint. It validates the case counters and cross-checks the printed results. These files are version-sensitive. A different native format requires a reviewed parser change. The implementation was tested with [EGSnrc bd49a47a](https://github.com/nrc-cnrc/EGSnrc/tree/bd49a47aae3938f49f4100b8e018091861408b19), specifically `egs_scoring.h` and `egs_chamber.cpp`.

Let S be the vector of total weighted energy deposits and B the sum of per-history outer products. Aggregate S, B and the number of primary histories N across jobs before taking ratios. Each mean dose is proportional to Sᵢ divided by mass and source fluence. Here fluence is N/(100 cm)² and the engine's conversion is 1.602 × 10⁻¹⁰ Gy per MeV/g. The covariance of the three dose means follows from the unbiased sample covariance.

```text
Cij = Di Dj (N Bij / (Si Sj) − 1) / (N − 1)
Rij = Di / Dj
u²(Rij) = Rij² [Cii / Di² + Cjj / Dj² − 2 Cij / (Di Dj)]
```

The full ratio covariance matrix uses first-order Jacobian propagation. The product of the first two ratios equals the third. Propagating the product with the covariance between those factors must recover the directly calculated variance. Rounding in native checkpoint files limits the precision. The code also reports the standard error of the dose means inferred from scatter across independent repeats when available.

All uncertainties describe Monte Carlo statistics only. Do not interpret differences as evidence of a physical effect without testing convergence and model assumptions. No uncertainty for detector construction, material composition, alignment, beam quality or measured calibration is included. The comparison with covariance omitted holds the two marginal variances fixed. It does not measure CPU efficiency.

## Files

- `comparison.png` shows the three scores, three ratios and the effect of covariance.
- `convergence.png` shows cumulative estimates in seed order. Successive cumulative points share histories.
- `summary.json` includes the score and ratio covariance matrices, score correlations, matrix ordering, settings and warnings.
- `scores.csv`, `ratios.csv`, `runs.csv` and `convergence.csv` contain the summary, individual jobs and cumulative values. The column u is absolute, and u_pct is relative in percent.
- `study.json`, `engine.json` and the `job-*` directories preserve settings, hashes, inputs, logs, scoring states and completion records. Retain them together for analysis.

## Verification run

For the 48-million-history 2 MeV example with XCSE 64, these are one-standard-uncertainty results. The separate eight-million-history unit-factor control used different seeds.

| Ratio | XCSE 64 | XCSE 1 | Relative u with / without covariance at XCSE 64 |
|---|---:|---:|---:|
| Water cube / water in A19 volume | 0.99415 ± 0.00389 | 1.0144 ± 0.0551 | 0.391% / 0.453% |
| Water in A19 volume / air | 1.10778 ± 0.00291 | 1.1626 ± 0.0553 | 0.263% / 0.328% |
| Water cube / air | 1.10130 ± 0.00511 | 1.1793 ± 0.0860 | 0.464% / 0.503% |

The water-only ratio differs from unity by about 1.5 standard uncertainties. The control has limited precision, with differences below one combined standard uncertainty for the three ratios. A separate identity test replaces the real insert by a second water twin and requires equal history sums, equal squares and equal cross products. A compiled geometry probe checked the water surface, phase-space regions, reference cube faces and all eight matched regions, finding 0.619903 cm³ by numerical integration.

```bash
python -m pytest -q tests/test_matched.py
DOSIMETRY_TEST_CHAMBER=1 python -m pytest -q tests/test_matched.py
```

The second command needs Linux, g++, EGSnrc and `egs_chamber`. See the [NRC documentation on scoring and variance reduction](https://nrc-cnrc.github.io/EGSnrc/doc/pirs898/egs_chamber.html) and the [native correlated-sampling example](https://github.com/nrc-cnrc/EGSnrc/blob/bd49a47aae3938f49f4100b8e018091861408b19/HEN_HOUSE/user_codes/egs_chamber/example1_co60_Pfactors.egsinp).
