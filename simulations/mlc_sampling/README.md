# Adaptive MLC sampling at a fixed history budget

How much does changing the sampled leaf positions improve a water profile when every method has the same number of apertures and histories? This experiment uses the existing [synthetic head](../synthetic_head/README.md), a fixed gantry, a 100 mm square jaw opening and a water phantom. The source and collimators are illustrative. Scores have a common incident fluence normalization and no clinical MU calibration.

## Run the comparison

From the checkout root, use Python 3.10+, NumPy and Matplotlib. A preview needs no transport installation. Choose a fresh directory for each design.

```bash
OUT=results/mlc-bands bash run-mlc-sampling.sh preview \
    --pattern bands --states 25 --budget 1500000 --repeats 4 \
    --reference-states 120 --reference-factor 4 --seed 9101
```

Open `geometry.png` and inspect `samples.csv`. After sourcing the EGSnrc environment, add transport to the preview. The runner uses the checkout's Python source and the stock `egs_app` executable.

```bash
command -v egs_app
ls "$HEN_HOUSE/pegs4/data/700icru.pegs4dat"
OUT=results/mlc-bands WORKERS=8 bash run-mlc-sampling.sh resume
bash run-mlc-sampling.sh check results/mlc-bands
bash run-mlc-sampling.sh plot results/mlc-bands
```

For a fresh transport run without a preview, use `run`. This second experiment varies leaf speed, aperture width and MU rate and includes one beam-off move.

```bash
OUT=results/mlc-modulated WORKERS=4 bash run-mlc-sampling.sh run \
    --pattern modulated --states 25 --budget 400000 --repeats 3 \
    --reference-states 80 --reference-factor 2 --seed 10201
```

Use `--pattern sweep --gap-mm 4.8` to change the gap on a single sweep. The default sweep gap is 10 mm. The `bands` pattern uses 5, 10, 15 and 20 mm gaps over a common 120 mm sweep in 120 MU. The `picket` pattern has five stationary dwells separated by four beam-off moves. Several MU samples can then correspond to the same physical shape.

Run `bash run-mlc-sampling.sh help` for all options. The default design is 25 apertures, 1,200,000 histories per method per repeat, four repeats and an independent 100-stratum reference with four times the history budget. The default folder is `results/mlc-sampling`. Set `WORKERS` between 1 and 16 to control concurrent jobs. It defaults to six. Use `--no-plots` to skip figures. The equivalent installed commands are `python -m dosimetry mlc-sampling --out DIR` with optional `--run` and `--resume`, and `python -m dosimetry mlc-sampling-check DIR` with optional `--plot`.

## What the four methods change

Sampling takes place in cumulative MU. Linear interpolation on a positive-MU interval gives the leaf tips and time. At an exact hold, interpolation resumes on the positive-MU interval to the right. Zero-MU travel has zero weight.

| Method | Choice of N samples | Weight of each sample |
| --- | --- | --- |
| Uniform | Midpoints of N equal MU intervals | 1/N |
| Random | N independent uniform draws in MU, sorted for playback | 1/N |
| Stratified | One independent uniform draw in each equal MU interval | 1/N |
| Adaptive | Midpoints of N unequal MU intervals chosen from the trajectory | Interval MU divided by total MU |

Adaptive sampling minimizes the spatial RMS error in integrated *geometric opening*. For a leaf pair, the exact opening at x is the MU-weighted duration for which the left tip is at or before x and the right tip is beyond x. Between consecutive projected tip and jaw coordinates the exact opening is affine and the quadrature estimate is constant. For interval length L and one-sided residuals u and v, the squared error integrates to `L (u² + uv + v²) / 3`. Identical rows are grouped by their projected widths. Only negligible coordinate roundoff is merged, at 10⁻¹⁰ mm resolution.

The search starts at the uniform rule. It tries nearby pitches with adjusted end intervals, mixtures of visible leaf travel and MU, and boundaries on delivery knots. Four passes move interior boundaries by 1/4, 1/8, 1/16 and 1/32 of the nominal interval. Only improvements in opening RMS are accepted. This is a local search. It can retain the uniform rule, as it does for the exact 24-position four-gap sweep. Peak opening error and EGSnrc dose error can increase even when the objective decreases. The search never uses dose scores or a transport pilot.

## Counting histories and measuring noise

For budget B, each competing method uses **B histories per repeat**, split into two independent transport halves with exactly the same sample positions. Each half has B/2 histories. The allocation rounds the MU shares to blocks of ten, keeps at least one block per state and assigns or removes blocks by residual until the sum is exact. Dose and uncertainty use the original MU weights. The two halves are averaged. The budget must be divisible by 20 and allow 20 histories per position. Very low budgets can yield empty scores and will fail the water checks.

With R repeats, N competing positions, F reference strata and reference factor K, the four methods use `4 R B` histories together. A separate stratified reference draws F fresh positions each repeat and uses `R K B` histories in total. There are `R (8 N + F)` native scores. The reference is a finite estimate with its own sampling and transport uncertainty. PCG64 generates the random positions. Each native job has a distinct RANMAR seed pair within a design. Use disjoint first-seed ranges for independent experiments.

Water profiles use the [existing analysis region](../motion/study/README.md) at 20–50 mm depth and x and y centres within ±40 mm. In each of the four bands, the y centres also lie within 7.5 mm of the band centre. For a sweep or picket the profile averages over the entire y region. The aperture comparison separately averages ideal opening in 5 mm wide x bins centred at −40, −35, …, 40 mm at isocentre. This isolates spatial averaging and leaves out transport, divergence and finite spot effects.

| Output metric | Interpretation |
| --- | --- |
| `geometry_rms_mu`, `geometry_peak_mu` | Full jaw square, pooled RMS and largest absolute opening error across repeats |
| `core_rms_mu`, `binned_rms_mu` | Continuous and 5 mm averaged opening RMS on the same central x span (±42.5 mm) |
| `delivery_rmse_pct` | Primary comparison. RMS of individual deliveries minus the mean reference, pooled across repeats and profile bins |
| `mean_difference_pct` | RMS of the difference between the two mean profiles |
| `combined_se_pct` | Root mean of the summed method and reference sample variances divided by R, reporting uncertainty in the mean profile difference |
| `transport_sd_pct` | RMS of half the difference between the two independent halves, estimating transport noise for one full-budget delivery |
| `schedule_var_pct2`, `schedule_sd_pct` | Between-repeat variance less estimated transport variance for random and stratified schedules. Negative estimates remain in the CSV with blank SD. Deterministic schedules have zero schedule variance |

Profile percentages divide by the RMS of the mean reference profile. Each band in `by_band.csv` uses its own reference RMS. The combined standard error describes the profile difference, without accounting for uncertainty in the normalization. It is **not** a confidence interval on the RMSE or a test of method ranking. A small number of repeats gives noisy variance estimates. Use more independent repeats to evaluate small differences.

## Outputs, restart and verification

- `geometry.png` shows full-field opening RMS, MU positions, weights and the first repeat's opening errors. `geometry.csv` and `samples.csv` contain every repeat.
- `comparison.png` contrasts spatial averaging, delivery errors, mean differences and noise. `profiles.png` shows the profiles with ±1 standard error. `water.png` shows signed differences relative to a common reference slab peak.
- `comparison.csv`, `by_band.csv`, `deliveries.csv`, `profiles.csv` and `water.npz` hold the numeric outputs. Summed job durations include parallel overlap. They cannot be read as elapsed study time.
- `plan.json` records knots, positions, weights, seeds and counts. `summary.json` records the design, engine identity, result digests and summary metrics. The `runs/` tree retains decks, engine logs, native scores and recombined volumes.

Use one writer per folder. Reissue `resume` after interruption with the same `OUT`. It verifies the saved design, executable and PEGS digests and rereads completed repeats. A partial repeat restarts from its first state. Ordinary failures retain diagnostic files in `failed/`. A changed design or different engine requires a separate output folder.

Both `check` and `plot` work offline. They regenerate schedules and decks, check native log completion, seeds, counts, fluence, media, digests and water axes, recombine volumes and uncertainties, and compare the calculated tables and maps with the saved data. The plot command regenerates the PNGs after verification.

Run the tests from the checkout root. The second command includes the native transport test.

```bash
python -m pytest -q tests/test_mlc_sampling.py
DOSIMETRY_TEST_EGS=1 python -m pytest -q tests/test_mlc_sampling.py
```

## Results with 25 apertures

Both experiments ran with stock EGSnrc `egs_app` and `700icru` on the toolkit's synthetic head. Each competing method received 6,000,000 histories in the four-gap sweep and 1,200,000 in the variable-speed delivery. The independent references used 24,000,000 and 2,400,000 histories respectively. The two designs total 2,120 native scores and 55,200,000 histories.

| Pattern | Method | Full opening RMS (MU) | Peak opening error (MU) | Profile RMSE (%) | Transport SD (%) |
| --- | --- | ---: | ---: | ---: | ---: |
| Four gaps | Uniform | 1.441 | 4.600 | 12.35 | 11.84 |
| Four gaps | Random | 6.749 | 23.200 | 40.14 | 11.42 |
| Four gaps | Stratified | 2.699 | 5.600 | 14.90 | 11.89 |
| Four gaps | Adaptive | 0.198 | 2.500 | 13.68 | 12.00 |
| Variable motion | Uniform | 2.157 | 4.800 | 26.78 | 21.61 |
| Variable motion | Random | 5.076 | 18.018 | 36.31 | 22.79 |
| Variable motion | Stratified | 2.729 | 7.887 | 28.72 | 23.76 |
| Variable motion | Adaptive | 1.639 | 5.923 | 22.83 | 21.95 |

The four-gap sweep deliberately tests aliasing. Uniform midpoints advance 4.8 mm. Adaptive midpoints use 5 mm spacing in the interior and adjust the end intervals. This reduces full-field opening RMS by 86%. In the central strip, averaging the uniform opening over 5 mm reduces its RMS error from 1.439 to 0.047 MU. The adaptive opening is exact there to numerical precision. Spatial averaging alone can suppress much of the difference before transport is considered.

For variable motion, adaptive sampling reduces opening RMS by 24% relative to uniform. The maximum error increases from 4.80 to 5.92 MU. This is a tradeoff in the choice of objective. The 5 mm averaged error decreases from 1.175 to 0.355 MU.

Uniform gave the lowest observed water profile RMSE for the four fixed gaps (12.35%). Adaptive gave the lowest for variable motion (22.83%). Random had the highest error in both cases. The water comparison includes transport noise and uncertainty in the fine reference. With three or four repeats per pattern, use these results to identify large effects. Establishing a small dose advantage would require more independent repeats and a study of grid resolution at adequate fluence. Differences between patterns also reflect the different history budgets.
