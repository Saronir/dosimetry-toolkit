# MLC convergence study · v0.6.1

These fixed-gantry experiments use the [synthetic deliveries](../README.md) and the [uncommissioned head](../../synthetic_head/README.md). They test the numerical behaviour of an EGSnrc workflow. They require no vendor data, logs, DICOM or treatment planning system. There is no conversion to Gy per monitor unit or clinical acceptance threshold.

## Reproduce the study

Work from the toolkit root with Python 3.10 or later, NumPy and Matplotlib. The launcher selects the local source tree. It needs no installation, clean Git checkout, branch switch or network connection. With an existing dosimetry environment, the following commands create a geometry preview, add transport to it and then verify the entire run.

```bash
conda activate dosimetry
bash run-mlc-study.sh preview --pattern all
# Source your EGSnrc environment before transport.
command -v egs_app
ls "$HEN_HOUSE/pegs4/data/700icru.pegs4dat"
bash run-mlc-study.sh resume
bash run-mlc-study.sh check
```

For a new study without a preview, use `bash run-mlc-study.sh run --pattern all`. The output directory defaults to `results/mlc-study`. Use a separate folder for each experiment. The optional `OUT` and `WORKERS` environment variables select the folder and number of concurrent egs_app processes. The launcher uses six workers by default. The command below runs only the variable gaps with a different set of seeds.

```bash
OUT=results/bands-2 WORKERS=4 bash run-mlc-study.sh run --pattern bands --seed 8201
OUT=results/bands-2 bash run-mlc-study.sh check
```

The same commands are available from Python after `python -m pip install -e .`.

```bash
python -m dosimetry motion-study --out results/example --run --pattern all \
    --workers 6 --budget 1200000 --steps 12 24 25 48 --repeats 3 --seed 6101
python -m dosimetry motion-study-check results/example
```

Omit `--run` for a geometry-only preview. After a stop, pass `--run --resume --out results/example` to reload the design, check completed repeats and run any missing repeats. The study stores a repeat only after all its states pass readback. An unfinished repeat restarts from the beginning. An ordinary engine failure preserves the failed inputs and logs under `failed/`. Unexpected edits to completed scores, design changes or a different engine or PEGS digest stop the resume. Start a new folder for a changed study. Use one writer at a time per folder.

To inspect the accompanying results archive without a transport installation, extract it alongside the source directory and run the following from the toolkit root.

```bash
bash run-mlc-study.sh check ../mlc-study-v0.6.1
```

The full archive occupies about 540 MiB extracted. The checker regenerates the schedule and decks, verifies the saved engine logs, seeds, histories, grid boundaries, file digests and geometric previews, recombines dose and uncertainty, and recalculates the CSV and JSON values. Figures are derived illustrations. The shared logs have host and temporary directory names removed. The executable and PEGS data are identified by digest and are not bundled.

## What changes between runs

| Experiment | Fixed quantities | Changed quantity |
| --- | --- | --- |
| Geometric opening | 120 mm travel and 120 MU | Every integer sample count from 1 through 240 |
| Statistical noise | 24 moving positions or five picket dwells | Total histories of 300,000, 1,200,000 and 4,800,000 |
| Water profiles | 1,200,000 total histories per delivery | 12, 24, 25 and 48 positions |

The default pattern is `bands`. Choose `sweep`, `picket` or `all` to change it. The picket fence is a beam-hold control. It scores exactly five stationary dwells and skips the four zero-MU moves. It contributes only to the statistical study. Each pattern shares the 24-position middle-budget condition between experiments when applicable.

The `--budget` argument is total histories per delivery for the resolution comparison. The other statistical runs use one quarter and four times that budget. This differs from the existing `motion --histories` option, which sets histories per state. Every split must produce an integer multiple of ten histories per state. An impossible split fails before transport. For example, the default budgets divide into 100,000, 50,000, 48,000 and 25,000 histories respectively at 12, 24, 25 and 48 positions. Use at least two independent repeats. The RANMAR first seed advances across conditions and repeats. The second seed identifies the pattern and state. Use a separate seed range for independent studies.

## Opening error

![Exact spatial integration and sampled opening in the narrowest band](geometry.png)

The spatial calculation integrates the squared difference between the midpoint approximation and the exact opening over the entire 100 mm square. Each constant-coverage interval is bounded by integer tip and jaw coordinates in units of 1/(4n) mm for n positions. This avoids missing narrow errors between display pixels. Independently, the code tests the preview on a 0.5 mm grid at the centre of each gap band. The v0.6.0 midpoint rounding fix is included. A coincident edge contributes once under the left-inclusive, right-exclusive convention. Only the preview comparison uses the tolerance.

The 24-position and 48-position results both have zero geometric error in these sweeps. The 5 and 2.5 mm advances divide every gap width exactly. At 25 positions the advance is 4.8 mm, and the variable-gap RMS error is 1.4415 MU with a maximum of 4.6 MU. In the 5 mm gap the approximation alternates between 4.8 and 9.6 MU. This is why increasing the count by one can make the ideal opening worse.

## Reference results

![Voxel noise, profile contrasts, geometric sampling and the 5 mm band](convergence.png)

The reference uses stock egs_app and 700icru with the [same EGSnrc source revision as the static tests](../../synthetic_head/VERIFICATION.md). Three independent repeats per condition gave 45 deliveries, 987 scored states and 78.3 million total photon histories. All maps use the same incident source normalization. Every subfield has weight equal to its fraction of the delivery MU.

| Pattern | 300k histories | 1.2M histories | 4.8M histories | Fitted log slope |
| --- | ---: | ---: | ---: | ---: |
| Uniform sweep | 116.2% | 57.2% | 29.1% | −0.500 |
| Variable gaps | 105.7% | 51.9% | 26.7% | −0.496 |
| Picket fence | 104.6% | 54.0% | 27.7% | −0.479 |

For each voxel, compute the sample standard deviation across repeats. The table shows the RMS of those standard deviations divided by the grand mean dose in a fixed region, expressed as a percentage. High values are expected at low counts. The region spans voxel centres within ±40 mm on X and Y at 20–50 mm depth, including zero scores. For the picket fence only the five strip centre columns contribute to this statistic. The fitted slope uses log noise versus log histories. The inverse-square-root guide in the plot starts at the lowest count of the first displayed series. The region-mean coefficient of variation is a separate metric in [history.csv](history.csv).

For each repeat, the profiles average over depth and Y before comparing repeats. The variable-gap profiles use the interior of each band within 7.5 mm of its centre and the same ±40 mm field limits. Averaging within a repeat retains voxel correlations when estimating the profile standard error across repeats. The RMS difference of mean profiles is divided by the RMS of the finest mean profile. The noise estimate uses the same denominator and combines the standard errors of the two independent means in quadrature at each X sample before computing the RMS.

| Positions versus 48 | Variable gaps, difference / noise | 5 mm gap alone, difference / noise |
| --- | ---: | ---: |
| 12 | 16.80% / 10.75% | 40.34% / 16.22% |
| 24 | 11.42% / 10.91% | 18.16% / 17.75% |
| 25 | 12.26% / 10.72% | 19.95% / 17.32% |

At 12 positions the narrow band shows alternating peaks and troughs. At 24 positions the difference is near the estimated noise. The 48-position reference has its own uncertainty, and three repeats give only a rough noise estimate. These observations do not establish dose convergence, equivalence, clinical accuracy or adequacy of 24 positions for other trajectories. The comparison uses a 5 mm water grid. It cannot resolve an arbitrary sub-voxel change in leaf position.

## Inspect the outputs

- `study.json` specifies the design and every delivery. `summary.json` contains the computed tables and file digests.
- `geometry.csv` compares integrated and pixel-based opening errors. [temporal.csv](temporal.csv) and [by_gap.csv](by_gap.csv) separate the full profile comparison and narrow-gap effects. Empty relative entries indicate zero reference signal.
- `profiles.csv` contains unscaled profile means and standard errors. [slopes.csv](slopes.csv) records the noise fits. Each folder under `runs/` uses the v0.6 motion layout and includes a machine XML, a CSV, decks, logs, individual scores and one combined 3ddose.
- The launcher can open the same continuous motion in the [Qt viewer](../../../tools/linac-viewer/README.md) with `bash run-mlc-study.sh view bands`. Choose `sweep` or `picket` for the other two. This view samples playback at 25 Hz independently of the simulation midpoints. It displays geometric opening with the gantry fixed at zero.

![Variable-gap delivery at 6 seconds in the Qt viewer](viewer.png)
