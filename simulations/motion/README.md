# Moving MLC tests

For the automated study of history counts, sample spacing and water profiles, see [MLC convergence in v0.6.1](study/README.md).

These three fixed-gantry tests extend the [synthetic head](../synthetic_head/README.md). They use its built-in spectrum, finite source, focused tungsten components and water box. All positions are invented. No patient or machine inputs are used. The monitor units (MU) specify relative weights only.

## Run from the toolkit root

```bash
conda activate dosimetry
python -m pip install -e .
python -m dosimetry motion --out results/motion
```

Inspect `motion.png`, the knot times and tip positions in each `schedule.json`, and the geometric error in `geometry.json`. Each `step_*/model.egsinp` is a separate transport input. Preview generation works without EGSnrc.

For playback in the [built viewer](../../tools/linac-viewer/README.md) use the two files from the same directory.

```bash
p=results/motion/sweep
tools/linac-viewer/build/linac-viewer "$p/machine.xml" "$p/delivery.csv"
```

To run transport, first configure EGSnrc with egs_app and 700icru as in the static guide. Use a new output directory each time.

```bash
python -m dosimetry motion --run --workers 6 --steps 24 --histories 200000 --out results/motion_mc
python -m dosimetry motion-check results/motion_mc
```

Choose one case with `--pattern sweep`, `--pattern bands` or `--pattern picket`. The default is all three. The history count is **per scored state** (default 50,000). The default first seed is 1901. Change it with `--seed` for another replicate. Each step has a distinct second seed within a run. The checker works without EGSnrc. It regenerates the schedule and decks, verifies the playback and native score hashes, checks the logs and grids, then recomputes the two arrays in each `combined.3ddose`.

## Expected behaviour

The jaws project to a 100 mm square. Forty 5 mm pairs move along X. The row index increases with Y. The collimator, gantry and couch stay at zero. Time, MU and each leaf coordinate are linearly interpolated between knots. Playback at 25 samples per second is independent of the transport sampling.

| Pattern | Delivery | Ideal opening within the jaws |
| --- | --- | --- |
| sweep | A 10 mm gap travels from −60 to +60 mm over 12 s and 120 MU | 10 MU everywhere |
| bands | Same travel with gaps of 5, 10, 15 and 20 mm in successive 25 mm bands from negative to positive Y | 5, 10, 15 and 20 MU respectively |
| picket | A 5 mm gap dwells at −40, −20, 0, 20 and 40 mm. Travel takes 1 s between stops with zero MU | 10, 20, 40, 20 and 10 MU under the strips, zero between them |

At each pixel centre, the ideal opening is the delivered MU for which the left tip is at or left of X and the right tip is strictly right of X. Each tip crosses X at most once per interval. Subtract the fraction of that interval with the right tip at or left of X from the corresponding left-tip fraction. Multiply by the interval MU and sum. The stored `fluence.npz` contains both this exact geometric result and a midpoint estimate on a 0.5 mm grid. Neither accounts for source size, transmission or scattering.

Transport uses one static aperture per MU midpoint in each moving, irradiating interval. A stationary dwell needs one job. Beam-off travel contributes no jobs. For an intentionally coarse test, run a preview with `--steps 3` and compare the error against `--steps 24`. At 24 steps the 5 mm advance divides all four gaps exactly. Agreement in the geometric maps does **not** establish convergence of water transport. To study convergence, increase the number of steps, use independent seeds and account for the change in total histories.

## Reference run

![Time traces, ideal MU openings and individually normalized water maps](motion.png)

The run used the EGSnrc build described in the [static verification](../synthetic_head/VERIFICATION.md), with 200,000 histories per state. The two sweeps used 24 states each. Five dwells brought the total to 10.6 million histories. The middle row shows the exact geometric openings. The bottom row averages 20–50 mm water depth and divides each map by its own maximum. The colour scales cannot be used to compare absolute output.

| Pattern | Integrated ideal opening (MU mm²) | Median relative statistical uncertainty in voxels at or above half the 3D peak |
| --- | ---: | ---: |
| sweep | 100,000 | 24.9% |
| bands | 125,000 | 21.0% |
| picket | 50,000 | 42.5% |

The C++ viewer CLI independently integrated each playback at 10,000 pixel centres. The maximum difference from the analytic Python result was below 9 × 10⁻¹⁵ MU. All three combined 49 × 49 × 40 scores passed independent file readback and were readable by the C++ CLI. The raw result archive includes all 53 engine logs with host names and temporary directories removed. Extract it and run `python -m dosimetry motion-check mlc-motion-egsnrc` from its parent directory.

For each voxel, let $D_i$ denote the native score per common source fluence, $r_i$ its relative uncertainty and $w_i = \Delta MU_i / MU_{total}$. The combined score is $\sum_i w_i D_i$. Assuming independent jobs, the absolute statistical uncertainty is $\sqrt{\sum_i (w_i D_i r_i)^2}$. The file stores this divided by the combined score, with 1 as a placeholder at zero. Sparse histories can leave individual voxel contributions unobserved. The statistical estimate excludes motion discretization and model errors. The results are noisy software fixtures with no Gy/MU calibration or clinical validation.

Run the native tests in the configured test environment with `DOSIMETRY_TEST_EGS=1 python -m pytest -q`.
