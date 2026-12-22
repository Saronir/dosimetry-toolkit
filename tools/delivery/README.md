# Dynamic delivery reconstruction v0.1

Additive module for dosimetry-toolkit, using the existing trajectory parser v0.1
and optionally fractional fluence v0.2. It preserves explicit dynamic delivery
states rather than reducing the delivery to a single accumulated exposure map.

## Install

From the toolkit root:

```bash
conda activate dosimetry
mkdir -p tools/delivery
unzip ~/Downloads/Dynamic_Delivery_v01.zip -d tools/delivery
```

NumPy and Matplotlib are required (already installed by previous modules).
Optional control-point-segment fluence uses the existing
`tools/fluence/reconstruct_fluence.py` v0.2.

## Reconstruct the existing trajectory

```bash
python tools/delivery/reconstruct_delivery.py \
  --trajectory ../trajectory_results/example_01/trajectory.npz \
  --out ../trajectory_results/dynamic_01 \
  --allow-unverified-scale3 \
  --playback-csv \
  --sample-count 10000
```

The source is the parser's numeric NPZ and its sibling summary.json. No reparse
needed. Use a new output directory. `--metadata` overrides the sibling summary
path, `--no-plots` skips pictures, and `--seed` controls repeatable state
sampling. `--sample-count 0` (default) skips state sampling. The optional
playback CSV combines all scalar and leaf axes in one file for C++ applications.
Do not commit restricted delivery data to Git.

For original v5.0/code-3 logs, the explicit flag preserves the same unverified
native aperture assumption as fractional fluence v0.2. It does NOT establish
the coordinate convention, nor does this module transform to IEC coordinates.
Outputs are labeled accordingly. Other unsupported scales, truncated logs,
inconsistent array shapes, nonzero initial MU, and appreciably decreasing
cumulative MU are rejected.

## Files

| File | Meaning |
|---|---|
| delivery.npz | Primary numerical endpoint and interval contract |
| intervals.csv | Every consecutive interval: timing, CP endpoints, MU, probabilities, hold flags |
| control_point_segments.csv | Contiguous reference-CP segments and MU totals |
| delivery_summary.json | Source metadata, accounting, assumptions, warnings and sample results |
| delivery_timeline.png | MU, unwrapped native gantry, CP index and segment MU plots |
| playback_frames.csv | Optional combined wide snapshot CSV for C++/Python playback |
| sampled_states_actual.npz | Optional MU-weighted recorded state samples |
| sampled_states_expected.npz | Optional MU-weighted expected state samples |
| segment_NNNN_fluence.npz/.png | Optional geometric fractional-pixel maps for selected segment IDs |

The NPZ arrays are numeric only; use `allow_pickle=False`. Raw endpoints are
stored once; the start/end index arrays address them, including zero-MU
motion. Array dimensions are snapshots × 120 for MLC positions, and
snapshots × 1 (one-dimensional array) for scalar axes. Intervals have length
snapshots−1. The contract uses ascending original one-based leaf IDs and
zero-based snapshot, interval, and segment IDs. Sampled states are in random
order, not playback order.

## Segmentation and interpolation decisions

The Varian log control-point values are machine-reported labels, not DICOM
RTPLAN or a verified beam/control point correspondence. We preserve both
the actual and expected raw endpoint labels, and use the expected left endpoint
to assign each interval to a common reference segment for comparison.
Default `--cp-mode floor` bins fractional labels by floor; use
`--cp-mode exact` to group by exact logged values instead. Contiguous runs
receive separate segment IDs even if their labels recur after a reset.
Intervals crossing a reference bin are assigned to the starting bin, with
an explicit transition flag. No interval is split at an inferred CP boundary.
The final snapshot alone does not create an interval. No subbeam or RTPLAN
association is inferred.

Linear leaf, jaw, couch translation and optional pitch/roll interpolation
between endpoints is assumed. Gantry, collimator and couch rotation use the
shortest circular arc. The original raw angles and native unwrapped series
are retained; interpolated wrapped angles are displayed modulo 360 degrees.
An interval with a 180-degree ambiguity is flagged and cannot be sampled.
Large discontinuities may require independent review even if the interval
is not exactly 180 degrees. Nominal time is log sample time, not necessarily
wall-clock treatment time.

## Inspect an aperture at a selected point

```bash
python tools/delivery/inspect_aperture.py \
  --delivery ../trajectory_results/dynamic_01/delivery.npz \
  --interval 1000 --fraction 0.5 \
  --out ../trajectory_results/dynamic_01/aperture_1000.png
```

Choose a valid interval ID from intervals.csv. Alternatively replace
`--interval 1000 --fraction 0.5` with `--time-s 20` to look up a nominal sample
time. The plot shows projected rectangular apertures and dashed jaw bounds
in native aperture coordinates at the interpolated delivery state. Geometry
is not patient-coordinate projected.

## MU-weighted candidate delivery states

For a selected trajectory, the interval probability is

```text
P(interval k) = positive_delta_MU[k] / sum(positive_delta_MU)
```

After sampling an interval, select a uniform fraction in [0,1), interpolate
geometry, and return the native machine state and per-pair clipped rectangles.
Zero-MU intervals are never sampled, but remain available for playback.
Beam-hold codes are retained rather than filtering nonzero MU increments.
Tiny negative changes within 1e-6 MU are clamped and accounted for, as in the
fractional fluence module.

Each candidate sample carries `state_weight_mu = total_observed_positive_MU / N`
for estimating integrals of a function of state over MU. These are **not**
absolute radiation particle weights or transmitted photon counts. No aperture
area factor is included in the state sampling probability: if modeling
upstream source histories, their transmission/transport is a separate stage,
and any source calibration or alternate variance reduction must be validated.

Programmatic API (from tools/delivery on Python path):

```python
import numpy as np
from reconstruct_delivery import sample_states, interpolate_states

with np.load("delivery.npz", allow_pickle=False) as f:
    bundle = {k: f[k] for k in f.files}

state = interpolate_states(bundle, np.array([42]), np.array([0.5]), "actual")
samples = sample_states(bundle, 10000, "actual", seed=42)
# Optional segment_id=... restricts sampling to a chosen segment.
print(samples["interval_id"])
print(samples["gantry_deg"], samples["collimator_deg"])
print(samples["aperture_left_mm"].shape)  # sample x 60
print(samples["state_weight_mu"].sum())
```

The sampler uses the same seed for the two trajectories when run via CLI;
this provides common random variates for comparisons, not necessarily
identical intervals or physical source particles. Closed aperture states are
not deleted since upstream MU weighting is not a transmitted particle model.

## Resolve fluence by control-point segment

Inspect `control_point_segments.csv`, choose segment IDs of interest and
rerun into a new directory. Example:

```bash
python tools/delivery/reconstruct_delivery.py \
  --trajectory ../trajectory_results/example_01/trajectory.npz \
  --out ../trajectory_results/dynamic_segment_maps \
  --allow-unverified-scale3 \
  --segment-fluence 0 1 2 \
  --resolution-mm 0.5 --motion-step-mm 0.25
```

This calls the existing fractional integrator with the same geometry and
interval subdivision but masks the weights to each selected segment. All
intervals are uniquely assigned so all segment maps sum to the corresponding
full map, up to roundoff, at matching grid/motion settings. Segment IDs need
not equal CP labels; choose the IDs printed in the CSV. For large deliveries,
request only the maps needed, since each map costs memory and storage.
No gantry or collimator rotations are applied to the 2D aperture maps.

## Demo and tests

```bash
python tools/delivery/reconstruct_delivery.py --demo \
  --out ../trajectory_results/dynamic_demo --playback-csv --sample-count 3000
cd tools/delivery
python -m unittest discover -s tests -v
```

The seven-frame synthetic demo includes a 359°→0° wrap, zero-MU motion,
sequential control-point labels and an imposed 0.04 mm leaf deviation.
All 15 tests passed in development, including statistical MU sampling,
angle continuity, grouping, data validation, geometric interpolation and
the sum of segment maps against the existing full fluence map. The final
segment-fluence test skips if the optional v0.2 fluence module isn't installed.
An end-to-end synthetic fixture exported by the previous parser (with
simulated v5.0/code-3 metadata) was tested using the same CLI. The user's
target binary was not available for independent validation.

This module keeps the native trajectory convention. Its playback CSV cannot
be opened directly as a signed viewer session. Use the [viewer adapter](../linac-viewer/README.md)
with the source RP and logs or the full mapped arrays. Delivery sampling
does not model transmission, scatter or dose and has no clinical acceptance criteria.

Reference: https://pylinac.readthedocs.io/en/latest/log_analyzer.html
