# Fractional aperture reconstruction v0.2

## v0.2 — experimental v5.0 log support

For a parser export whose original header reports version 5.0 and
axis scale 3, the default validation still rejects the undocumented scale.
An explicit research-only option permits the native pylinac aperture mapping
assumption: add `--allow-unverified-scale3` to the reconstruction command.
The original code and version are preserved; the JSON records the override
and bounds diagnostics, and the plot is marked experimental. No coordinate
transform for code 3 is claimed. Other unsupported scales remain rejected.
The new path has been tested with synthetic data only. Independently validate
a known asymmetric field, leaf bank orientation, jaw bounds and projection
before quantitative/clinical use.

An additive module for dosimetry-toolkit's trajectory parser v0.1. It reads
`trajectory.npz` and its sibling `summary.json`. It does not call pylinac's
fluence implementation, require Varian head specifications, or replace the
raw parser. The output is a projected, geometric, MU-weighted exposure map,
not a physical photon fluence or dose calculation.

## Install and run

From the existing toolkit root, extract the archive into a **new directory**
`tools/fluence` (not the existing `tools/trajectory`).

```bash
conda activate dosimetry
mkdir -p tools/fluence
unzip ~/Downloads/Fractional_Fluence_v02.zip -d tools/fluence
python -m pip install numpy matplotlib  # only if missing
```

If you have already run the trajectory parser, reconstruct its numeric output:

```bash
python tools/fluence/reconstruct_fluence.py \
  --trajectory ../trajectory_results/example_01/trajectory.npz \
  --out ../trajectory_results/example_01_fractional_1mm \
  --resolution-mm 1 --refine
```

Use the actual directory containing **your** existing `trajectory.npz`.
Its original `summary.json` should be in the same directory; otherwise supply
`--metadata path/to/summary.json`. Input data and the generated results
should stay outside Git if they contain any restricted delivery information.
Keep all output directories new (no overwrite).

The default resolution is 0.5 mm, and `--motion-step-mm` defaults to the
smaller of 0.25 mm and half the spatial resolution. `--refine` repeats the
integration with half the motion step and reports the difference, but retains
the original map. `--no-plots` skips plotting. If fine grids run slowly,
consider prefixing the command with `OPENBLAS_NUM_THREADS=1` to reduce overhead.
Resolution 0.1 mm requires substantially more memory and computation than 1 mm.
A large observed motion jump may exceed the subdivision limit; inspect the
interval before changing `--max-substeps` (default 256).

## Method

For leaf pair p at quadrature point q, using native exported positions in mm:

* x lower bound = max(-leaf[p+60], -X1)
* x upper bound = min(leaf[p], +X2)
* y lower bound = max(pair's nominal lower boundary, -Y1)
* y upper bound = min(pair's nominal upper boundary, +Y2)

Here leaf IDs p and p+60 are 1-based. If either upper bound is less than
or equal to its lower bound, the geometric aperture is closed. Each open
rectangle is intersected with the rectangular grid cells, including partial
coverage across leaf-row boundaries. Summing the rectangle area divided by the
pixel area, multiplied by the MU quadrature weight, gives the pixel's
MU-weighted exposure. A constant fully exposed pixel receives the observed
cumulative MU change. The resulting map is bounded between zero and that
trajectory's integrated positive MU. Separate actual and expected jaws, leaf
positions, and MU values are used for the two maps.

Both known 120-leaf models are supported (metadata code 2, Millennium-type,
10×10 mm + 40×5 mm + 10×10 mm; code 3, HD120, 14×5 mm + 32×2.5 mm + 14×5 mm).
These nominal centered isocentric widths and signs adopt the pylinac aperture
coordinate convention, **not a validated machine-to-patient IEC transform**.
The original ascending pair IDs define increasing y. Confirm the actual
system's leaf numbering, jaw signs, scale, reference plane and model using
known asymmetric field measurements before clinical interpretation.

Every positive cumulative MU increment is integrated between its logged
endpoints. Linear leaf/jaw interpolation and uniform MU within that interval
are assumptions. Composite midpoint quadrature subdivides the interval so that
no raw leaf or jaw edge travels more than the configured motion-step limit per
substep. Spatial overlap at each substep is exact; temporal integration is
approximate and may need refinement, particularly for crossing edges. No
static-pair shortcut, hard edge rounding or hold filtering. Nonzero hold
endpoint codes are accounted for in the summary without assuming that there
was radiation output during a hold. Appreciably negative MU changes,
truncated logs, unknown scales or nonzero initial MU are rejected. Negative
increments smaller than or equal to 1e-6 MU are clamped and reported.

## Convergence

Spatial grid comparisons should use the same source trajectory and the same
motion step so that only the grid size changes. For example:

```bash
python tools/fluence/reconstruct_fluence.py \
  --trajectory ../trajectory_results/example_01/trajectory.npz \
  --out ../trajectory_results/example_01_fractional_05mm \
  --resolution-mm 0.5 --motion-step-mm 0.25 --refine

python tools/fluence/compare_resolution.py \
  --coarse ../trajectory_results/example_01_fractional_1mm/fluence_fractional.npz \
  --fine ../trajectory_results/example_01_fractional_05mm/fluence_fractional.npz
```

The comparator averages fine-grid cells into their physically aligned coarse
cells. It reports maximum, RMS and area-integral differences for both
trajectories and their difference. It does not verify that the source logs
are the same: the caller must ensure that, and the integration settings match.
No clinical acceptance thresholds are supplied. For uniform grids with
integer aligned subdivisions (e.g. 1, 0.5, 0.25 mm), spatial rebinning agrees
up to roundoff when temporal quadrature points match.

## Output

* `fluence_fractional.npz`: arrays `actual`, `expected`, `difference`
  (shape y,x, in MU), `x_edges_mm`, `y_edges_mm`,
  `leaf_pair_edges_mm`, `left_leaf_ids`, `right_leaf_ids`.
* `fluence_fractional.png`: comparison using shared exposure color scales and
  a signed difference scale. Both axes have physical mm spacing.
* `fluence_summary.json`: method, model, geometry, MU accounting, projected
  aperture area integral (MU mm²), numerical conservation error, temporal
  refinement and warnings. Nonzero exposure outside the map grid is flagged.

```python
import numpy as np

with np.load("fluence_fractional.npz", allow_pickle=False) as f:
    recorded = f["actual"]
    expected = f["expected"]
    difference = f["difference"]
    print(recorded.shape)
```

## Controlled example

```bash
python tools/fluence/reconstruct_fluence.py --demo \
  --out ../trajectory_results/fractional_demo --resolution-mm 1 --refine
```

The synthetic demo has a broad central 50 × 50 mm field, plus an intended
closed pair at x=7.49 mm whose recorded opening is 0.04 mm. At 1 mm resolution
and 100 MU, the maximum difference is 4 MU (a whole-pixel rounding method could
instead assign 100 MU). At 0.5 mm, the narrow feature straddles two pixels; the
peak is 6 MU. Its integrated difference stays 20 MU mm² because the gap is
0.04 mm wide and 5 mm high. Area-weighted rebinning gives identical 1 mm maps.
This is a demonstration of the numerical mechanism, not an analysis of the
user's actual binary.

## Tests and boundaries

Run from the extracted module directory:

```bash
python -m unittest discover -s tests -v
```

17 automated tests passed. An end-to-end synthetic log exported with the
unchanged v0.1 parser was reconstructed through the new CLI; a 5,200-snapshot
synthetic dynamic case also ran successfully. No actual binary from the target
machine was available to this module. Verify on an authorized test delivery
and compare with independent measurements.

This accumulates in native aperture coordinates, **not** in a fixed patient
coordinate system. Gantry and collimator angles are not projected or used in
transport, and couch motion is not applied. No leaf-tip rounding, tongue and
groove, transmission, head scatter, DLG, off-axis source fluence, or absolute
dosimetry. The result cannot establish physical MLC accuracy or clinical QA
pass/fail. Expected data are the log's own expected arrays, not RTPLAN data.

Reference for the native coordinate and model conventions:
https://pylinac.readthedocs.io/en/latest/_modules/pylinac/log_analyzer.html
