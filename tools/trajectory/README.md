# Trajectory parser v0.1

Research/development module for dosimetry-toolkit. Uses pylinac to decode Varian
Trajectory Log (VOSTL) binaries into a portable numerical snapshot stream, leaf
metrics, diagnostic plots, and optionally pylinac's built-in fluence diagnostic.
No linac head specifications or EGSnrc installation are needed for this stage.

## Setup

Extract these files into `tools/trajectory` in your toolkit. Activate your
existing conda environment. If required, install dependencies:

```bash
conda activate dosimetry
python -m pip install pylinac numpy matplotlib
```

Tested with Python 3.12 and pylinac 3.51.0; other versions/log formats have not
been verified. If using an existing working pylinac environment, try it first.

## Demo (no private binary required)

From the toolkit root:

```bash
python tools/trajectory/parse_trajectory.py --demo \
  --out ../trajectory_results/demo_01 --fluence
```

The public pylinac demo downloads if not already cached. Output directory must
not exist; a new directory avoids accidental replacement.

## Local binary

```bash
python tools/trajectory/parse_trajectory.py \
  --log ../trajectory_logs/example.bin \
  --out ../trajectory_results/example_01 --fluence
```

Use authorized, de-identified test deliveries. Keep input binaries and output
data out of Git and comply with institutional data governance. Outputs omit
identifier fields intentionally but are not guaranteed anonymous. Do not upload
patient logs to external services without authorization.

Flags: `--leaf-csv` adds a potentially large CSV of every leaf position;
`--no-plots` suppresses images; `--resolution-mm 0.5` changes optional native
fluence x-grid spacing (default 1 mm).

## Output

| File | Content |
|---|---|
| trajectory.npz | Primary numeric data contract; all snapshots preserved |
| snapshots.csv | Time, recorded/expected scalar axes and errors; MU increments and flags |
| mlc_metrics.csv | Per-leaf error statistics, including MU-weighted endpoint RMS when valid |
| summary.json | Numeric header metadata, sample counts, units/conventions, MU, warnings |
| delivery.png | Gantry, collimator, cumulative MU and hold-state traces |
| jaws.png | Recorded and expected jaw traces |
| mlc_errors.png | Full snapshot/leaf error heatmap and leaf statistics |
| mlc_snapshots.csv | Optional full leaf position table |
| fluence.npz / fluence.png | Optional native pylinac aperture-map diagnostic |

Read the primary data from Python:

```python
import numpy as np

with np.load("../trajectory_results/demo_01/trajectory.npz", allow_pickle=False) as t:
    print(t["mlc_actual_mm"].shape)  # snapshot x ascending original leaf ID
    print(t["leaf_ids"])
    print(t["delta_mu_actual"])
    print(t["gantry_deg_actual"])
    print(t.files)
```

Length axes are converted from pylinac cm to mm. Angles are in degrees.
Original signs, leaf IDs, and machine/modified-IEC scale are retained, not
transformed into a patient or beam-coordinate system. Consult summary.json before
using them. Recorded minus expected angular errors wrap to [-180,180) for
gantry, collimator, and couch rotation.

The nominal time is sample index times the header sampling interval; physical
pauses may be absent. Delta MU is a signed difference from the preceding sample,
and the first interval is NaN (blank in CSV). No MU-reset repair or hold
filtering is applied to the primary stream. Positive changes during intervals
touching a nonzero hold code are flagged, not interpreted as radiation emitted
during a hold. MU-weighted endpoint RMS uses recorded positive increments and
is not computed for MU-decreasing logs. Actual and expected refer to the log,
not independently measured geometry or an imported RTPLAN.

## Fluence diagnostic

Optional native pylinac MLC maps use its beam-off filtering and aperture
assumptions. The row index is a leaf-pair index, not a uniform physical y
coordinate. Values are native MU-weighted aperture-map values, not physical
photon fluence. Both maps can use recorded jaw information. They are not a
substitute for independently reconstructing the planned aperture from RTPLAN
and comparing it to recorded aperture motion. No head scatter, leakage,
transmission, patient-coordinate projection, absolute dose, or clinical
gamma analysis is calculated.

Next development: validate leaf/bank orientation and reference plane for the
target machine, map coordinates, reconstruct independently MU-weighted aperture
intervals, connect control points to RTPLAN, and feed validated source histories
into a transport pipeline. Do not use this module for clinical decisions or
delivery certification.

## Tests

From this directory:

```bash
python -m unittest discover -s tests -v
```

Six automated tests and end-to-end demo/local binary tests passed in the
development environment. Example plots and metadata in example_demo/ are from
the public demo binary, not a patient delivery. The actual target machine's
log version and coordinate conventions have not yet been tested.

Reference: https://pylinac.readthedocs.io/en/latest/log_analyzer.html
