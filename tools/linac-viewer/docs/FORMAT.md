# Coordinate and timing contract

## Sessions

`session.json` uses schema `dosimetry.viewer.v1`. Each beam folder contains `machine.xml`, `actual.csv`, `expected.csv` and, when interpolation is unambiguous, `plan.csv`. The session records the source beam number, number of control points, snapshot count, static plan angles, gap summaries and file hashes. Keep the directory together. Hashes detect accidental changes. They do not certify the input data or machine geometry.

## Transform from the supported log

The adapter uses the [joint profile](../../rtplan/profiles/scale3_v5_hd120_joint_experimental.json) for VOSTL v5.0, axis scale 3, MLC model 3 and HD120 MLCX. Apply the mapping once to log values expressed in degrees and isocentre millimetres. The parser handles the length conversion. Existing mapped arrays already contain the transformation.

| Quantity | Mapped value |
|---|---|
| Gantry, collimator, couch rotation | `(180 − native) mod 360` separately for each angle |
| X and Y jaw pairs | `(−first, +second)` on each axis |
| MLCX bank A, lower x | Negative of log bank 2 |
| MLCX bank B, upper x | Positive of log bank 1 |
| Pair order | Unchanged within each bank, with the source RP row boundaries |

Log angles are unwrapped over time using shortest signed differences. A 180° step is ambiguous and stops export. The GUI can substitute the original static collimator and couch for the encoder angles. This matches the RP writer's treatment of those axes. The pooled mapping is experimental and has no independent physical sign verification.

The beam's-eye plane has +x along leaf travel and +y across rows. In the schematic head, the source starts at (0, 0, SAD) and rays travel toward negative z. The illustrative rotation is `Ry(gantry) Rz(collimator)` with the couch rotating about room +z. There is no patient-coordinate registration. Source-to-axis distance and MLC edges come from the RP. The remaining XML dimensions are schematic. Physical transverse distances at a plane scale by its distance from the source divided by SAD.

For a standalone XML see [generic.xml](../config/generic.xml). The machine specifies `sad`, `jaw_distance`, `mlc_distance`, `jaw_thickness`, `leaf_thickness`, `leaf_travel` and `jaw_travel` in mm. Leaf rows may have a common `count` and `width` or an ascending list of `edges`. Both banks use the same projected edges.

## Delivery CSV

The standalone two-row example below shows the header order. A session has 60 A tips followed by 60 B tips. The two log streams append `log_cp,hold_code` after `b59`. The plan reference uses the base header only. The files are numeric and unquoted.

```csv
time_s,mu,gantry_deg,collimator_deg,couch_deg,x1_mm,x2_mm,y1_mm,y2_mm,beam_on,a0,a1,b0,b1
0,0,0,0,0,-20,20,-20,20,1,-10,-12,10,12
1,2,10,0,0,-20,20,-20,20,0,-5,-7,15,17
```

- Time increases strictly. Cumulative absolute MU is nondecreasing. The session exporter sets `beam_on` to 1 exactly when MU increases over the **following** interval. It sets the final flag to 0. Only the increment after the first sample contributes. The flag is derived from MU and does not replace the logged hold code.
- Jaw lower and upper bounds must be ordered. Generic files require A ≤ B. Extended log rows retain signed negative gaps for review. The aperture uses zero opening when B ≤ A. No coordinate correction is applied.
- The optional outline interpolates the original plan at each expected cumulative MU divided by the expected final MU. It requires strictly increasing normalized plan weights from 0 to 1, consistent short gantry steps and valid apertures. Log CP labels are metadata. They do not choose a DICOM control point.
- An aperture is the jaw rectangle intersected with each row's opening. The exposure algorithm clips each pixel centre's open time to each interval and multiplies by the MU increment. Motion and MU rate are linear within an interval. A gap may sweep across a point even when the point is blocked at both sample times. Transmission, scatter and spatial averaging are omitted.

The viewer uses a fixed 144 × 144 grid per beam. Its half-width is the largest absolute jaw position plus 12 mm, with a minimum of 20 mm. The prefix cache uses a 64 MiB checkpoint budget. The CLI exports a 100 × 100 grid over ±200 mm by default, x fastest, with columns `x_mm,y_mm,mu_weighted_open`. Both maps show geometric MU-weighted opening in the collimator frame.

## EGSnrc dose

A text `.3ddose` file begins with nx, ny, nz, then the three sets of voxel edges in cm, followed by one dose and one fractional relative uncertainty per voxel, x fastest. The core converts edges to mm and retains the numerical dose values. The optional VTK view uses voxel centres, levels relative to the maximum and a grid outline at the voxel boundaries. It requires at least two samples on each axis and a positive maximum. The example grid is synthetic.

[EGSnrc dose format and tools](https://github.com/nrc-cnrc/EGSnrc/wiki/Visualizing-or-parsing-3ddose-files) · [VTK Qt widget](https://vtk.org/doc/nightly/html/classQVTKOpenGLNativeWidget.html)
