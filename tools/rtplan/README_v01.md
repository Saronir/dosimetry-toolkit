> Historical reference. Use the [current installation instructions](../../README.md) for this release.

# Independent RTPLAN reader and plan–log mapping diagnostic v0.1

Research add-on for dosimetry-toolkit. This module reads conventional photon
RT Plan Storage DICOM files (often named RP*.dcm) and exposes numerical
control-point geometry independently of trajectory logs. It does **not**
generate or modify a treatment plan, send DICOM to any system, or validate
clinical dose. Derived RP generation should follow coordinate, MU, and backend
interface validation.

## Install and run

From the existing toolkit root:

```bash
conda activate dosimetry
mkdir -p tools/rtplan
unzip ~/Downloads/RTPlan_Toolkit_v01.zip -d tools/rtplan
python -m pip install 'pydicom>=3,<4'
```

Use an authorized phantom or de-identified research plan corresponding to your
test delivery. Keep original DICOM and generated datasets outside Git.
Numerical exports omit patient names, IDs, UIDs and filenames intentionally,
but isocenter and delivery geometry may remain sensitive; this is not a
de-identification tool.

### Inventory

```bash
python tools/rtplan/parse_rtplan.py \
    --plan ../rtplans/RP_test.dcm --list
```

The inventory lists beam numbers, delivery types, control-point counts,
fraction group numbers, and beam metersets without printing identifiers.
Select the correct original beam and fraction group. Do NOT assume beam number
or control-point labels match the binary log; confirm correspondence locally.

### Export a beam

```bash
python tools/rtplan/parse_rtplan.py \
    --plan ../rtplans/RP_test.dcm \
    --fraction-group 1 --beam-number 1 \
    --out ../trajectory_results/rtplan_01
```

Replace the fraction group and beam numbers with the actual ones. If a plan
has only one fraction group, --fraction-group is optional. If --beam-number
is omitted, the parser exports all referenced treatment beams in that group.
An unsupported treatment beam fails explicitly; non-treatment beams are
skipped and recorded. --no-plots skips plot generation. The output directory
must be new.

Each beam gets `beam_NNNN/plan.npz`, `control_points.csv`,
`beam_summary.json`, and `plan_timeline.png`. The root has
`rtplan_summary.json`.

The NPZ contains the raw IEC control-point positions, device declarations
and leaf boundaries, angle and direction arrays, effective inherited
parameters, boolean explicit-presence masks, patient-coordinate isocenter
and cumulative/interval MU. Numerical arrays and fixed Unicode direction
arrays can be loaded with allow_pickle=False.

## DICOM semantics

* Meterset at CP i is BeamMeterset × CumulativeMetersetWeight[i] /
  FinalCumulativeMetersetWeight, per DICOM PS3.3 C.8.8.14.1. This is
  an unrounded per-beam-per-fraction calculation, not a course total or
  assumption about the machine's MU resolution.
* Missing control-point/device values carry forward prior known values.
  Explicitly empty scalar attributes become unknown (NaN). If no earlier
  value exists, unknowns are preserved rather than assigned zero.
* All device positions remain in raw DICOM IEC bank order, in mm.
  Device types X, Y, ASYMX, ASYMY, MLCX and MLCY are parsed; MLC boundaries
  come from the RP file rather than assuming a leaf geometry.
* Gantry, collimator and couch angle/direction values remain as stored.
  No assumptions are made about time or motion between plan control points.
* Repeated cumulative meterset weights and zero-MU transitions are preserved.
* Explicit PrimaryDosimeterUnit=MU is required. Enhanced beam limiting
  device objects, ion beams, unknown devices and incomplete geometry are
  rejected. Wedges, compensators, blocks and bolus counts are reported
  when present, not modeled.

## Candidate coordinate comparison (especially useful for v5.0/scale 3)

```bash
python tools/rtplan/compare_plan_log.py \
    --plan-data ../trajectory_results/rtplan_01/beam_0001/plan.npz \
    --trajectory ../trajectory_results/example_01/trajectory.npz \
    --out ../trajectory_results/plan_log_mapping_01
```

The trajectory and selected plan beam must correspond to the same delivery.
The diagnostic aligns *log-expected* axis values to unique original CP
meterset locations. By default, normalized cumulative MU is used; use
`--alignment absolute` to compare at absolute MU. Both final MUs are
reported so a normalized match will not hide a total-MU discrepancy.
Repeated plan weights and exact log MU plateaus are excluded rather than
inventing an ordering. Log geometry is interpolated linearly in MU, with
shortest circular arcs for angle interpolation.

The diagnostic enumerates candidate MLCX bank swaps, per-bank signs, a
common reversal of leaf pair order; independent X/Y jaw swaps and signs;
and angle sign flips/offsets of 0, 90, 180, and 270 degrees. Candidates are
ranked by RMS difference; units remain mm or degrees. It reports all
scores plus the top two in each axis. It checks the MLC pair widths against
the known nominal log model if possible. It does not test every possible
coordinate transform (e.g. cross-axis swaps, independent bank reversals,
continuous offsets, or patient-coordinate transforms), and a low error or
unique candidate is not proof of physical validity. Static or symmetric
geometries can be degenerate. It does not automatically apply any mapping or
move any DICOM object.

Outputs: mapping_summary.json, mapping_candidates.csv,
aligned_control_points.csv. Verify matched beam, asymmetric orientation and
known physical measurements independently before using coordinate transforms
for dose or RP construction. Report quantitative differences on a research
phantom first.

## Backend integration questions

Before generating an experimental derived RP, establish with the Vancouver
system owner:
1. Which inputs are accepted (RTPLAN, CT, RTSTRUCT, machine ID, energy,
   prescription/fraction group, optional RTDOSE)?
2. Whether an unapproved research-derived plan is accepted in an isolated
   research workflow, and the required validation/import procedure.
3. Whether the engine interprets dynamic control points continuously or as
   static subfields; direction, MU, jaw and MLC interpolation semantics;
   maximum control point count and sequence constraints.
4. Whether the solver uses the original plan's model/energy, absolute
   dose calibration, patient coordinates and CT frame of reference.
5. Its dose output format, grid, dose units/normalization and per-fraction
   handling. Use an authorized phantom and compare the output of the
   unchanged reference RP first.

A future derived RP should be constructed from the corresponding original
plan, using a validated machine-to-IEC mapping and explicit segment/beam
association. Preserve the appropriate reference geometry and fraction-group
relationships, produce new object identities, review stale dose references
and approval state, and validate in the owner-approved research environment.
The trajectory alone does not encode the full plan context. An RP file
being readable is not evidence that the backend interprets it correctly.
Do not import derived plans for treatment or clinical decision-making.

## Validation

Run from tools/rtplan:

```bash
python -m unittest discover -s tests -v
```

16 tests passed using pydicom 3.0.1, including fraction group MU scaling,
missing attribute/device inheritance, zero-MU intervals, invalid geometry
rejection, synthetic DICOM write/read and candidate mapping ranking.
The reader also parsed pydicom's bundled real RTPLAN test file.
The target machine's matching RTPLAN and binary were not provided.

References (DICOM standard):
- https://dicom.nema.org/medical/dicom/2026c/output/chtml/part03/sect_C.8.8.14.html
- https://dicom.nema.org/medical/dicom/2025c/output/chtml/part03/sect_C.8.8.13.html
