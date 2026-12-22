> Historical reference. Use the [current installation instructions](../../README.md) for this release.

# RTPlan Toolkit v0.2 — experimental research reconstruction

Add-on for the dosimetry toolkit. **Not for treatment delivery or clinical decision-making.** No network DICOM, TPS write-back, approval, dose calculation, machine model, or clinical conformance certification is included. Use only authorized non-patient phantom data, in an isolated offline research environment. This package is NOT a DICOM de-identification tool.

## What's new

- Existing read-only RTPLAN parser and mapping diagnostic retained.
- `coordinate_transform.py`: explicit JSON mapping profile, array-level conversion and plan/log agreement checks.
- `profiles/scale3_v5_hd120_experimental.json`: candidate from the supplied v5.0 axis scale 3 HD120 plan–log comparison. Not a vendor specification.
- `reconstruct_rtplan.py`: reads the original matching RP DICOM and trajectory NPZ; numeric preview by default; optionally writes new, single-beam, one-fraction research RP copies for log-actual and log-expected. No original files modified.
- `validate_rtplan.py`: independent parser readback for numerical consistency; not complete DICOM IOD or clinical validation.
- Unit tests and a synthetic 178-control-point, 5651-snapshot benchmark.

## Install/update

From the root of your local dosimetry toolkit, with the existing dosimetry environment activated:

```bash
conda activate dosimetry
mkdir -p tools/rtplan
unzip -o ~/Downloads/RTPlan_Toolkit_v02.zip -d tools/rtplan
python -m pip install -r tools/rtplan/requirements.txt
PYTHONPATH=tools/rtplan python -m unittest discover -s tools/rtplan/tests -v
```

The ZIP's root contains the complete updated module, not a second tools/rtplan subdirectory.
If you've modified v0.1 locally, commit or back it up first and inspect any overwritten files.
For the existing parser and diagnostic CLI see README_v01.md.

## Step 1 — run a read-only numeric preview

Select the *original RTPLAN for the same phantom test beam* and appropriate fraction group.
Check these numbers with `parse_rtplan.py --plan ../rtplans/RP_test.dcm --list`, then substitute your actual file path.

```bash
python tools/rtplan/reconstruct_rtplan.py \
    --plan ../rtplans/RP_test.dcm \
    --trajectory ../trajectory_results/example_01/trajectory.npz \
    --mapping tools/rtplan/profiles/scale3_v5_hd120_experimental.json \
    --beam-number 1 \
    --fraction-group 1 \
    --out ../trajectory_results/rtplan_reconstruction_preview \
    --accept-experimental-mapping
```

The trajectory's matching original parser `summary.json` must be adjacent to the NPZ. Use a fresh output directory. Preview writes:

- `mapped_trajectory.npz`: all original snapshot indexes, nominal times, actual/expected MU from log start, candidate IEC gantry/jaw/MLC coordinates in degrees/mm, applied static template angles, unapplied collimator/couch candidates, hold codes, raw CP labels and template leaf boundaries. The suffix is `_actual` or `_expected`.
- `reconstruction_summary.json`: original and log MU, positive/zero interval count, hold-adjacent MU, expected-alignment residuals, static axis decisions, negative leaf-gap counts, profile, SHA256 hashes of inputs, writer preflight result, and explicit unverified status.

No DICOM is produced during preview. Inspect the report before proceeding.
The fit uses normalized expected MU only for plan/log consistency checking; independent of that fit, the output actual and expected cumulative MU use their respective observed log values, **not** the original plan total. No clipping, rescaling, gap correction or interpolation/compression of the snapshots is performed. The source file and log are read-only.

## Step 2 — optional research DICOM export

Only after verifying the test beam correspondence, geometry conventions, preview, department authorization and that the MC backend is **isolated from clinical treatment systems**, create the expected research plan first:

```bash
python tools/rtplan/reconstruct_rtplan.py \
    --plan ../rtplans/RP_test.dcm \
    --trajectory ../trajectory_results/example_01/trajectory.npz \
    --mapping tools/rtplan/profiles/scale3_v5_hd120_experimental.json \
    --beam-number 1 --fraction-group 1 \
    --out ../trajectory_results/rtplan_reconstruction_expected \
    --accept-experimental-mapping --kind expected \
    --write-dicom --confirm-phantom
```

The equivalent command with `--kind actual` writes the recorded geometry, or use `--kind both` to write both into a fresh directory. Output names:
`RP_RESEARCH_expected.dcm`, `RP_RESEARCH_actual.dcm`. Each has its own new SOP and series UIDs,
a research label/description and `ApprovalStatus=UNAPPROVED`. These are metadata labels, **not** a technical safety interlock; never import them into a treatment workflow. The standard photon beam type is retained for research MC compatibility. New RP files retain the original phantom identity, StudyInstanceUID, frame/RTSTRUCT linkage, machine/energy, isocenter, declared jaws/MLC model, and known static geometry. No new CT/RTSTRUCT is generated. No TPS-calculated RTDOSE is attached. Dose coefficients/references and unrelated beams/fraction groups are not carried over. Private tags are removed, but the RP is NOT automatically anonymized.

**Hold handling:** positive MU next to a nonzero hold sample causes DICOM writing to fail unless explicitly acknowledged with `--allow-positive-mu-at-hold`. The flag does not remove or change MU, infer beam-on timing, or validate the delivery. The user's prior delivery summary reported approximately 0.000353 MU for actual hold-adjacent intervals and 0 for expected; inspect the new preview to confirm. Physicist review and appropriate independent measurements remain required. Do not treat this as a clinical tolerance.

The current research writer expands each log snapshot to a DICOM control point (your example: 5651 CPs, rather than 178). This preserves the sampled geometric path and zero-weight transitions. It is not a DICOM treatment replay; timing, beam-hold state, acceleration, and delivered output are not encoded as real delivery mechanisms. A backend may reject the CP count, zero-weight transitions, angular reversals from encoder jitter, static-template assumptions, or other features. Do not blindly downsample or remove zero MU control points to satisfy the backend. Confirm its interpolation and MU conventions with the backend owner first.

## Step 3 — re-run numeric readback

Automatically checked at export, and can be repeated independently:

```bash
python tools/rtplan/validate_rtplan.py \
    --plan ../trajectory_results/rtplan_reconstruction_expected/RP_RESEARCH_expected.dcm \
    --mapped ../trajectory_results/rtplan_reconstruction_expected/mapped_trajectory.npz \
    --source-plan ../rtplans/RP_test.dcm \
    --kind expected --beam-number 1 --fraction-group 1
```

This reads both DICOM files anew, checks new UIDs/study linkage, research metadata, no stale dose/private references, 1 beam/1 fraction, geometry including static isocenter, CP count, source leaf boundaries, actual MU, zero vs positive interval pattern, and gantry directions. It requires residuals within 1e-7 in the relevant native numeric units; this is a serialization check, NOT a clinical tolerance. No full DICOM IOD validation or backend test has been performed.

## Coordinate policy

The included profile is based on the one uploaded mapping summary:

| Axis | Winning candidate | Source expected-fit RMS |
|---|---|---:|
| Gantry | (180 - native) mod 360 | 0.0028476 degrees |
| X | (-native first, native second) | 0.00000151 mm |
| Y | (-native first, native second) | 0.00000270 mm |
| MLCX | concatenate(-native bank 2, native bank 1), preserve pair ordering | 0.0265834 mm |
| Collimator | tied angle candidates | 0 degrees |
| Couch rotation | tied angle candidates | 0.0442352 degrees |

The exact mappings are explicitly stored in the JSON profile. Because collimator/couch mappings remain ambiguous, the module retains their original *static* plan values (checks the best candidate's consistency, but does not use it). Dynamic collimator/couch, appreciable couch translation or pitch/roll variation, missing required axes, inconsistent MLC widths, nonmonotonic MU, or incomplete logs fail closed. Couch translations and pitch/roll are **not transformed to patient coordinates**; the original known static values are kept. No estimate is made for originally missing values. No carriage motion modeling or beam-energy or actual-dose-rate reconstruction is performed.

The guardrails in the profile are engineering filters, not clinical acceptance levels. They require adequate aligned CP fraction, expected and actual total MU proximity, expected gantry/jaw/MLC agreement, and near-static couch/collimator consistency. A low score only checks internal correspondence; the logged geometry could still be physically wrong. Don't loosen guardrails merely to force a failed case through.

Writer limitations:
- Conventional dynamic photon beam with X/Y jaws and MLCX, known constant isocenter, energy, SAD, machine name.
- Only gantry rotation, jaws and MLC changes exported from log; unsupported dynamic template axes and beam modifiers reject.
- Moving gantry source CPs must have consistent short-arc IEC CW/CC sense. Exact 180-degree log jumps reject.
- Source fixed dose rate may be copied for metadata; source variable dose rate and SSD/surface points are omitted. No patient setup adaptation, dose prescription or clinical approval inferred.
- Negative MLC gaps are preserved and counted instead of silently repaired; notify backend owner and inspect independently.
- Zero MU segments remain. Required geometry tags outside supported subset may fail preflight. No guarantee that a proprietary MC importer will accept these files.
- Patient data must not be pushed to Git. Keep original/derived DICOM, trajectory, maps and resulting dose outside the repository, even in a private repo unless approved.

## Test reproduction

```bash
PYTHONPATH=tools/rtplan python -m unittest discover -s tools/rtplan/tests -v
PYTHONPATH=tools/rtplan python tools/rtplan/tests/benchmark_full_arc.py
```

Unit tests exercise parser behavior, known transforms, wraparound, explicitly repeated MU,
separate actual/expected metersets, new UIDs, dose reference removal, round-trip,
corrupted geometry, wrong beam/scale, static restrictions and hold/phantom export gates.
All data in the example benchmark are synthetic. Neither the user's actual RP/log nor the Vancouver backend were available for this development test.

## Standards and independent validation

- DICOM PS3.3 C.8.8.14 RT Beams Module: https://dicom.nema.org/medical/dicom/current/output/chtml/part03/sect_C.8.8.14.html
- C.8.8.14.5 Control Point Sequence: https://dicom.nema.org/medical/dicom/current/output/chtml/part03/sect_C.8.8.14.5.html
- C.8.8.14.8 Machine Rotations: https://dicom.nema.org/medical/dicom/current/output/chtml/part03/sect_C.8.8.14.8.html
- Log file insensitivity to MLC backlash: https://doi.org/10.1002/acm2.13660

Next step: test the original phantom RP on the MC system; verify accepted CP/geometry conventions,
energy/beam-model selection, absolute MU normalization, CT/RTSTRUCT association and dose grid;
then compare planned, log-expected and recorded-log RP results alongside independent phantom measurements.
