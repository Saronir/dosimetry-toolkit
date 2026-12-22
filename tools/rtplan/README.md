# RT Plan reconstruction v0.4.0

The toolkit includes the parser, experimental coordinate profiles, single-beam and full-plan exporters, original-grid proxy and playback exporter. See the [toolkit quick start](../../README.md) for viewer and RP check commands and [verification results](../../VERIFICATION.md) for the test scope.

**Offline phantom research only.** Keep derived files out of treatment systems. Patient and study references can be carried forward. These scripts do not calculate dose or establish physical delivery.

From the toolkit root install `python -m pip install -e '.[logs,test]'` for direct binary input, or `python -m pip install -e '.[rtplan,test]'` for existing trajectory arrays. A manifest trajectory or the single-beam `--trajectory` can point to a local VOSTL binary. NPZ input requires its original sibling `summary.json`. The v5 parser input is restricted to one beam with the supported axis order, scale and model. A multi-beam manifest must match the full fraction group. The [original-grid proxy](README_TPS_PROXY.md) remains optional.

## Supplied four-beam manifest and common profile

`manifests/srs_constancy.json` maps beam numbers to your four parsed trajectory directories. Its relative paths resolve from the **current working directory** (normally the toolkit root), or explicitly set `--path-root`.

| Original beam | Couch label | Planned MU | Original CPs | Log snapshots |
|---|---:|---:|---:|---:|
| 1 | 0° | 2624.618 | 178 | 5651 |
| 2 | 45° | 1318.006 | 98 | 2850 |
| 3 | 315° | 1329.401 | 98 | 2874 |
| 4 | 270° | 1388.165 | 98 | 2998 |

A supplied joint profile, `profiles/scale3_v5_hd120_joint_experimental.json`, pools the four uploaded mapping reports. Pooled RMS is sqrt(sum(n*RMS^2)/sum(n)) for each candidate's own comparison count; rankings are compared across the same candidate set for all beams. All six axes have distinct best candidates among the enumerated mappings. This is not a validated machine transformation. The profile is restricted to the observed v5.0 scale 3 HD120 parser metadata and matching leaf boundary widths; it is not a generic Varian convention.

| Axis | Common winning candidate | Pooled expected geometry RMS |
|---|---|---:|
| Gantry | (180 - native) mod 360 | 0.00288523 deg |
| Collimator | (180 - native) mod 360 | 0 deg |
| Couch | (180 - native) mod 360 | 0.03992737 deg |
| X jaws | (-first, second), no swap | 0.00000177 mm |
| Y jaws | (-first, second), no swap | 0.00000182 mm |
| MLCX | swap banks, negate new first, no reversal | 0.02820900 mm |

Different couch/collimator orientations resolve individual beam degeneracies. The numerical winner is not independent physical verification. The full-plan writer retains each **original static couch and collimator angle** despite stronger mapping evidence, rather than encode slight recorded encoder jitter as dynamic couch/collimator motion. Candidate expected/actual angle arrays are still saved in each mapped NPZ. Couch translations/tilt are not mapped to patient coordinates; original known static geometry is preserved. See v0.2 documentation for guard and writer limitations.

## Step 1 — full-plan preview

From your toolkit root:

```bash
python tools/rtplan/reconstruct_full_plan.py \
    --plan "../rtplans/RP.FV SRS Constancy.A5.dcm" \
    --manifest tools/rtplan/manifests/srs_constancy.json \
    --mapping tools/rtplan/profiles/scale3_v5_hd120_joint_experimental.json \
    --out ../trajectory_results/full_reconstruction_preview \
    --accept-experimental-mapping
```

The manifest must cover exactly the beam numbers in the selected fraction group. Each NPZ trajectory requires its adjacent original parser summary.json file. Duplicate paths/content, missing beams, wrong expected MU/geometry, bad model, resets, incomplete streams, unresolved pooled candidate ties, and disagreement with the selected profile fail instead of silently continuing. For every beam the tool runs the same numeric guards as v0.2 and recomputes the mapping rankings from the source RTPLAN and logs. It compares the common winning mapping to the profile. Preview checks template writer eligibility separately: a failed writer preflight is reported (no DICOM generated) without concealing the numeric diagnostic.

Outputs:

```text
full_reconstruction_preview/
├── full_reconstruction_summary.json
├── joint_mapping_summary.json
├── beam_0001/
│   ├── mapped_trajectory.npz
│   ├── mapping_summary.json
│   └── reconstruction_summary.json
├── beam_0002/ ...
├── beam_0003/ ...
└── beam_0004/ ...
```

No DICOM is written by default. Inspect the full report first: individual geometry scores, total and per-beam MU, source fractions, snapshot counts, static template coordinate decisions, writer preflight, and hold-adjacent MU.

## Step 2 — generate expected and/or recorded full research plans

Only after inspecting the preview, independently checking physical geometry/machine conventions, confirming authorized phantom data and an isolated offline Monte Carlo backend, export the log-expected reconstruction first:

```bash
python tools/rtplan/reconstruct_full_plan.py \
    --plan "../rtplans/RP.FV SRS Constancy.A5.dcm" \
    --manifest tools/rtplan/manifests/srs_constancy.json \
    --mapping tools/rtplan/profiles/scale3_v5_hd120_joint_experimental.json \
    --out ../trajectory_results/full_reconstruction_expected \
    --accept-experimental-mapping \
    --kind expected --write-dicom --confirm-phantom
```

Produces `RP_RESEARCH_FULL_expected.dcm`, with four BeamSequence items, matched fraction-group beam references, new SOP and series UIDs, preserved original beam numbers, unique research beam labels, and **one reconstructed fraction**. The source’s ten fractions remain unchanged in the original file. Each beam's total MU is its observed log-expected absolute MU from the initial value, rather than original planned MU. All source study/frame/RTSTRUCT associations and applicable static patient setup geometry are retained. Beam machine metadata and fluence mode are preserved. New plans carry `UNAPPROVED`, research descriptions and no stale prescribed dose references. The private tags are removed but this is not an anonymization operation.

`--kind actual` writes `RP_RESEARCH_FULL_actual.dcm`; `--kind both` writes separate expected and actual RP files into the same fresh directory. The original RP is read-only. Each write is followed by validation of the newly read DICOM, including checks of the source beam set and geometric/MU consistency across all beams. The output directory is only renamed into its final location following success.

**Hold handling:** previous numeric summaries show small positive MU adjacent to nonzero actual hold samples on all four beams. As in v0.2, write refuses any selected kind with positive MU at a hold endpoint until explicitly acknowledged with `--allow-positive-mu-at-hold`. Review the preview and use this acknowledgement only for authorized offline research if justified; it does NOT correct MU, establish beam-on timing, or validate a measured delivery. No such override is needed for a numeric preview.

The observed log has 14,373 snapshots across four beams (472 original TPS CPs). Reconstruction preserves every observed snapshot and zero-weight transition. Writer limitations include potential backend CP-count limits, static-only couch/collimator, no reconstructed dose timing/output, and no device carriage/hardware physics. No arbitrary compression, clipping, dose or fraction rescaling is applied. Backend requirements must be checked before submitting. The source planned RTDOSE is not retained as the reconstructed dose.

## Step 3 — independently rerun the numeric validation

```bash
python tools/rtplan/validate_full_rtplan.py \
    --plan ../trajectory_results/full_reconstruction_expected/RP_RESEARCH_FULL_expected.dcm \
    --source-plan "../rtplans/RP.FV SRS Constancy.A5.dcm" \
    --mapped-dir ../trajectory_results/full_reconstruction_expected \
    --fraction-group 1 --kind expected
```

The validator checks the exact beam/reference/mapped set; one fraction; source association and new UIDs; research designation; no stale dose/private tags; static relevant source parameters; matching active/cumulative MU and zero-MU intervals; same source MLC boundaries; serialized CP angles/jaws/leaves; per-beam and total MU. The 1e-7 numeric residual threshold is a serialization test, not a QA acceptance threshold. Backend compatibility, complete DICOM IOD compliance and dose correctness are not established.

## Recompute a joint profile from other authorized mapping reports

```bash
python tools/rtplan/compare_joint_mappings.py \
    --reports ../trajectory_results/srs_constancy/couch_*/mapping/mapping_summary.json \
    --base-profile tools/rtplan/profiles/scale3_v5_hd120_experimental.json \
    --out ../trajectory_results/joint_mapping_review
```

A profile can only be produced if the candidate sets match, all six pooled winners are distinct, and the header agrees with an explicitly supplied base profile. This does not choose a clinical mapping. The model and engineering guardrails are retained from the base; the actual metadata and boundary agreement are checked on every reconstruction.

## Tests and benchmark

```bash
PYTHONPATH=tools/rtplan python -m unittest discover -s tools/rtplan/tests -v
PYTHONPATH=tools/rtplan python tools/rtplan/tests/benchmark_full_plan.py
```

The new checks cover direct synthetic binary decoding, mapped CSV order and signs, inherited positions, both pydicom writer APIs, stale maps, malformed input, stream selection, per-beam residuals and proxy readback. The example directory contains earlier diagnostic examples and the v0.4 synthetic results. The demonstration uses illustrative data only.

## Implementation references

- [DICOM RT Beams module, including device item order and inheritance](https://dicom.nema.org/medical/dicom/current/output/chtml/part03/sect_C.8.8.14.html)
- [Control point sequence](https://dicom.nema.org/medical/dicom/current/output/chtml/part03/sect_C.8.8.14.5.html) and [rotation directions](https://dicom.nema.org/medical/dicom/current/output/chtml/part03/sect_C.8.8.14.8.html)
- [RT Series module](https://dicom.nema.org/medical/dicom/current/output/chtml/part03/sect_C.8.8.html) and [Frame of Reference module](https://dicom.nema.org/medical/dicom/current/output/chtml/part03/sect_C.7.4.html)
- [pylinac log analyzer](https://pylinac.readthedocs.io/en/latest/log_analyzer.html). This project tests one synthetic v5 layout. The joint profile comes from project data, with no claim of general v5 support.
