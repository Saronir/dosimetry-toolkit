# Original-CP-grid research proxy

The proxy reads full-resolution mapped outputs. Version 0.4 checks per-beam map hashes on new reconstructions, flags older outputs without hashes, and shares the corrected DICOM writer. To compare an exported proxy with the original full-resolution inputs, use [check_reconstruction.py](check_reconstruction.py) with `--proxy` as shown in the [quick start](../../README.md).

Use an isolated, authorized phantom research environment. The proxy is lossy, has no established dose equivalence, and has not been validated for clinical use or TPS acceptance.

## Why

The rejected expected reconstruction had 14,373 snapshots (472 original CPs).
Its early zero-weight startup samples caused CW/CC/NONE changes that the target
importer rejected. Two beams even had a short opposite-direction first
positive-MU interval. Merely replacing direction tags risks encoding 360-degree
rotations where successive angles coincide. See DICOM PS3.3 C.8.8.14.5 and
C.8.8.14.8.

## Numeric preview (no DICOM)

From the main toolkit directory, use the original RTPLAN and the output
directory of the previous full reconstruction, not the rejected RP:

```bash
python tools/rtplan/reconstruct_tps_proxy.py \
  --plan "../rtplans/RP.FV SRS Constancy.A5.dcm" \
  --mapped-dir ../trajectory_results/full_reconstruction_expected \
  --out ../trajectory_results/tps_proxy_expected_preview \
  --kind expected --accept-experimental-mapping
```

This requires the existing full_reconstruction_summary.json and each
beam_NNNN/mapped_trajectory.npz. The original source-plan SHA256 must match.
The user may need to adjust the paths to their actual working directory.

Inspect tps_proxy_summary.json. In particular:
- raw and proxy control-point counts and final per-beam MU;
- pre-/post-irradiation zero-MU intervals omitted from the proxy, interior
  zero-MU intervals omitted, opposite-direction positive-MU intervals;
- proxy_vs_raw_irradiating_endpoint_residuals (max, RMS and signed mean,
  in degrees or mm, not a dose-weighted or dose difference metric);
- proxy_vs_original_plan_cp_residuals at the original plan weights.

Only after that inspection, independent assessment of the mapping and geometry,
and confirmation that the environment is isolated non-clinical phantom research,
the optional DICOM write uses a separate new output directory:

```bash
python tools/rtplan/reconstruct_tps_proxy.py \
  --plan "../rtplans/RP.FV SRS Constancy.A5.dcm" \
  --mapped-dir ../trajectory_results/full_reconstruction_expected \
  --out ../trajectory_results/tps_proxy_expected \
  --kind expected --accept-experimental-mapping \
  --write-dicom --confirm-isolated-phantom-research
```

This writes RP_RESEARCH_TPS_PROXY_expected.dcm, plus the report and the actual
resampled arrays used for numeric validation. The original snapshots remain
available in the prior reconstruction. For actual mode choose `--kind actual`
and new directory names. Positive MU adjacent to a nonzero hold remains an
explicit write gate; the existing `--allow-positive-mu-at-hold` acknowledgement
does not correct the data and must not be used to bypass assessment.

## Representation

For each source beam, require an original single-direction arc with strictly
increasing CP weights. Evaluate each mapped axis at the original normalized MU
grid scaled by the logged total MU. Use the last initial zero-MU snapshot as
the first geometry and the first final-MU snapshot as the final geometry.
Interpolate interior angular values on the shortest local arc and interpolate
jaws/leaves linearly. An exact ambiguous interior duplicate MU target is rejected.
The serialized angles must be strictly monotonic in the original arc direction
between CPs, with direction NONE only at the final CP. If this fails, export is
refused rather than forcing flags, deleting positive MU or editing gantry
angles. The proxy is a lossy approximation: unresolved motion within intervals,
including the small initial reversals, is represented by interpolation, not
explicitly modeled. The reported residuals quantify the geometry approximation
under an interpolation assumption, not a guarantee of dose equivalence.
No clipping, smoothing, dose computation, or clinical acceptance criterion is
applied. The full-resolution arrays remain the preferred inputs to a research
MC engine capable of representing their sampling.

The output uses separately generated UIDs, research-only labelling, unapproved
status, one reconstructed fraction, and no retained stale dose references.
OperatorsName is included with an empty Type 2 value. Readback validates the
proxy arrays, not the original snapshots or actual TPS dose. Test use is only
in isolated non-clinical research; not import into a clinical treatment system.

## Regression tests

```bash
PYTHONPATH=tools/rtplan python -m unittest discover -s tools/rtplan/tests -v
```

Includes startup/reversal and CW/CC wrap tests, four-beam DICOM readback,
write guard, ambiguous plateau and nonmonotonic proxy rejection, original file
hash and hold-adjacent positive MU checks. Synthetic tests only.
