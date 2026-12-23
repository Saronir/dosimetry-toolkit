# Verification of toolkit v0.8.0

## CT voxel transport

The [CT test](simulations/ct/README.md) used an artificial 84-slice series and a seven-insert calibration. At 5 mm resolution the grid contains 68,921 voxels and 4,681.047 g. The medium counts are 27,684 air, 8,006 lung, 30,417 water, 1,241 tissue and 1,573 bone. The synthetic inserts are uniform by construction, so the measured zero standard deviations provide no information about real scanner noise.

The native regression compares the original water volume with a density-one water EGSphant under identical source and RNG settings. Every dose and uncertainty voxel agreed exactly in the test build. Changing density while holding water composition constant changed distal dose. Another test exercises restart using only the saved phantom. DICOM tests cover signed input, reversed slice order, flipped and transposed planes, padding, partial volumes, non-monotonic calibration, tampering and the asymmetric superior marker.

The final arc ran 44 active positions × 400,000 histories, with 4 beam-off positions omitted. Across 1,681 non-air voxels at or above half the non-air peak, median propagated relative uncertainty was 5.80% and the 95th percentile was 6.82%. The largest difference between summed float32 display increments and the full-precision normalized volume was below 3 × 10⁻⁸. These figures describe this synthetic experiment only. No scanner, linac or treatment workflow was commissioned.

Run `DOSIMETRY_TEST_EGS=1 python -m pytest -q` with the optional CT, log and test dependencies installed. The four CTest targets include offscreen regression checks for both CT and water playback.

## Verification of toolkit v0.7.0

## Synthetic rotating head

The [reference arc](simulations/arc/README.md) completed all 44 active steps with 17.6 million total histories. The final decks use native EGS++ angle input. An earlier matrix representation lost precision through text formatting and triggered an EGSnrc rotation warning. The checker now rejects that diagnostic. All distributed results were rerun with native angles and verified from the extracted archive.

In a separate offset-aperture test with 60,000 histories per position, the centroid at zero angles was +18.39 mm on X. With gantry at 90° the corresponding component was +18.91 mm on Z. With only the collimator at 90° it was +18.97 mm on Y. The regression tests check all four cardinal gantry positions, beam holds, reverse sweeps, restart, tampering, normalization and independent uncertainty propagation.

The Python suite with native EGSnrc enabled passed 175 tests plus 42 subtests. All three CTest targets passed in a Qt 5 offscreen build. The arc test checks orthogonal slice intersections, fractional MU weighting, playback controls, and unchanged dose pixels at 8, 9 and 10 seconds with moving hardware. These are software tests on synthetic input.

```bash
DOSIMETRY_TEST_EGS=1 python -m pytest -q
cmake -S tools/linac-viewer -B tools/linac-viewer/build -DCMAKE_BUILD_TYPE=Release
cmake --build tools/linac-viewer/build --parallel 2
ctest --test-dir tools/linac-viewer/build --output-on-failure
```

## Verification of toolkit v0.6.1

The [convergence study](simulations/motion/study/README.md) includes the results and exact definitions. A full run using all three patterns completed 45 deliveries and 987 native egs_app states. The extracted archive was verified by regenerating the input decks, rereading the individual 3ddose files, independently recombining them and comparing the tables. The packaged results include three independent runs per condition. There is no machine or clinical validation.

The local suite passed with native tests enabled, including the v0.6 midpoint regression, independent integer opening checks, fixed-region statistics, seed uniqueness, restart and tampering tests. The Qt viewer was built with Qt 5 and used in offscreen mode to open each of the three generated synthetic trajectories. The `bands` midpoint image matched the snapshot opened directly from the reference simulation's machine and delivery files.

```bash
DOSIMETRY_TEST_EGS=1 python -m pytest -q
```

## Moving leaf tests from v0.6.0

The [moving leaf tests](simulations/motion/README.md#reference-run) cover exact exposure, simulated beam holds, sampled transport and dose readback. The full Python test suite passed with native EGSnrc tests enabled, including the earlier static cases.

## Static head tests from v0.5.0

See the [synthetic linac verification](simulations/synthetic_head/VERIFICATION.md) for the current Monte Carlo results, engine version, geometry checks and limitations. The earlier RT Plan checks follow below.

## RT Plan and viewer verification for v0.4.0

The toolkit combines the uploaded source tree, RT Plan toolkit v0.3.2 and linac viewer v0.1 with a shared trajectory mapping and independent playback and readback entry points.

## Test scope

The A5 summaries supplied the four beam sizes. The source A5 plan, its raw logs, mapped arrays and an exported A5 RP were unavailable. All measurements below are from **synthetic** data. The fixture uses bidirectional arcs, a wrap through zero, a zero-MU interval, changing jaws and tips, static-axis encoder deviations and a small negative recorded gap. These are software tests. They cannot establish physical delivery, TPS compatibility, patient registration or dose equivalence.

| Test environment | Result |
|---|---|
| Python 3.12, pydicom 2.4.5, pylinac 3.51.0 | 115 passed, including a synthetic VOSTL input test |
| Python 3.12, pydicom 3.0.2 | 114 passed, one binary decoder test skipped due to the pylinac version constraint |
| C++20 and Qt 5 | Numerical core and offscreen viewer smoke tests passed |
| Qt 5 and VTK 9 | Optional 3D source compiled and linked manually. An OpenGL context was unavailable for a rendering test |
| Mapped animation | Encoded a short 1280 × 720 H.264 clip and checked it with ffprobe |
| DICOM file checks | dciodvfy identified all eight files as RTPlan and returned exit status 0 with no diagnostic messages |

## Four-beam readback

The size-matched fixture generates synthetic trajectories as arrays. A separate short binary fixture exercises the VOSTL parser. Each pydicom version wrote four plans. The saved files were reopened and compared with the full arrays or a recomputed proxy at the original control points. Both versions returned identical [numeric reports](tools/rtplan/example/synthetic_v04_checks.json).

| Stream | Representation | Total control points | Total MU | Total MU difference on readback |
|---|---|---:|---:|---:|
| Expected | Full | 14,373 | 6,660.166 | 0 |
| Recorded | Full | 14,373 | 6,660.142 | 0 |
| Expected | Proxy | 472 | 6,660.166 | 0 |
| Recorded | Proxy | 472 | 6,660.142 | 0 |

The largest per-control-point cumulative MU difference on readback was 1.31 × 10⁻⁹ MU or less. Maximum absolute leaf and angle readback differences were below 10⁻⁹ mm and 10⁻⁹° respectively. Those values measure serialization precision against each requested representation.

Reducing the trajectory to 472 points also changes geometry between points. Reinterpolating the **recorded proxy** at the raw irradiating endpoints gave maximum differences of 0.036762 mm for MLC tips and 0.004101° for gantry. On the expected stream they were 0.030233 mm and under 0.000001°. These fixture-specific values are independent of the readback errors. See the report for beam-wise detail, reversals, negative gaps and hold information.

## Reproduce

Use the [root instructions](README.md#reproduce-the-checks) in a clean environment. Set `OUT` to the new synthetic output directory. Run from the toolkit root. The example below checks the recorded files. Repeat with `kind=expected` for the other stream. The last command needs a separate installation of dicom3tools.

```bash
OUT=../trajectory_results/test_v04
kind=actual
python tools/rtplan/check_reconstruction.py --source-plan "$OUT/source.dcm" \
    --mapped-dir "$OUT/full" --kind "$kind" \
    --rp "$OUT/full/RP_RESEARCH_FULL_$kind.dcm"
python tools/rtplan/check_reconstruction.py --source-plan "$OUT/source.dcm" \
    --mapped-dir "$OUT/full" --kind "$kind" --proxy \
    --rp "$OUT/proxy_$kind/RP_RESEARCH_TPS_PROXY_$kind.dcm"
for file in "$OUT"/*/RP_RESEARCH*.dcm
do
    dciodvfy "$file"
done
```

The independent file checker examines the serialized DICOM object. Numeric RP validation shares the toolkit's mapping and proxy code. A common coordinate or interpolation error can survive both checks. The display and DICOM writer preserve different static-axis choices as described in the [coordinate contract](tools/linac-viewer/docs/FORMAT.md). No exported files were imported into a TPS.
