# Matched water transport benchmark

Use `water-benchmark` to compare analogue transport, directional splitting of incident photons, photon cross-section enhancement in water (XCSE), and both techniques together. The transport is native EGSnrc with the static research head used by [water-study](WATER.md). All four arms use the same incident records, head, field, water grid, physics settings and scoring volumes. There is no absolute dose or clinical commissioning claim.

## Run a pilot

Start in the repository root with the dosimetry environment active and your EGSnrc environment sourced. Use the actual location of your binary.

```bash
export PYTHONPATH="$PWD/src"
phsp=../phase_space/TrueBeam/6X/Varian_TrueBeam6MV_02.IAEAphsp
python -m dosimetry truebeam-check "$phsp"
python -m dosimetry water-benchmark --truebeam "$phsp" \
    --records 500000 --repeats 16 --workers 8 --split 4 --xcse 4 \
    --out results/water-vr
```

This schedules 8 million distinct records, 8 million per arm and 32 million record reads across four arms, plus the work of splitting and XCSE. The arms run sequentially, with up to eight simultaneous jobs inside each. Use `--prepare` for a dry run. Lower `--workers` if memory is limited. The native build runs once under `/tmp`, prints periodic status and leaves `build.log`. During transport the progress display estimates remaining time for the current arm from new input records, including partial jobs. The counter advances every 10,000 records and at job completion. Record throughput can fall while dose precision per CPU second improves.

```bash
python -m dosimetry water-benchmark --resume --workers 8 --out results/water-vr
python -m dosimetry water-benchmark --analyze --out results/water-vr
```

Resume verifies completed jobs and runs missing ones. Offline analysis reads saved tallies, logs and settings. Both commands reuse the stored input settings. Keep each source pair unchanged until all transport is complete. Run a new benchmark in a fresh folder for another pair of factors. A job needs at least 1,000 records in multiples of 100. `--repeats` counts disjoint jobs **per input part per arm** with a minimum of two. Aim for enough jobs and nonzero scores for the observable of interest. At low counts an apparent efficiency advantage can reverse on a fresh slice.

## Use several input parts

The [IAEA binary directory](https://www-nds.iaea.org/phsp/photon/Varian_TrueBeam_6MV/) and [header directory](https://www-nds.iaea.org/phsp/photon1/) store the two file types separately. Keep one matching `.IAEAheader` beside each `.IAEAphsp`. The IAEA header for 06 has an extra underscore in its URL. The local header should be named `Varian_TrueBeam6MV_06.IAEAheader`. Preserve existing header bytes, including whitespace, when replaying a study.

| Part | Binary | Published header | Bytes | Available after reserving record zero |
| --- | --- | --- | ---: | ---: |
| 01 | [Binary 01](https://www-nds.iaea.org/phsp/photon/Varian_TrueBeam_6MV/Varian_TrueBeam6MV_01.IAEAphsp) | [Header 01](https://www-nds.iaea.org/phsp/photon1/Varian_TrueBeam6MV_01.IAEAheader) | 1,309,442,500 | 52,377,699 |
| 02 | [Binary 02](https://www-nds.iaea.org/phsp/photon/Varian_TrueBeam_6MV/Varian_TrueBeam6MV_02.IAEAphsp) | [Header 02](https://www-nds.iaea.org/phsp/photon1/Varian_TrueBeam6MV_02.IAEAheader) | 1,309,605,600 | 52,384,223 |
| 03 | [Binary 03](https://www-nds.iaea.org/phsp/photon/Varian_TrueBeam_6MV/Varian_TrueBeam6MV_03.IAEAphsp) | [Header 03](https://www-nds.iaea.org/phsp/photon1/Varian_TrueBeam6MV_03.IAEAheader) | 1,307,564,225 | 52,302,568 |
| 04 | [Binary 04](https://www-nds.iaea.org/phsp/photon/Varian_TrueBeam_6MV/Varian_TrueBeam6MV_04.IAEAphsp) | [Header 04](https://www-nds.iaea.org/phsp/photon1/Varian_TrueBeam6MV_04.IAEAheader) | 1,311,933,325 | 52,477,332 |
| 05 | [Binary 05](https://www-nds.iaea.org/phsp/photon/Varian_TrueBeam_6MV/Varian_TrueBeam6MV_05.IAEAphsp) | [Header 05](https://www-nds.iaea.org/phsp/photon1/Varian_TrueBeam6MV_05.IAEAheader) | 1,303,510,450 | 52,140,417 |
| 06 | [Binary 06](https://www-nds.iaea.org/phsp/photon/Varian_TrueBeam_6MV/Varian_TrueBeam6MV_06.IAEAphsp) | [Header 06](https://www-nds.iaea.org/phsp/photon1/Varian_TrueBeam_6MV_06.IAEAheader) | 1,311,278,650 | 52,451,145 |

Pass the binaries as separate arguments. The following Bash array selects only parts present in a folder. The same syntax works for `water-study`.

```bash
dir=../phase_space/TrueBeam/6X
parts=("$dir"/Varian_TrueBeam6MV_0[1-6].IAEAphsp)
python -m dosimetry water-benchmark --truebeam "${parts[@]}" \
    --records 500000 --repeats 4 --workers 8 \
    --split 4 --xcse 4 --out results/water-vr-parts
```

The source files stay separate. No record crosses a file boundary or recycles. Each part contributes the same number of records. Job order cycles over the supplied parts. A shared `--offset` applies separately to each file, and each part must have enough unused records for its requested jobs. Duplicate part indices or binary hashes are rejected. `--match` can inherit an A19 field and offset if the matching source and header are among the inputs. Only that part is matched to the A19 calculation. Without it, `--jaws-mm` and `--leaves` use the water-study conventions. Use `--pitch-mm` and `--dz-mm` to change the default 2 mm voxel steps.

For example, if you already analyzed records 1 through 40,000,000 of part 02, an eight-million-record pilot on that part can use `--offset 40000001`. Use the same offset only on parts with room for the requested slices.

## What the two controls do

* **Directional splitting** projects forward incident photons onto the water entrance, 100 mm depth and the exit. A photon whose ray meets the central cross at any of these planes starts N independent downstream showers with the incident state and weight divided by N. Other particles travel once. Every copy traverses the full head. The code does not redirect the photon, change the angular distribution or count copies as independent source histories.
* **Water XCSE** shortens the photon mean free path by a factor F in selected voxels. A candidate collision creates a branch of weight w/F. Charged daughters keep this weight. Photon roulette chooses the scattered photons with probability 1/F and restores their weights, or continues the incident photon unchanged. There is no enhancement in the jaws, MLC or air. See the [EGSnrc XCSE description](https://nrc-cnrc.github.io/EGSnrc/doc/pirs898/egs_chamber.html) and [NRC user codes, section 3.6](https://nrc-cnrc.github.io/EGSnrc/doc/pirs702-egsnrc-codes.pdf).
* Both selectors use a cross centered on the beam axis. Its arms extend 75 mm from the center with a 12 mm half-width. A water voxel is selected by its center. Changing field size leaves this efficiency region fixed. Dose scoring covers the full tank. For unusual fields, inspect the selected-event counts.
* The combined arm applies directional source splitting first and the regional interaction rule during photon transport. It uses a private scorer and a private MORTRAN macro. The generic egs_chamber photon-splitting switch remains disabled. The software limits for N and F are 64 and 128. Use factors greater than one for a benchmark. Standalone `water-study` accepts one for either or both factors and defaults to analogue.

## Interpret the output

Each arm contains a complete water study. The top-level `report` directory holds the comparison.

| Output | Interpretation |
| --- | --- |
| `efficiency.png` and `efficiency.csv` | Relative SE, FOM ratios, paired percentage differences from analogue and transport cost |
| `convergence.png` and `convergence.csv` | Cumulative dose and D100/D15 by record count, with relative SE against CPU time |
| `peak-comparison.csv` | Sampled and fitted peak depths, bootstrap intervals, peak selection excess and fitted-peak PDD at 100 mm |
| `depth-dose.png` | Full depth curve, buildup and paired residuals against a common fixed-depth convention |
| `x-profiles.png`, `y-profiles.png` | Profiles at 15, 50, 100, 150, 200 and 250 mm depth |
| `x-paired.png`, `y-paired.png`, `curves.csv` | Pointwise differences and paired SE in percentage points |
| `jobs.csv` | Part, half-open record range, staged slice hash, seeds, CPU, event counts and raw job scores |
| `timing.csv`, `summary.json` | Per-arm counters, records per CPU second, geometry, source hashes, uncertainty and limitations |

The raw CAX scores average 10 × 10 × 8 mm at 15, 100 and 250 mm depth. The X and Y scores use a 6 mm window at +30 mm, 10 mm across the strip and 8 mm thick, centered at 100 mm depth. All dimensions use voxel overlap weights. Three additional observables are D100/D15 and the two off-axis scores divided by D100. The depth plot uses the 15 mm slab to avoid giving each arm a different noisy reference maximum. The X and Y profiles use a common 10 × 10 mm reference square within each depth and arm. Always inspect the raw dose metrics too, since normalization can hide a scale error.

For each endpoint the figure of merit is `1 / (T × u_rel²)`, where T is summed process CPU seconds from native scoring initialization to output and u_rel is the fractional SE of the pooled estimate. This excludes compilation, Python staging, compression and plotting. The analogue ratio is 1. Values above 1 indicate better estimated precision per unit CPU. The relative variance reduction column divides squared fractional SE for analogue by squared fractional SE for the technique. Divide this gain by the relative CPU cost to obtain the FOM ratio. Hold the system load and settings steady when comparing performance. Timing varies with hardware, scheduling and source distribution.

Each record interval is shared across arms with a distinct downstream random stream. Ratios use pooled means. The analysis propagates the numerator and denominator together and pairs fluctuations between arms by record interval. The FOM interval uses 1,500 paired within-part bootstrap resamples at fixed CPU time. It requires at least eight jobs and 95% usable draws. Sparse or degenerate scores do not receive an efficiency estimate. The intervals are exploratory and pointwise. Inspect any systematic dose discrepancy with more records and independent input parts before making an efficiency choice. The files lack original primary identifiers, and splitting cannot remove [finite phase-space uncertainty](https://doi.org/10.1118/1.2795842).

## Reuse an arm for the full water report

```bash
python -m dosimetry water-study --analyze --out results/water-vr/xcse \
    --report results/water-vr/xcse/analysis
```

This regenerates the fitted peak, field metrics, source visibility, LCPE diagnostics and optional measured-scan comparison from that arm. Substitute `analogue`, `split` or `combined` as needed. No transport is repeated.

```bash
python -m pytest -q tests/test_water_study.py tests/test_water_variance.py
DOSIMETRY_TEST_CHAMBER=1 python -m pytest -q tests/test_water_study.py tests/test_water_variance.py
```

The native tests use generated input, run all four arms with two parts, compare the disabled controls voxel by voxel with the previous scorer and exercise offline replay. A generated fixture can be explicitly labeled with `--generated-fixture`. Neither fixture agreement nor a single benchmark establishes clinical validity.
