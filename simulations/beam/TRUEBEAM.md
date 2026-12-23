# TrueBeam 6X and the three matched A19 scores

Use one cylindrical 6 MV phase-space file for a static lower-head research model. A shared EGSnrc shower passes through the jaws and MLC before scoring the central water cube, the same water in the air-cavity shape and air in the A19 model. The default field is 10 × 10 cm at 100 cm SSD. The three scores are centred at 10 cm depth.

The output is **Gy per sampled phase-space record** and dimensionless ratios. No calibration coefficient, output factor or MU scaling is applied. The model has no machine commissioning or clinical validation.

## Get one file pair

Start with part 02. In a web browser save both files under the same basename in `~/Downloads`. If the header opens as text, save the original plain text with the exact extension.

- [Varian_TrueBeam6MV_02.IAEAphsp](https://www-nds.iaea.org/phsp/photon/Varian_TrueBeam_6MV/Varian_TrueBeam6MV_02.IAEAphsp) (1,309,605,600 bytes)
- [Varian_TrueBeam6MV_02.IAEAheader](https://www-nds.iaea.org/phsp/photon1/Varian_TrueBeam6MV_02.IAEAheader)

The [IAEA binary directory](https://www-nds.iaea.org/phsp/photon/Varian_TrueBeam_6MV/) and [header directory](https://www-nds.iaea.org/phsp/photon1/) are separate. Browser checks can block command-line downloads. An existing pair from another machine works too. Never concatenate parts. Keep the pair at a stable path while a study is in progress.

From the repository root, with the dosimetry environment active, use the following commands to store a private copy outside the checkout and inspect it. The copy command leaves existing files intact.

```bash
export PYTHONPATH="$PWD/src"
dir="$HOME/projects/dev/dosimetry/phase_space/TrueBeam/6X"
mkdir -p "$dir"
cp -n ~/Downloads/Varian_TrueBeam6MV_02.IAEA{header,phsp} "$dir/"
phsp="$dir/Varian_TrueBeam6MV_02.IAEAphsp"
python -m dosimetry truebeam-check "$phsp"
```

The preflight reads both files without changing them. It checks the 2011 series (IAEA indices 700–705), byte order, fixed unit weights, record layout, published byte counts, species populations, coordinates, energies, direction cosines and missing primary flags. The check computes local SHA-256 fingerprints for subsequent runs. The IAEA CHECKSUM field is a byte count. The hashes detect later file changes and cannot establish vendor authenticity.

For 02, expect 52,384,224 whole 25-byte records, one fewer than the published PARTICLES field. The header gives a mean photon energy of about 1.231 MeV. Compare this with the mean computed by the check. All six published headers have that discrepancy. The loader checks the exact byte count for each index, rejects a truncated file and reserves record zero because the first particle in this series can have a corrupt type. It reports the reserved type separately and permits a per-species difference of at most three entries from the header after this exclusion. The native IAEA reader handles near-tangent direction roundoff. Values of u² + v² above 1.000002 fail validation. Other formats, including planar phase spaces, FFF and files with primary flags, need a separate importer.

## Run

Transport requires a sourced EGSnrc installation with `egs_chamber`, the standard `iaea_phsp_source` and `egs_transformed_source` plugins and PEGSless density files. The validator and analysis only need the Python toolkit. Use a new output directory for each new study.

```bash
command -v egs_chamber
python -m dosimetry a19-study --truebeam "$phsp" \
    --records 1000000 --repeats 4 --workers 4 --xcse 64 \
    --run --out results/a19-6x
xdg-open results/a19-6x/collimation.png
xdg-open results/a19-6x/comparison.png
xdg-open results/a19-6x/convergence.png
```

Each job consumes one million records from a different contiguous portion of the same file. The first run is a transport check. Small scores and ratios may have large uncertainties. When a job has no dose in one volume, increase records per job in a fresh study. Do not drop low-scoring runs.

For a further 48 million records on part 02 after the four million above, choose new source ranges and seeds.

```bash
python -m dosimetry a19-study --truebeam "$phsp" \
    --offset 4000001 --records 2000000 --repeats 24 --seed 7001 \
    --workers 8 --xcse 64 --run --out results/a19-6x-48M
```

- `--records` is per job, at least 1,000 and divisible by 100. The zero-based `--offset` defaults to 1. Ranges are half-open. The runner rejects overrun before transport. Workers never recycle particles. Separate invocations can reuse the same range, so keep their uncertainties separate.
- `--workers` controls concurrent jobs. Budget approximately 25 bytes per record per active job in /tmp for the temporary input slices, plus engine memory and output. For four workers at one million records each, this is about 100 MB of temporary phase space.
- Omit `--run` to stage the inputs and inspect `collimation.png`. The runner creates temporary `tb6x.IAEA*` files at execution. Use `--resume` to run staged jobs or retry unfinished jobs. Each retry starts the same slice from the beginning.
- `--analyze` verifies the stored native logs, receipts and checkpoints and regenerates the reports offline. Both modes use saved settings.

```bash
python -m dosimetry a19-study --resume --workers 4 --out results/a19-6x
python -m dosimetry a19-study --analyze --out results/a19-6x
```

## Change the aperture

Set `--jaws-mm X1 X2 Y1 Y2` at 100 cm from target. The default edges are −50, +50, −50, +50 mm. The leaf pairs are parked at ±160 mm by default. Use `--leaves` with a JSON array of 60 ordered [left, right] pairs in mm, from negative to positive Y. Equal positions close the row. There are no motor offsets. The following asymmetric example checks the axes. It uses a separate study directory and only stages the decks.

```bash
mkdir -p results
python - <<'PY'
import json
from pathlib import Path
tips = [[-25 - .5*i, 20 + .3*i] if 12 < i < 46 else [0, 0] for i in range(60)]
Path("results/a19-test-leaves.json").write_text(json.dumps(tips))
PY
python -m dosimetry a19-study --truebeam "$phsp" \
    --jaws-mm -60 40 -35 55 --leaves results/a19-test-leaves.json \
    --out results/a19-6x-shaped
xdg-open results/a19-6x-shaped/collimation.png
```

## Geometry and assumptions

The supplied source is cylindrical and scored above the jaws. The original IAEA +X axis follows the upper jaws. The chosen right-handed map in cm is (x, y, z) = (−Y, X, Z − 110) and (u, v, w) = (−V, U, W). Positive Z points downstream. The transform retains each recorded depth, signed longitudinal direction, kinetic energy, charge and weight. Photons, electrons and positrons are transported. The existing straight-line photon analysis command is separate. No primary collimator, filter or target is added downstream of the file.

| Component | Distance from target | Model |
|---|---:|---|
| Phase space | 17.77–27.35 cm | Cylindrical IAEA records |
| Upper Y jaws | 29–35 cm | Focused alloy slabs |
| Lower X jaws | 37–43 cm | Focused alloy slabs |
| MLC | 48–54.9 cm | 60 focused pairs, 14 × 5 mm, 32 × 2.5 mm, 14 × 5 mm |
| Water surface | 100 cm | 30 cm water cube |
| Scoring centre | 110 cm | 4 mm reference cube by default, 0.620 cm³ virtual and gas masks |

The axial placements and jaw thicknesses are illustrative dimensions from the toolkit head model. The nominal leaf pitch and 6.9 cm thickness follow [Bergman et al., Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC5711057/). Both collimators use the EGSnrc Mallory 2000 approximation (95% W, 3.5% Ni, 1.5% Cu by mass at 18 g/cm³). The envelope spans ±40 cm to contain the source. The upper-jaw axis convention and sign require local checks before asymmetric beam comparisons.

EGSnrc transports through material and air openings, including scatter and transmission. The simplified MLC has focused flat ends, solid material outside the leaf span, no interleaf gaps, tongue-and-groove detail or leaf offsets. The head omits the baseplate, exit window and monitor backscatter response. There is no motor model, motion or trajectory-log mapping. Compare measured profiles, PDDs, transmission and output factors before drawing conclusions about any specific linac.

## Statistics and verification

The source lacks original primary identifiers. See the [documented IAEA reader issue](https://opentopas.readthedocs.io/en/latest/examples-docs/PhaseSpace/ReadVarian.html). In each disposable copy a negative energy marks the start of each group of 100 consecutive records for EGSnrc. The native reader returns the energy magnitude. These are statistical batches. The original primary histories cannot be recovered. The local ORIG_HISTORIES equals the number of sampled records, giving dose per record. The distributed header's 1,147,392,000 primaries are preserved separately as provenance.

Each block produces a vector of three accumulated energy scores. The code pools the sums, squared sums and all three cross products over blocks. It divides the mean block energy by 100 and by the appropriate mass before unit conversion. Both the direct ratio and product variances include the shared-score covariance. Reported errors assume independent blocks and exclude latent phase-space uncertainty, source correlations between blocks and systematic uncertainties. Neither a beam quality correction nor a calibration to Gy/MU follows from these ratios.

The [matched-study guide](MATCHED.md) describes intermediate phase-space scoring and correlated sampling. Explicit local XCSE region lists keep the head and bulk tank outside enhancement. Both cone stacks use a 100 nm boundary tolerance for single-precision IAEA direction roundoff. Geometry errors still stop the run.

The CLI writes `source_check.json`, `study.json`, `engine.json`, per-job input, log, checkpoint and completion record, `summary.json`, CSV tables and plots. The source path in study metadata is local. Keep it private if it contains identifying information. `runs.csv` records the actual index intervals and scratch fingerprints. The legacy study settings key `histories` holds the record count per job in the IAEA schema. Results use `records` and `statistical_blocks`.

The native tests use generated records and independent aperture calculations. No phase-space files are bundled.

```bash
DOSIMETRY_TEST_CHAMBER=1 python -m pytest -q tests/test_truebeam.py tests/test_matched.py
```
