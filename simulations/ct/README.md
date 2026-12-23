# CT voxel phantoms for synthetic arcs

Use the same synthetic head, beam spectrum and rotating delivery with either the v0.7 water cube or a CT-derived volume. The included test series consists of an artificial cylinder with known-density inserts. It exercises the software pipeline. All reported doses are relative dose to the assigned medium. The toolkit has no scanner-specific commissioning data, patient registration or clinical dose calibration.

![Synthetic CT overlay with head and MLC playback](preview.png)

## Open the included run

From the toolkit root run `bash run-ct.sh view` and press **Space**. The first launch builds the Qt viewer using a C++20 compiler, CMake and libxml2. On Ubuntu install any missing dependencies with `sudo apt install build-essential cmake libxml2-dev qtbase5-dev`. Playback needs Python 3.10+ and the included files. The DICOM reader and EGSnrc are optional for playback.

Choose a plane and slice, then hover over any voxel to inspect the mean HU, mass density and transport medium. The layer selector provides the following views.

| View | Interpretation |
|---|---|
| CT + accumulated or final dose | CT with material boundaries. Air is masked. Percentages reference the final maximum outside the air medium. |
| CT numbers | Volume-averaged HU, displayed between −1000 and +1000. Hover reads the unclipped value. |
| Mass density | Transport density in g/cm³, averaged after applying the calibration to each input voxel. |
| Material map | Discrete PEGS medium assigned to each output voxel. |
| Accumulated or final dose | All scored voxels including air, relative to the final global 3D peak. |

The overlay hides air because a sparse energy deposition in a very small mass may dominate the maximum. Native scores retain those voxels. The 8–10 s beam hold freezes accumulation while the gantry and leaves continue moving. The left panel shows the central XZ section even if you select another plane on the right.

## Reproduce the example

The following commands install the Python extras, create 84 synthetic DICOM slices, measure seven insert ROIs and convert the series. The image simulation is deterministic apart from newly generated DICOM UIDs. It includes signed pixels, two slope/intercept pairs, non-square pixels, reversed file order and an asymmetric marker.

```bash
python -m pip install -e '.[ct]'
bash run-ct.sh make-demo
bash run-ct.sh check-phantom results/ct-input/prepared
cat results/ct-input/fit/measurements.csv
PHANTOM=results/ct-input/prepared bash run-ct.sh preview
bash run-ct.sh view results/ct-preview
```

The geometry preview allows inspection of HU, density and material before transport. For the 44-position run, source a working EGSnrc environment with `egs_app`, stock 700icru data, transformed geometry and source libraries, and an EGS++ XYZ reader supporting EGSphant densities.

```bash
PHANTOM=results/ct-input/prepared WORKERS=6 bash run-ct.sh run
bash run-ct.sh check
bash run-ct.sh view results/ct-arc
```

Use `bash run-ct.sh resume` with the same `OUT` after an interrupted run. A saved run is self-contained. Resume uses its saved phantom and checksums. Use fresh output directories for new runs. For a quick test use `OUT=results/ct-short bash run-ct.sh run --steps 12 --histories 20000`. With no phantom specified, run and preview use the bundled demonstration. An explicit directory is required to view your own run.

## Use a local, de-identified test phantom

Keep local scans, measurements, calibration files and derived volumes private. A voxel grid or screenshot may retain identifiable anatomy even when names and DICOM UIDs are absent. Place local outputs under the ignored `results/` directory. Use a separate directory for each input series. The toolkit performs no DICOM network transfers.

1. **Supply known mass densities.** Start from [inserts.json](inserts.json) and replace the example values with reference insert centres in patient LPS millimetres, ROI radii in millimetres, and known physical mass densities in g/cm³ for the local phantom. Set `purpose` to `local-research`. Choose your material bands explicitly. Relative electron density and mass density have different definitions.
2. **Measure a reference scan.** The calibration command selects voxel centres in each sphere and records sample count, mean HU, sample standard deviation and range. It rejects overlapping, clipped or padded ROIs, fewer than two samples and non-monotonic reference points. Review the table and scan protocol. This command does not establish scanner compatibility or automatically detect inserts.
3. **Convert another scan.** Supply the reference calibration explicitly, or provide an existing measured piecewise-linear table matching the [calibration schema](example-calibration.json). Select the origin using either `--iso-lps-mm L P S` or `--centre-volume`. Numerical examples below use a placeholder local folder structure.

```bash
bash run-ct.sh calibrate --dicom /path/to/reference-ct --reference /path/to/insert-rois.json
cat results/ct-fit/measurements.csv
bash run-ct.sh import --dicom /path/to/test-ct \
    --calibration results/ct-fit/calibration.json --centre-volume
bash run-ct.sh check-phantom
PHANTOM=results/ct-phantom OUT=results/local-preview bash run-ct.sh preview
bash run-ct.sh view results/local-preview
```

After inspecting orientation, extent, densities and material assignments, run with `PHANTOM=results/ct-phantom OUT=results/local-arc bash run-ct.sh run`. Use `bash run-ct.sh check results/local-arc` and `bash run-ct.sh view results/local-arc` to inspect the result.

### Coordinate and calibration rules

- The reader accepts one regular, axis-aligned axial series of classic single-frame CT Image Storage instances. Flips and 90° in-plane swaps are supported. It rejects mixed series, duplicate instances or positions, obliquity, tilted or drifting stacks, irregular spacing, localizers, enhanced CT, multi-energy images and unsupported units. Compressed data need a compatible pydicom decoder. Supply only DICOM slices in the directory.
- The first pixel is a voxel centre. Image Orientation (Patient), Image Position (Patient) and row/column Pixel Spacing define the in-plane pixel locations. Ordering and spacing use physical slice positions. The source stack is treated as contiguous slabs at its measured spacing. Uniformly missing slices cannot always be detected without independent spacing metadata.
- In this synthetic setup, room X increases toward left, Y toward inferior and Z toward posterior. The mapping is `(L,P,S) = isocentre + (X,Z,−Y)`. The output cube covers ±102.5 mm along each room axis. The centre is chosen manually or geometrically. There is no registration to a plan, couch or actual treatment machine.
- The cube clips excess source extent. Inspect `source_cropped` and `outside_fraction` in the phantom manifest. Uncovered space raises an error by default. Only use `--pad-air` when the missing region is intended to be air. Declared DICOM pixel padding is recognized in stored units and treated as air. The parser never silently extrapolates beyond measured HU knots.
- Per-slice slope and intercept convert stored pixels to HU. A piecewise-linear table maps HU to physical density. Separable overlap weights integrate density into each 5 mm voxel before selecting its medium. The stored densities and inclusive lower band edges both use float32. One material per cell approximates mixtures and may create intermediate bands at interfaces. This is a fixed-size test volume.
- The example chooses AIR, LUNG, H2O, ICRUTISSUE and ICRPBONE from 700icru. Material bands come from the supplied JSON. Measuring an insert curve does not infer composition or validate the assigned materials.

See the DICOM [Image Plane Module](https://dicom.nema.org/medical/dicom/current/output/chtml/part03/sect_C.7.6.2.html) and [CT Image Module](https://dicom.nema.org/medical/dicom/current/output/chtml/part03/sect_C.8.2.html) for the source coordinate and rescale attributes.

## Native results and comparison

`phantom.egsphant` contains ordered medium names, grid boundaries in cm, one-based medium IDs and physical densities in g/cm³. The arc places the grid in a fixed XYZ geometry with EGSphant density loading enabled. Each midpoint uses the same checksum-bound phantom. `phantom.ctvox` stores two little-endian float32 arrays (mean HU, density) followed by uint8 material IDs, all in Z, Y, X order. `phantom.json` records the calibration, geometry, coverage, mass and checksums.

The [arc guide](../arc/README.md) describes interval weighting and statistical error propagation. `bash run-ct.sh check-demo` checks the compact demo, including a byte comparison of the native phantom reconstructed from its voxel arrays. The full results archive also includes all native decks, score files, engine logs with temporary paths removed, and the `synthetic-input` directory with the generated DICOM slices and fit. Pass its extracted root to `bash run-ct.sh check /path/to/ct-arc-results-v0.8.0` to recompute the score and uncertainty offline.

![Synthetic CT and water compared on the same dose scale](comparison.png)

Use `bash run-ct.sh compare` for the included pair or `bash run-ct.sh compare --water results/arc --ct results/ct-arc --out results/pair.png` for your own matched runs. Both volumes use the water run’s 3D peak as a common denominator. The comparison checks the trajectory, steps, seed and engine fingerprints. The CT cylinder and water cube have different external boundaries. The comparison includes surface geometry, density, composition and sampling noise. It cannot isolate any one of these effects.
