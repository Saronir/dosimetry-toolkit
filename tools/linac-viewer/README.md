# Linac viewer v0.4

## CT overlay

Run `bash run-ct.sh view` from the toolkit root. The layer selector switches between mean HU, density, material, dose overlay and unmasked dose. Scroll on the map to select another physical slice. Hover to inspect voxel values. The [CT guide](../../simulations/ct/README.md) explains the fixed axes and the distinct peak references.

## Synthetic rotating arc

From the toolkit root, run `bash run-arc.sh view` to open the bundled EGSnrc arc. Select a different bundle with **Open arc** or pass the path to `arc.json` directly to the viewer. This workspace synchronizes the rotating head, signed leaf positions and relative water dose. It runs in Qt Widgets without VTK. See the [arc guide](../../simulations/arc/README.md) for keyboard controls, data layout, dose accumulation and verification.

## Delivery review

The default Qt application displays the beam’s-eye aperture, recorded and expected log states, a planned outline when available, and cumulative MU-weighted opening. The optional VTK build adds the schematic head and a separate dose view. All geometry is for offline research. The displayed opening and cumulative map do not estimate dose.

![A synthetic arc with the original plan outline](docs/preview.png)

## Start with the demo

Use the [installation steps](../../README.md) from the toolkit root. The launcher builds a release binary on demand. It removes the temporary session after you close the application.

```bash
python tools/linac-viewer/review.py --demo
```

For a saved image without an interactive window use `python tools/linac-viewer/review.py --demo --snapshot demo.png`. The output name must be unused. Pass `--viewer path/to/linac-viewer` to use an existing build.

## Inspect a fixed-gantry MLC pattern

From the toolkit root, use `bash run-mlc-study.sh view bands` or one of these commands. The same synthetic input generator drives the [convergence study](../../simulations/motion/study/README.md). Playback works without EGSnrc, DICOM or a delivery log. Snapshots start halfway through the selected trajectory. The viewer displays the geometric trajectory, independent of the number of transport positions.

```bash
python tools/linac-viewer/review.py --motion sweep
python tools/linac-viewer/review.py --motion bands --snapshot bands.png
python tools/linac-viewer/review.py --motion picket
```

## Keep a playback session

Use the original plan and the directory containing the full reconstruction summary **and** mapped arrays. A proxy alone cannot recover the complete trajectories. Choose a new directory for each export. The same adapter accepts a log manifest, a single parser NPZ, or one supported VOSTL binary. See `python tools/rtplan/export_viewer.py --help` for these input modes.

```bash
python tools/rtplan/export_viewer.py \
    --plan "../rtplans/RP.FV SRS Constancy.A5.dcm" \
    --mapped-dir ../trajectory_results/full_reconstruction_expected \
    --accept-experimental-mapping --out ../trajectory_results/review

SESSION=../trajectory_results/review/session.json
tools/linac-viewer/build/linac-viewer "$SESSION" --beam 2 --frame 400 --rotate --plan-overlay
```

Use the beam selector to switch arcs. Scrub or step through the samples. Hover over a row to read both tips and the signed gap. The plan outline follows the log's expected MU grid. A sample with a nonzero hold code can be adjacent to an interval with increasing MU. The viewer reports these separately. See the [coordinate and timing contract](docs/FORMAT.md).

- `--expected` starts on the expected stream. Recorded positions are the default.
- `--rp-angles` selects the static source collimator and couch values used by RP export. The default shows the transformed encoder readings.
- `--rotate` rotates the aperture and overlay together. Gantry rotation changes the displayed angle and the optional 3D view. The cumulative map stays in collimator coordinates.
- `--snapshot review.png` saves the window at the chosen frame and exits. Set `QT_QPA_PLATFORM=offscreen` for unattended image tests with the default build.

For MP4 output install FFmpeg, then run the [animation tool](../delivery/README_MP4.md) on the retained session.

```bash
python tools/delivery/animate_delivery.py --session "$SESSION" --beam-number 2 --out review.mp4
```

## Other builds

For a separate 3D build with Qt 5 and VTK 9 on Ubuntu, install `libvtk9-dev` and `libvtk9-qt-dev` along with the default development packages. A working OpenGL display is required. Keep this build separate from the standard viewer.

```bash
cd tools/linac-viewer
cmake -S . -B build-vtk -DCMAKE_BUILD_TYPE=Release -DLINAC_WITH_VTK=ON
cmake --build build-vtk --parallel 2
build-vtk/linac-viewer
```

To run numerical tools with only C++20, CMake and libxml2, start in `tools/linac-viewer` and use a new output directory.

```bash
cmake -S . -B build-core -DLINAC_BUILD_GUI=OFF -DCMAKE_BUILD_TYPE=Release
cmake --build build-core --parallel 2
ctest --test-dir build-core --output-on-failure
build-core/linac-cli demo config/generic.xml results/demo
build-core/linac-cli fluence config/generic.xml results/demo/delivery.csv results/opening.csv
build-core/linac-cli dose-info examples/demo.3ddose
```

The GUI still accepts a standalone machine XML and optional signed delivery CSV. The raw trajectory parser and native delivery CSV use different axis conventions. Always use the session adapter to review those logs.
