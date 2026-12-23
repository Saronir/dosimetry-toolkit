# Synthetic arc review

The included delivery runs for 24 seconds. It combines a 240° gantry sweep, a rotating collimator, 40 pairs of moving leaves and a fixed water cube. All inputs are synthetic. These examples exercise software geometry and dose accumulation. They have no clinical calibration or patient coordinate mapping.

![Arc review at 16 seconds, with the gantry at 100 degrees and the meter at 131 MU](preview.png)

## Open the demo

From the toolkit root, activate a Python 3.10+ environment. The first launch builds the C++20 viewer with CMake, libxml2 and Qt Widgets. On Ubuntu the build packages are `build-essential cmake libxml2-dev qtbase5-dev`. The demo already contains the EGSnrc results needed for playback.

```bash
bash run-arc.sh view
```

Press **Space** to play or pause. Drag across the timeline, step with **Left** and **Right**, or jump with **Home** and **End**. The speed selector ranges from 0.25× to 4×. The horizontal bars encode MU rate. At 8–10 s the head and leaves keep moving while the meter stays at 71 MU. The beam cone disappears and the accumulated image stays fixed.

Choose **XZ**, **XY** or **YZ**. Scroll over the map or select a slice in millimetres. Hover to read a voxel. **Final dose** pins the completed map while the head moves. The percentage above the map reports the maximum of the selected slice until you hover. Both readouts use the same final 3D peak across all frames and slices. The map shows the native 5 mm voxels. The head schematic enlarges the phantom and exaggerates beam divergence for legibility.

## Make your own arc

The Python commands use this checkout. For generating, running and checking bundles, install the base dependencies with `python -m pip install -e .` if needed. The geometry pass writes input decks and playback files without a water score. This example reverses the sweep and fixes the collimator at 30°.

```bash
bash run-arc.sh preview --start 60 --sweep -240 --collimator 30 --amplitude 0
bash run-arc.sh view results/arc-preview
```

For transport, source your EGSnrc environment. You need `egs_app`, the stock 700icru PEGS file, the synthetic head libraries and the EGS++ transformed source and geometry libraries. The default run uses six independent processes. Give each new design a fresh output directory.

```bash
command -v egs_app
WORKERS=6 bash run-arc.sh run
bash run-arc.sh check
bash run-arc.sh view results/arc
```

For an interrupted run, use `bash run-arc.sh resume` in the same environment. Resume reads the saved design, checks the executable and PEGS fingerprints, and reopens completed step folders. A failed step may leave a hidden temporary folder with its diagnostic log. Only complete, validated steps are reused. Keep the same `OUT` setting for resume and check. View takes an explicit run path and defaults to the bundled demo.

| Option | Default | Meaning |
|---|---:|---|
| `--field` | dynamic | Moving aperture, or choose `open` or `offset` for a fixed aperture in the collimator frame |
| `--start`, `--sweep` | 300°, +240° | Starting angle and signed travel. Zero travel fixes the gantry |
| `--collimator`, `--amplitude` | 15°, 30° | Mean and sinusoidal excursion over the delivery |
| `--steps` | 48 | Equal time subdivisions, multiples of 12 from 12 to 240 |
| `--histories` | 400000 | Histories per active subdivision, multiple of 10 |
| `--seed` | 7101 | First RANMAR seed. The second is 17000 plus the zero-based time subdivision |

For a short smoke test, run `OUT=results/short bash run-arc.sh run --steps 12 --histories 20000` and then `bash run-arc.sh view results/short`. A smaller history count raises statistical noise. The generator does not enforce a particular accelerator's motor or delivery limits.

## Inspect or export

```bash
bash run-arc.sh check-demo
bash run-arc.sh view --seconds 9 --snapshot hold.png
bash run-arc.sh view --plane XY --slice 2 --final-dose --snapshot xy.png
bash run-arc.sh view --frames arc-frames
ffmpeg -framerate 25 -i arc-frames/%04d.png -c:v libx264 -crf 17 -pix_fmt yuv420p arc.mp4
```

The command-line slice is a signed index from −20 to +20. Index 2 means +10 mm. PNG export needs a new file or directory and runs offscreen. The sequence contains 601 frames on the 25 Hz clock, including both endpoints. The interactive timeline also includes all boundaries and midpoints of the selected subdivisions, giving 673 states for the reference run.

The compact demo contains `arc.json`, `machine.xml`, `delivery.csv` and `layers.f32`. The last file is little-endian float32 in active-step, Z, Y, X order. Each entry already includes its MU weight and final-peak normalization. The viewer checks the file hashes, grid, state times and interval mapping before display. `check-demo` verifies the compact representation only.

The separate full results archive includes the raw decks, logs, per-step scores, run records, `design.json` and `combined.3ddose`. After extracting it, pass the directory to `bash run-arc.sh check /path/to/linac-arc-results-v0.7.0` for offline verification. It regenerates the input decks, checks the logs and scores, recomputes the combined score and uncertainty, and compares every increment. Temporary paths and the compute host name are removed from distributed logs.

## Coordinates and calculation

All coordinates are synthetic. At zero gantry the source is at (0, 0, −1000) mm and photons travel toward +Z. At 90° the source is on +X. In the XZ room drawing, +Z points down. Looking along the beam, positive collimator rotation moves +X toward +Y. The beam-to-room matrix in active right-handed notation is \(R_y(-G)R_z(C)\). The EGS++ passive-angle input is `0 G -C` in radians. The primary and source rotate with gantry alone. Both jaws and the MLC also rotate with the collimator. The display wraps angles at 360° and the trajectory retains signed, unwrapped angles.

The 41 × 41 × 41 water grid stays at isocentre with room boundaries at ±102.5 mm. Each static midpoint scores directly in that grid. A step with increment ΔMU has weight ΔMU / 200. The 48-step design omits four zero-MU steps and uses 44 separate streams. Holding the source normalization fixed, the combined score is the weighted sum of the per-step scores. Independent absolute uncertainties add in quadrature with the same weights. `combined.3ddose` retains the engine normalization, with no conversion to calibrated Gy per MU.

Between step boundaries, the viewer includes the fraction of the step's weighted score corresponding to elapsed MU. This midpoint approximation separates the continuous-looking playback from the discrete transport resolution. Reducing the step duration and increasing histories address different errors.

## Reference checks

The distributed run used 44 × 400,000 histories. The largest difference between the summed display layers and the full-precision combined score divided by its peak was 1.06 × 10⁻⁸ or less. In voxels at or above half the final peak, the median propagated relative uncertainty was 6.23%. This statistical estimate excludes modelling and motion discretization errors. The synthetic test provides no evidence of machine commissioning or treatment accuracy.
