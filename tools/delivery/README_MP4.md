# Delivery MP4 export

Install FFmpeg with H.264 support. Use a retained [mapped viewer session](../linac-viewer/README.md) for DICOM-frame axes. The movie shows the aperture in its collimator frame. Add `--rp-angles` to display the static RP collimator angle. Mapped input is never passed through the native log transform again.

```bash
python tools/delivery/animate_delivery.py --session ../trajectory_results/review/session.json \
    --beam-number 1 --out ../trajectory_results/beam1.mp4 --fps 30 --speed 4
```

## Native mode

The following mode preserves the original log convention. It remains available for older delivery files.

## Animate your existing delivery

```bash
python tools/delivery/animate_delivery.py \
    --delivery ../trajectory_results/dynamic_01/delivery.npz \
    --out ../trajectory_results/dynamic_01/delivery.mp4 \
    --fps 30 --speed 4
```

No need to reparse or reconstruct. The output is a standard H.264 MP4 with
yuv420p chroma format, suitable for normal video players. The output must have
a new filename and end in .mp4. A same-filesystem temporary output avoids an
incomplete video when FFmpeg fails. Progress is printed as frames render.

* --speed 1 playback uses nominal logged real time.
* --speed 4 (default) compresses a nominal 113 s log to about 28.3 s.
* --speed 10 makes a faster overview.
* --fps 30 (default) sets the video frame rate.
* --start-s 20 --end-s 40 selects a time window, inclusive of the final
  state. Times are nominal logged times (pauses may not be recorded).
* --width 1920 --height 1080 exports Full HD; 1280×720 is the default.
* --full-field retains the full nominal MLC field instead of fitting a fixed
  common view around the moving jaws. The default view is fixed over the selected
  time range so the panels do not zoom each frame.
* --crf 18 controls H.264 quality; lower is higher quality and larger file size.

At 1× and 30 fps a 113 s log produces approximately 3,391 frames. Rendering
can take substantially longer than playback. Start with a short section at 4×
if testing setup.

## Contents and limitations

The video displays native expected and recorded projected leaf-bank positions,
jaw boundaries, open geometric aperture area, collimator angle, native gantry
dial, shared CP segment ID, cumulative recorded MU, and the nominal MU timeline.
The motion is continuous via interpolation of the existing delivery
snapshots. Zero-MU motion remains visible. The animation is in native aperture
coordinates; the gantry dial illustrates native angle only, not physical
patient orientation or a 3D head model. No patient-coordinate transformation,
dose, physical photon fluence, or clinical assessment is implemented.

The existing delivery data may have been produced under the experimental
v5.0/code-3 coordinate assumption. This exporter does not resolve that
assumption. Its visualization indicates that geometry is unverified.

## Public synthetic demo

```bash
python tools/delivery/animate_delivery.py --demo \
    --out ../trajectory_results/demo_delivery.mp4 \
    --speed 1 --fps 24
```

Synthetic opening/closing leaves, a moving-jaw aperture, gantry wrap and MU hold
interval, no patient data. The accompanying demonstration video was validated
with ffprobe and decoded successfully. It is not the user's actual trajectory.

Six unit tests passed, covering the frame clock, speed, final frame, invalid
inputs, geometry, and angle wrap. Run from tools/delivery:

```bash
python -m unittest discover -s tests -v
```

Run actual videos locally with authorized data; the target delivery.npz was
not provided to the development environment.
