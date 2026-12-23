#!/usr/bin/env python3
"""Build and open the viewer with a temporary, local playback session."""
from __future__ import annotations
import argparse
import os
from pathlib import Path
import subprocess
import sys
import tempfile


HERE = Path(__file__).resolve().parent
RP = HERE.parent / "rtplan"


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, allow_abbrev=False, epilog=(
        "Use --arc, --demo, --motion, or supply --plan ORIGINAL --mapped-dir FULL --accept-experimental-mapping. "
        "All other arguments go to tools/rtplan/export_viewer.py. For a persistent session use that script directly."))
    synthetic = p.add_mutually_exclusive_group()
    synthetic.add_argument("--arc", type=Path, nargs="?", const=HERE.parents[1] / "simulations/arc/demo",
                           help="Open the included synthetic arc, a run folder, or an arc.json")
    synthetic.add_argument("--motion", choices=("sweep", "bands", "picket"),
                           help="Open a synthetic v0.6.1 MLC trajectory without DICOM or transport")
    synthetic.add_argument("--demo", action="store_true", help="Generate a synthetic four-beam session")
    p.add_argument("--snapshot", type=Path, help="Write a new PNG at a single frame and exit")
    p.add_argument("--seconds", type=float, help="Initial arc time in seconds")
    p.add_argument("--frames", type=Path, help="Export 25 Hz arc PNGs into a new directory")
    p.add_argument("--layer", choices=["overlay","hu","density","material","dose"], help="Arc display layer")
    p.add_argument("--plane", choices=["XZ", "XY", "YZ"], help="Arc dose plane")
    p.add_argument("--slice", type=int, help="Arc slice index relative to centre, -20 to +20")
    p.add_argument("--final-dose", action="store_true", help="Show the final arc dose")
    p.add_argument("--viewer", type=Path, help="Existing binary, skips CMake")
    args, remaining = p.parse_known_args(argv)
    if not args.arc and (args.layer or args.frames or args.plane or args.seconds is not None or args.slice is not None or args.final_dose):
        p.error("Arc viewing options require --arc")
    if (args.demo or args.motion or args.arc) and remaining:
        p.error("Synthetic playback cannot be combined with other inputs")
    if not (args.demo or args.motion or args.arc) and "--accept-experimental-mapping" not in remaining:
        p.error("Use --demo or explicitly select --accept-experimental-mapping for the experimental profile")
    if any(arg == "--out" or arg.startswith("--out=") for arg in remaining):
        p.error("Use export_viewer.py directly to keep the session")
    try:
        viewer = args.viewer
        if viewer is None:
            build = HERE / "build"
            subprocess.run(["cmake", "-S", HERE, "-B", build, "-DCMAKE_BUILD_TYPE=Release",
                            "-DLINAC_BUILD_GUI=ON"], check=True)
            subprocess.run(["cmake", "--build", build, "--target", "linac-viewer", "--parallel", "2"], check=True)
            viewer = build / "linac-viewer"
        with tempfile.TemporaryDirectory(prefix="dosimetry-review-") as tmp:
            root = Path(tmp)
            binary = viewer.expanduser().resolve()
            if args.arc:
                arc = args.arc.expanduser()
                arc = arc / "arc.json" if arc.is_dir() else arc
                if arc.name != "arc.json" or not arc.is_file():
                    p.error(f"Expected a saved arc.json at {arc}")
                cmd = [binary, arc]
                for key in ("seconds", "plane", "slice", "frames","layer"):
                    value = getattr(args, key)
                    if value is not None:
                        cmd.extend(["--" + key, str(value)])
                if args.final_dose:
                    cmd.append("--final-dose")
                if args.seconds is None and args.snapshot:
                    cmd.extend(["--seconds", "16"])
            elif args.motion:
                # Use the same trajectory generator as the numerical study.
                sys.path.insert(0, str(HERE.parents[1] / "src"))
                from dosimetry.head.motion import playback, trajectory
                playback(trajectory(args.motion), root)
                cmd = [binary, root / "machine.xml", root / "delivery.csv"]
            else:
                if args.demo:
                    demo = root / "demo"
                    subprocess.run([sys.executable, RP / "tests/roundtrip_phantom.py", "--out", demo], check=True)
                    remaining = ["--plan", demo / "source.dcm", "--mapped-dir", demo / "full",
                                 "--accept-experimental-mapping"]
                session = root / "session"
                subprocess.run([sys.executable, RP / "export_viewer.py", "--out", session, *remaining], check=True)
                cmd = [binary, session / "session.json"]
            env = os.environ.copy()
            if args.snapshot or args.frames:
                env.setdefault("QT_QPA_PLATFORM", "offscreen")
            if args.snapshot:
                cmd.extend(["--snapshot", args.snapshot.expanduser()])
                if args.motion:
                    cmd.extend(["--frame", "175" if args.motion == "picket" else "150"])
                if args.demo:
                    cmd.extend(["--beam", "4", "--frame", "270", "--rotate", "--plan-overlay"])
            return subprocess.run(cmd, env=env).returncode
    except subprocess.CalledProcessError as exc:
        return exc.returncode
    except OSError as exc:
        p.exit(1, f"Cannot start review: {exc}\n")


if __name__ == "__main__":
    raise SystemExit(main())
