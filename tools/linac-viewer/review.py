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
        "Use --demo or supply --plan ORIGINAL --mapped-dir FULL --accept-experimental-mapping. "
        "All other arguments go to tools/rtplan/export_viewer.py. For a persistent session use that script directly."))
    p.add_argument("--demo", action="store_true", help="Generate a synthetic four-beam session")
    p.add_argument("--snapshot", type=Path, help="Write a new PNG at a single frame and exit")
    p.add_argument("--viewer", type=Path, help="Existing binary, skips CMake")
    args, remaining = p.parse_known_args(argv)
    if args.demo and remaining:
        p.error("Demo mode cannot be combined with real inputs")
    if not args.demo and "--accept-experimental-mapping" not in remaining:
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
            if args.demo:
                demo = root / "demo"
                subprocess.run([sys.executable, RP / "tests/roundtrip_phantom.py", "--out", demo], check=True)
                remaining = ["--plan", demo / "source.dcm", "--mapped-dir", demo / "full",
                             "--accept-experimental-mapping"]
            session = root / "session"
            subprocess.run([sys.executable, RP / "export_viewer.py", "--out", session, *remaining], check=True)
            cmd = [viewer.expanduser().resolve(), session / "session.json"]
            env = os.environ.copy()
            if args.snapshot:
                env.setdefault("QT_QPA_PLATFORM", "offscreen")
                cmd.extend(["--snapshot", args.snapshot.expanduser()])
                if args.demo:
                    cmd.extend(["--beam", "4", "--frame", "270", "--rotate", "--plan-overlay"])
            return subprocess.run(cmd, env=env).returncode
    except subprocess.CalledProcessError as exc:
        return exc.returncode
    except OSError as exc:
        p.exit(1, f"Cannot start review: {exc}\n")


if __name__ == "__main__":
    raise SystemExit(main())
