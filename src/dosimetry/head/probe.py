"""Optional EGSnrc geometry cross-check, independent of shower statistics."""

from __future__ import annotations

import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np

from .primary import line_of_sight, sample_photons


def check_geometry(m, names, out, count, seed):
    config = Path(os.environ.get("EGS_CONFIG", ""))
    house = Path(os.environ.get("HEN_HOUSE", ""))
    compiler = shutil.which("g++")
    if not config.is_file() or not house.is_dir() or not compiler:
        raise RuntimeError("The optional geometry probe needs g++, HEN_HOUSE and EGS_CONFIG")
    arch = re.search(r"(?m)^\s*my_machine\s*=\s*([\w.+-]+)", config.read_text())
    if not arch:
        raise RuntimeError("Could not find my_machine in the EGSnrc configuration")
    includes = house / "egs++"
    lib = includes / "dso" / arch[1]
    if not (lib / "libegspp.so").is_file():
        raise RuntimeError(f"Missing Linux libegspp.so in {lib}")
    packet = sample_photons(m, count, seed)
    origins = packet["origin_mm"]
    results = {}
    with tempfile.TemporaryDirectory(prefix="probe_") as tmp:
        exe = Path(tmp) / "geometry-test"
        cmd = [
            compiler,
            "-std=c++17",
            "-O2",
            str(Path(__file__).with_suffix(".cpp")),
            "-I" + str(includes),
            "-I" + str(house / "lib" / arch[1]),
            "-L" + str(lib),
            "-Wl,-rpath," + str(lib),
            "-legspp",
            "-o",
            str(exe),
        ]
        process = subprocess.run(cmd, stderr=subprocess.STDOUT, stdout=subprocess.PIPE, text=True)
        if process.returncode:
            raise RuntimeError(f"Cannot compile EGSnrc geometry probe. {process.stdout[-1600:]}")
        for name in names:
            folder = out / name
            clear = line_of_sight(m, name, origins[:, :2], packet["target_xy_mm"])
            rays = np.column_stack([origins, packet["direction"], clear])
            with tempfile.TemporaryFile(mode="w+") as fp:
                np.savetxt(fp, rays, fmt=["%.17g"] * 6 + ["%d"])
                fp.seek(0)
                proc = subprocess.run(
                    [exe, folder / "model.egsinp"],
                    stdin=fp,
                    text=True,
                    stdout=subprocess.PIPE,
                    stderr=subprocess.STDOUT,
                )
            (folder / "geometry.log").write_text(proc.stdout)
            result = re.search(r"(?m)^PROBE (\d+) (\d+) (\d+)$", proc.stdout)
            if (
                proc.returncode
                or not result
                or tuple(map(int, result.groups())) != (count, int(clear.sum()), 0)
            ):
                raise RuntimeError(f"Geometry check failed. Inspect {folder / 'geometry.log'}")
            results[name] = dict(tested=count, clear=int(clear.sum()), mismatches=0)
    return results
