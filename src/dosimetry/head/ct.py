"""Offline calibration and voxel geometry for the fixed 205 mm arc test volume."""

from __future__ import annotations

import json
import shutil
from pathlib import Path

import numpy as np

from .arc import PITCH, N
from .transport import digest, write_json

AIR = "AIR700ICRU"
AIR_RHO = 0.0012048
PHANTOM = "phantom.egsphant"
VOXELS = "phantom.ctvox"
REPORT = "phantom.json"
SHAPE = (N, N, N)
EDGES = (np.arange(N + 1) - N / 2) * PITCH
SCHEMA = "dosimetry.ct_phantom.v1"
CT_ARC = "dosimetry.synthetic_arc.ct.v1"
ALLOWED = {
    AIR,
    "LUNG700ICRU",
    "H2O700ICRU",
    "ICRUTISSUE700ICRU",
    "ICRPBONE700ICRU",
    "PMMA700ICRU",
    "POLYETH700ICRU",
    "POLYSTY700ICRU",
    "AL700ICRU",
}


def numbers(v, n, label):
    a = np.asarray(v)
    if a.shape != (n,) or a.dtype.kind not in "iuf" or not np.isfinite(a).all():
        raise ValueError(f"Invalid {label}")
    return a.astype(float)


class Calibration:
    """Piecewise linear CT number to mass density. Material thresholds are inclusive."""

    def __init__(self, config):
        required = {"schema", "purpose", "hu", "mass_density_g_cm3", "min_density_g_cm3", "media"}
        if (
            not isinstance(config, dict)
            or set(config) != required
            or config["schema"] != "dosimetry.ct_mass_density.v1"
        ):
            raise ValueError("Expected a CT mass-density calibration with material bands")
        if config["purpose"] not in {"synthetic-example", "local-research"}:
            raise ValueError("Invalid calibration purpose")
        self.config = config
        if not isinstance(config["hu"], list) or not isinstance(config["media"], list):
            raise ValueError("Supply HU knots and PEGS media as lists")
        n = len(config["hu"])
        self.hu = numbers(config["hu"], n, "HU knots")
        self.rho = numbers(config["mass_density_g_cm3"], n, "mass density")
        if (
            n < 2
            or np.any(np.diff(self.hu) <= 0)
            or np.any(np.diff(self.rho) < 0)
            or self.rho[0] <= 0
            or self.rho[-1] > np.finfo(np.float32).max
        ):
            raise ValueError(
                "Require strictly increasing HU and positive nondecreasing mass densities"
            )
        self.media = config["media"]
        self.cuts = numbers(config["min_density_g_cm3"], len(self.media), "material thresholds")
        if (
            not 1 <= len(self.media) <= 9
            or len(set(self.media)) != len(self.media)
            or not set(self.media) <= ALLOWED
        ):
            raise ValueError("Expected unique supported 700icru media")
        if (
            self.cuts[0] != 0
            or self.cuts.max() > np.finfo(np.float32).max
            or np.any(np.diff(self.cuts.astype(np.float32)) <= 0)
        ):
            raise ValueError("Material thresholds must increase from zero")
        if self.media[0] != AIR or self.cuts.size < 2 or self.cuts[1] <= AIR_RHO:
            raise ValueError("Include an air band followed by at least one other material")

    def density(self, hu):
        if not np.isfinite(hu).all() or hu.min() < self.hu[0] or hu.max() > self.hu[-1]:
            raise ValueError(
                f"Input HU outside calibration [{self.hu[0]}, {self.hu[-1]}]. No extrapolation."
            )
        return np.interp(hu, self.hu, self.rho)

    def indices(self, rho):
        return np.searchsorted(
            self.cuts.astype(np.float32), rho.astype(np.float32), side="right"
        ).astype(np.uint8)


def overlap(centres, spacing):
    """Fraction of each target voxel width covered by each source pixel."""
    a, b = centres - spacing / 2, centres + spacing / 2
    mat = np.maximum(0, np.minimum(EDGES[1:, None], b) - np.maximum(EDGES[:-1, None], a)) / PITCH
    return mat


def egs_bytes(media, ids, rho):
    # The EGS++ reader skips one extra line per Z slab when loading densities.
    # Keep these blank separators, even for a single medium.
    lines = [str(len(media)), *media, " ".join("0.5" for _ in media), f"{N} {N} {N}"]
    lines += [" ".join(f"{x / 10:.8g}" for x in EDGES)] * 3
    for layer in ids:
        lines.extend((row + 48).tobytes().decode("ascii") for row in layer)
        lines.append("")
    for layer in rho:
        lines.extend(" ".join(f"{v:.9g}" for v in row) for row in layer)
        lines.append("")
    return ("\n".join(lines) + "\n").encode("ascii")


def pack(folder, cal, hu, rho, info):
    folder = Path(folder)
    hu = np.asarray(hu, dtype="<f4")
    rho = np.asarray(rho, dtype="<f4")
    for field in (hu, rho):
        if field.shape != SHAPE or not np.isfinite(field).all():
            raise ValueError("Invalid CT volume")
    if rho.min() <= 0:
        raise ValueError("All voxels require positive density")
    # Publish only media actually used. Keep 1-based IDs in the native file and viewer.
    ids = cal.indices(rho)
    used = np.unique(ids)
    media = [cal.media[int(i) - 1] for i in used]
    if media == [AIR]:
        raise ValueError("The selected test volume contains only air")
    ids = (np.searchsorted(used, ids) + 1).astype("u1")
    folder.mkdir(parents=True, exist_ok=False)
    (folder / VOXELS).write_bytes(hu.tobytes() + rho.tobytes() + ids.tobytes())
    (folder / PHANTOM).write_bytes(egs_bytes(media, ids, rho))
    report = dict(
        schema=SCHEMA,
        clinical_use=False,
        calibration=cal.config,
        grid=dict(n=N, pitch_mm=PITCH, order="ZYX", room_to_lps=[[1, 0, 0], [0, 0, 1], [0, -1, 0]]),
        source=info,
        media=media,
        counts=[int(np.count_nonzero(ids == i + 1)) for i in range(len(media))],
        mass_g=float(rho.sum(dtype=float)) * (PITCH / 10) ** 3,
        rho_range=[float(rho.min()), float(rho.max())],
        hu_range=[float(hu.min()), float(hu.max())],
        egsphant_sha256=digest(folder / PHANTOM),
        voxels_sha256=digest(folder / VOXELS),
    )
    write_json(folder / REPORT, report)
    return report


def read_voxels(folder):
    path = Path(folder) / VOXELS
    count = N**3
    if path.stat().st_size != count * 9:
        raise ValueError("Wrong CT volume size")
    with path.open("rb") as fp:
        return tuple(
            np.fromfile(fp, dtype=d, count=count).reshape(SHAPE) for d in ("<f4", "<f4", "u1")
        )


def verify_phantom(folder, expected=None):
    folder = Path(folder)
    report = json.loads((folder / REPORT).read_text())
    if (
        report["schema"] != SCHEMA
        or report["clinical_use"] is not False
        or report["grid"]
        != dict(n=N, pitch_mm=PITCH, order="ZYX", room_to_lps=[[1, 0, 0], [0, 0, 1], [0, -1, 0]])
    ):
        raise ValueError("Invalid CT phantom geometry or scope")
    cal = Calibration(report["calibration"])
    summary = dict(
        report_sha256=digest(folder / REPORT),
        media=report["media"],
        purpose=cal.config["purpose"],
        egsphant_sha256=digest(folder / PHANTOM),
        voxels_sha256=digest(folder / VOXELS),
    )
    if expected is not None and summary != expected:
        raise ValueError("Phantom differs from the saved arc design")
    if any(report[key] != summary[key] for key in ("egsphant_sha256", "voxels_sha256")):
        raise ValueError("Phantom checksum mismatch")
    hu, rho, ids = read_voxels(folder)
    if not np.isfinite(hu).all() or not np.isfinite(rho).all() or rho.min() <= 0:
        raise ValueError("Invalid phantom values")
    full = cal.indices(rho)
    used = np.unique(full)
    media = [cal.media[int(i) - 1] for i in used]
    if media != report["media"] or not np.array_equal(ids, np.searchsorted(used, full) + 1):
        raise ValueError("Wrong voxel material assignment")
    if (
        report["counts"] != np.bincount(ids.ravel())[1:].tolist()
        or report["mass_g"] != float(rho.sum(dtype=float)) * (PITCH / 10) ** 3
        or report["rho_range"] != [float(rho.min()), float(rho.max())]
        or report["hu_range"] != [float(hu.min()), float(hu.max())]
    ):
        raise ValueError("CT voxel statistics differ")
    if (folder / PHANTOM).read_bytes() != egs_bytes(media, ids, rho):
        raise ValueError("Native phantom differs from display data")
    return summary


def copy_phantom(src, root):
    info = verify_phantom(src)
    for f in (VOXELS, PHANTOM, REPORT):
        shutil.copyfile(Path(src) / f, root / f)
    return verify_phantom(root, info)
