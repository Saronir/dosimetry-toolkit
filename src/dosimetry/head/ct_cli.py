"""Build a local CT test volume or generate an entirely synthetic input series."""

from __future__ import annotations

import json
from pathlib import Path

from .ct import Calibration, verify_phantom
from .ct_dicom import convert
from .ct_fixture import make_demo


def register_ct(sub):
    p = sub.add_parser(
        "ct-calibrate",
        help="Measure known mass-density inserts in a reference CT",
        allow_abbrev=False,
    )
    p.add_argument("--dicom", type=Path, required=True)
    p.add_argument(
        "--reference",
        type=Path,
        required=True,
        help="Insert centres, radii, known mass densities and material bands",
    )
    p.add_argument("--out", type=Path, required=True)
    p.set_defaults(func=command)
    p = sub.add_parser(
        "ct-phantom",
        help="Convert one classic axial CT series to a fixed test volume",
        allow_abbrev=False,
    )
    p.add_argument(
        "--dicom", type=Path, required=True, help="Directory containing exactly one CT series"
    )
    p.add_argument("--out", type=Path, required=True, help="New phantom directory")
    p.add_argument(
        "--calibration",
        type=Path,
        required=True,
        help="Explicit HU to mass-density and medium JSON",
    )
    group = p.add_mutually_exclusive_group(required=True)
    group.add_argument(
        "--iso-lps-mm",
        nargs=3,
        type=float,
        metavar=("L", "P", "S"),
        help="Room origin in DICOM LPS millimetres",
    )
    group.add_argument(
        "--centre-volume",
        action="store_true",
        help="Put the origin at the geometric centre of the scan",
    )
    p.add_argument(
        "--pad-air", action="store_true", help="Fill uncovered portions of the 205 mm cube with air"
    )
    p.set_defaults(func=command)
    p = sub.add_parser(
        "ct-demo",
        help="Generate an artificial CT insert phantom in DICOM format",
        allow_abbrev=False,
    )
    p.add_argument("--out", type=Path, required=True)
    p.set_defaults(func=command)
    p = sub.add_parser(
        "ct-check",
        help="Verify a prepared phantom against its native EGSnrc file",
        allow_abbrev=False,
    )
    p.add_argument("folder", type=Path)
    p.set_defaults(func=command)


def command(a):
    try:
        if a.command == "ct-calibrate":
            from .ct_calibration import fit

            cal = fit(a.dicom, json.loads(a.reference.read_text()), a.out)
            print(
                f"{len(cal.hu)} measured reference knots from {cal.hu[0]:g} to {cal.hu[-1]:g} HU. Review {a.out / 'measurements.csv'}"
            )
            return
        if a.command == "ct-demo":
            make_demo(a.out)
            print(f"84 synthetic slices written to {a.out}")
            return
        if a.command == "ct-check":
            verify_phantom(a.folder)
            print("CT grid, media, densities and native phantom agree.")
            return
        cal = Calibration(json.loads(a.calibration.read_text()))
        if cal.config["purpose"] == "synthetic-example":
            print("Using illustrative test calibration. No scanner-specific measurements.")
        report = convert(
            a.dicom,
            a.out,
            cal,
            iso_lps=a.iso_lps_mm,
            centre_volume=a.centre_volume,
            pad_air=a.pad_air,
        )
        verify_phantom(a.out)
        src = report["source"]
        print(f"41³ at 5 mm | {report['mass_g']:.3f} g | source cropped: {src['source_cropped']}")
        print(
            f"Isocentre LPS mm {src['isocentre_lps_mm']} | outside CT {src['outside_fraction']:.4%} | padding pixels {src['padding_pixels']}"
        )
        for name, n in zip(report["media"], report["counts"], strict=True):
            print(f"  {name:<22} {n:6d} voxels")
        print(f"Prepared {a.out}. Keep scan-derived data private.")
    except (
        OSError,
        ValueError,
        KeyError,
        TypeError,
        RuntimeError,
        AttributeError,
        OverflowError,
    ) as exc:
        raise SystemExit(f"CT conversion stopped. {exc}") from exc
