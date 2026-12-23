"""Matched four-arm benchmark for the native water scorer."""

import tempfile
import time
from dataclasses import replace
from pathlib import Path

from ..head.transport import write_json
from .collimation import Field
from .matched_run import directory
from .reference import read_json
from .water import from_source, prepare, restore
from .water_run import build, execute

ARMS = ("analogue", "split", "xcse", "combined")
SCHEMA = "dosimetry.water_benchmark.v1"


def variants(base, split, xcse):
    if split < 2 or xcse < 2:
        raise ValueError("Both benchmark factors must exceed one")
    # Pair the incident records. Use distinct downstream RANMAR streams,
    # including across different source parts, to avoid RNG aliasing.
    runs = {}
    for k, (name, factors) in enumerate(
        zip(ARMS, ((1, 1), (split, 1), (1, xcse), (split, xcse)))
    ):
        studies = [replace(s, seed=s.seed + k * base.njobs) for s in base.studies]
        runs[name] = replace(
            base, study=studies[0], additional=tuple(studies[1:]), vr=factors
        )
    return runs


def check_suite(out):
    meta = read_json(out / "benchmark.json")
    if meta.get("schema") != SCHEMA:
        raise ValueError("Expected a water benchmark")
    runs = variants(restore(out / "analogue"), meta["split"], meta["xcse"])
    for name, w in runs.items():
        if w != restore(out / name):
            raise ValueError(f"Unmatched water benchmark arm {name}")
    return runs, meta


def run_suite(out, workers):
    runs, _ = check_suite(out)
    if not 1 <= workers <= 64:
        raise ValueError("Use 1 to 64 workers")
    if all(
        (directory(out / name, i) / "completed.json").is_file()
        for name, w in runs.items()
        for i in range(w.njobs)
    ):
        # The reporting pass verifies every saved receipt before plotting.
        return
    print(
        f"Compiling one private EGSnrc water scorer for all arms … see {out / 'build.log'}",
        flush=True,
    )
    start = time.monotonic()
    with tempfile.TemporaryDirectory(prefix="water_vr_", dir="/tmp") as tmp:
        app = build(Path(tmp), out / "build.log", vr=True)
        print(
            f"Build took {time.monotonic() - start:.1f} s, excluded from transport timing",
            flush=True,
        )
        for name, w in runs.items():
            print(
                f"{name} | split ×{w.vr[0]} | XCSE ×{w.vr[1]} | {w.njobs} jobs",
                flush=True,
            )
            execute(w, out / name, workers, app=app)


def setup(out, base, split, xcse, fixture=False):
    runs = variants(base, split, xcse)
    out.mkdir(parents=True, exist_ok=False)
    for name, w in runs.items():
        prepare(w, out / name)
    write_json(
        out / "benchmark.json",
        {"schema": SCHEMA, "split": split, "xcse": xcse, "generated_fixture": fixture},
    )


def register_benchmark(sub):
    p = sub.add_parser(
        "water-benchmark",
        allow_abbrev=False,
        help="Compare analogue, directional splitting, water XCSE and both with matched records",
    )
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--workers", type=int, default=1)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument(
        "--run", action="store_true", help="Prepare, run and plot (default)"
    )
    mode.add_argument(
        "--resume",
        action="store_true",
        help="Verify completed arms and run remaining jobs",
    )
    mode.add_argument(
        "--analyze",
        action="store_true",
        help="Replot from verified tallies without EGSnrc",
    )
    mode.add_argument(
        "--prepare", action="store_true", help="Prepare decks without transport"
    )
    new = p.add_argument_group("New benchmark")
    new.add_argument(
        "--truebeam",
        nargs="+",
        type=Path,
        help="One or more IAEA 6X parts, each with its own header",
    )
    new.add_argument(
        "--split", type=int, help="Directional source photon multiplicity, default 4"
    )
    new.add_argument(
        "--xcse", type=int, help="Water cross-section multiplier, default 4"
    )
    new.add_argument(
        "--records", type=int, help="Input records per job per arm, default 1000000"
    )
    new.add_argument(
        "--repeats", type=int, help="Jobs per input part per arm, default 8"
    )
    new.add_argument(
        "--match", type=Path, help="Inherit an A19 field and verify its source pair"
    )
    new.add_argument("--jaws-mm", type=float, nargs=4, metavar=("X1", "X2", "Y1", "Y2"))
    new.add_argument("--leaves", type=Path)
    new.add_argument(
        "--generated-fixture",
        action="store_true",
        default=None,
        help="Label generated source data in all benchmark plots",
    )
    new.add_argument(
        "--pitch-mm",
        "--pitch",
        dest="pitch",
        type=int,
        help="Lateral voxel pitch in mm",
    )
    new.add_argument("--dz-mm", "--dz", dest="dz", type=int, help="Depth step in mm")
    for flag in ("seed", "offset"):
        new.add_argument("--" + flag, type=int)

    def command(args):
        try:
            out = args.out
            keys = (
                "truebeam",
                "split",
                "xcse",
                "records",
                "repeats",
                "match",
                "jaws_mm",
                "leaves",
                "seed",
                "offset",
                "pitch",
                "dz",
                "generated_fixture",
            )
            kw = {k: getattr(args, k) for k in keys if getattr(args, k) is not None}
            if args.resume or args.analyze:
                if kw:
                    raise ValueError("Omit new benchmark flags on replay")
            else:
                if "truebeam" not in kw or out.exists() or not 1 <= args.workers <= 64:
                    raise ValueError(
                        "Supply --truebeam, 1..64 workers and an unused output directory"
                    )
                split, xcse, fixture = (
                    kw.pop("split", 4),
                    kw.pop("xcse", 4),
                    kw.pop("generated_fixture", False),
                )
                if "leaves" in kw or "jaws_mm" in kw:
                    kw["field"] = Field(
                        kw.pop("jaws_mm", Field().jaws_mm),
                        read_json(kw.pop("leaves"))
                        if "leaves" in kw
                        else Field().tips_mm,
                    )
                base = from_source(kw.pop("truebeam"), **kw)
                setup(out, base, split, xcse, fixture)
                if args.prepare:
                    print(f"Staged four arms in {out}. Use --resume to run.")
                    return
            if not args.analyze:
                run_suite(out, args.workers)
            from .water_efficiency import report

            report(out)
            print(f"Benchmark tables and plots in {out / 'report'}")
        except (OSError, ValueError, KeyError, TypeError, RuntimeError) as exc:
            p.error(str(exc))

    p.set_defaults(func=command)
