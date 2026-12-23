"""Command line for the matched water and A19 experiment."""

import json
from pathlib import Path
from shlex import quote

from ..head.transport import write_json
from .collimation import Field
from .matched import Study
from .matched_run import execute, prepare, restore
from .reference import read_json
from .truebeam import inspect


def register_matched(sub):
    check = sub.add_parser(
        "truebeam-check",
        allow_abbrev=False,
        help="Validate both files in one IAEA TrueBeam 6 MV cylindrical pair",
    )
    check.add_argument(
        "path", type=Path, help="Path to either file, or the common stem"
    )

    def scan(a):
        try:
            _, info = inspect(a.path)
        except (OSError, ValueError) as exc:
            check.error(str(exc))
        print(json.dumps(info, indent=2, allow_nan=False))

    check.set_defaults(func=scan)

    p = sub.add_parser(
        "a19-study",
        allow_abbrev=False,
        help="Compare reference water, active-volume water and A19 gas with egs_chamber",
        description="Write input decks by default. Use --run to transport and plot.",
    )
    mode = p.add_mutually_exclusive_group()
    mode.add_argument(
        "--run", action="store_true", help="Create a new study and run all jobs"
    )
    mode.add_argument(
        "--resume",
        action="store_true",
        help="Continue a staged study using its saved settings",
    )
    mode.add_argument(
        "--analyze",
        action="store_true",
        help="Recheck all runs and rebuild plots without EGSnrc",
    )
    p.add_argument("--out", required=True, type=Path, help="Study directory")
    count = p.add_mutually_exclusive_group()
    count.add_argument(
        "--histories", type=int, help="Synthetic histories per repeat (default 250000)"
    )
    count.add_argument(
        "--records",
        type=int,
        help="IAEA records per job, multiples of 100 (default 1000000)",
    )
    p.add_argument(
        "--truebeam",
        type=Path,
        help="Cylindrical IAEA 6 MV header or binary, part 01–06",
    )
    p.add_argument(
        "--offset",
        type=int,
        help="Zero-based record offset for job 1 (default and minimum 1)",
    )
    p.add_argument(
        "--jaws-mm",
        type=float,
        nargs=4,
        metavar=("X1", "X2", "Y1", "Y2"),
        help="Jaw edges at 100 cm (default -50 50 -50 50)",
    )
    p.add_argument(
        "--leaves",
        type=Path,
        help="JSON list of 60 [left,right] pairs in mm, increasing Y, default parked",
    )
    p.add_argument(
        "--repeats",
        type=int,
        help="Jobs with distinct seeds and, for IAEA, disjoint records (default 4)",
    )
    p.add_argument("--seed", type=int, help="Starting RANMAR first seed (default 6011)")
    p.add_argument(
        "--xcse", type=int, help="Local enhancement factor, 1 to 512 (default 64)"
    )
    p.add_argument(
        "--cube-mm", type=float, help="Reference cube side, 1 to 6 mm (default 4)"
    )
    p.add_argument(
        "--energy-mev",
        type=float,
        help="Monoenergetic photons, 0.1 to 20 MeV (default 2)",
    )
    p.add_argument(
        "--workers", type=int, default=1, help="Concurrent independent jobs (default 1)"
    )

    def command(a):
        from .matched_analysis import analyze

        try:
            if not 1 <= a.workers <= 64:
                raise ValueError("Use 1 to 64 workers")
            options = {
                k: v
                for k, v in vars(a).items()
                if k in Study.__dataclass_fields__ and v is not None
            }
            beam_options = any(
                x is not None for x in (a.offset, a.records, a.jaws_mm, a.leaves)
            )
            if a.resume or a.analyze:
                if options or a.truebeam or beam_options:
                    raise ValueError(
                        "Resume and analysis use the settings in study.json"
                    )
                study = restore(a.out)
            else:
                if a.truebeam:
                    if a.energy_mev is not None or a.histories is not None:
                        raise ValueError(
                            "With --truebeam use --records, without --energy-mev or --histories"
                        )
                    field = Field(
                        a.jaws_mm or Field.jaws_mm,
                        read_json(a.leaves) if a.leaves else Field.tips_mm,
                    )
                    print(
                        "Checking the IAEA header and scanning all records...",
                        flush=True,
                    )
                    beam, scan = inspect(
                        a.truebeam,
                        offset=1 if a.offset is None else a.offset,
                        field=field,
                    )
                    print(
                        f"{beam.records:,} records | mean photon energy {scan['mean_photon_energy_MeV_after_first']:.4g} MeV | "
                        "published count exceeds file by one",
                        flush=True,
                    )
                    options.update(
                        beam=beam,
                        energy_mev=None,
                        histories=1000000 if a.records is None else a.records,
                    )
                elif beam_options:
                    raise ValueError(
                        "Phase-space and collimator options require --truebeam"
                    )
                study = Study(**options)
                prepare(study, a.out)
                if study.beam:
                    write_json(a.out / "source_check.json", scan)
            if study.beam:
                name = f"IAEA TrueBeam 6X {study.beam.part}"
                print(
                    "Static head approximation | first record reserved | no primary IDs | approximate block uncertainty"
                )
            else:
                name = "Synthetic photons"
            unit = "records" if study.beam else "histories"
            print(
                f"{name} | {study.repeats} × {study.histories:,} {unit} | XCSE ×{study.xcse} | {a.out}",
                flush=True,
            )
            if not (a.run or a.resume or a.analyze):
                print(
                    f"Decks ready. Run python -m dosimetry a19-study --resume --workers {a.workers} --out {quote(str(a.out))}"
                )
                return
            if not a.analyze:
                execute(study, a.out, a.workers)
            report = analyze(a.out)
            print(
                "Research only | Gy per sampled record | ±1 approximate standard error"
                if study.beam
                else "Research only | Native scores in Gy cm² | ±1 statistical standard uncertainty"
            )
            for key, r in report["scores"].items():
                print(f"{key:18s} {r['dose']:.5e} ± {r['u']:.2e}  ({r['u_pct']:.3g}%)")
            for key, r in report["ratios"].items():
                print(
                    f"{key:18s} {r['ratio']:.6g} ± {r['u']:.3g}  (ρ = {r['score_correlation']:.3f})"
                )
            for msg in report["warnings"]:
                print("Warning.", msg)
            print("Wrote comparison.png, convergence.png, summary.json and CSV tables.")
        except (
            OSError,
            ValueError,
            RuntimeError,
            TypeError,
            KeyError,
            IndexError,
        ) as exc:
            p.error(str(exc))

    p.set_defaults(func=command)
