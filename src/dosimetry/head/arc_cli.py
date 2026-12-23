"""CLI for synthetic rotating-head experiments."""

from pathlib import Path

from .arc import Spec
from .arc_io import execute, verify_arc


def register_arc(sub):
    p = sub.add_parser(
        "arc",
        help="Prepare or run a synthetic rotating-head arc in water or a fixed CT voxel phantom",
        allow_abbrev=False,
    )
    p.add_argument("--out", required=True, type=Path)
    p.add_argument(
        "--run", action="store_true", help="Transport in EGSnrc. Otherwise write only geometry"
    )
    p.add_argument(
        "--resume", action="store_true", help="Recover a partial --run using the saved design"
    )
    p.add_argument("--phantom", type=Path, help="Prepared CT phantom directory. Omit for water")
    p.add_argument("--workers", type=int, default=1)
    for name, help_text in dict(
        steps="Time subdivisions, multiple of 12",
        histories="Histories per positive-MU subdivision",
        seed="First RANMAR seed",
        start="Starting gantry angle in degrees",
        sweep="Signed gantry travel in degrees",
        collimator="Mean collimator angle in degrees",
        amplitude="Collimator sine amplitude in degrees",
        field="Aperture pattern",
    ).items():
        default = getattr(Spec, name)
        p.add_argument(
            "--" + name,
            type=type(default),
            help=f"{help_text} (default {default})",
            choices=("dynamic", "open", "offset") if name == "field" else None,
        )
    p.set_defaults(func=command)
    p = sub.add_parser(
        "arc-check", help="Recompute an arc from its saved scores, offline", allow_abbrev=False
    )
    p.add_argument("out", type=Path)
    p.add_argument(
        "--display-only", action="store_true", help="Check just the compact viewing bundle"
    )
    p.set_defaults(func=command)


def command(a):
    try:
        if a.command == "arc":
            options = {k: getattr(a, k) for k in Spec.__annotations__ if getattr(a, k) is not None}
            if a.resume and options:
                raise ValueError(
                    "Resume reads saved settings. Only supply --run, --resume, --out and optionally --workers"
                )
            if a.phantom is not None:
                print(f"Using prepared CT phantom from {a.phantom}")
            meta = execute(
                a.out,
                None if a.resume else Spec(**options),
                run=a.run,
                resume=a.resume,
                workers=a.workers,
                phantom_dir=a.phantom,
            )
        else:
            meta = verify_arc(a.out, display_only=a.display_only)
            print(
                "Display bundle checked (native scores excluded)."
                if a.display_only
                else "Full arc checked."
            )
        n = len(meta["jobs"])
        print(
            f"Synthetic {meta['mode']} | {meta['frame_count']} frames | {n} active intervals | {meta['total_mu']} MU"
        )
        if meta["mode"] == "transport":
            medium = "dose to medium" if "phantom" in meta else "water dose"
            print(f"{n * meta['spec']['histories']:,} histories | relative {medium} only")
        print(a.out / "arc.json")
    except (OSError, RuntimeError, ValueError, KeyError, TypeError) as exc:
        raise SystemExit(f"Arc stopped. {exc}") from exc
