"""Command line interface for the synthetic fixed-gantry MLC convergence study."""

from __future__ import annotations

from pathlib import Path
from zipfile import BadZipFile

from .motion import PATTERNS
from .study import Design
from .study_io import execute, load, verify


def register_study(sub):
    p = sub.add_parser(
        "motion-study",
        allow_abbrev=False,
        help="Test MLC sampling and Monte Carlo statistics independently",
    )
    p.add_argument("--out", type=Path, required=True)
    p.add_argument(
        "--pattern",
        choices=(*PATTERNS, "all"),
        help="Default bands. Picket tests beam holds and statistical noise only.",
    )
    p.add_argument(
        "--budget",
        type=int,
        help="Total histories per delivery in step comparison (default 1200000). Statistics also use a quarter and four times this.",
    )
    p.add_argument(
        "--steps",
        type=int,
        nargs="+",
        help="Increasing moving-state counts, including 24 (default 12 24 25 48)",
    )
    p.add_argument("--repeats", type=int, help="Independent repeats per condition (default 3)")
    p.add_argument("--seed", type=int, help="Starting first RANMAR seed (default 6101)")
    p.add_argument("--workers", type=int, default=1, help="Independent egs_app processes (1 to 16)")
    p.add_argument("--run", action="store_true", help="Enable EGSnrc transport")
    p.add_argument(
        "--resume",
        action="store_true",
        help="Read the saved design and verify finished deliveries before resuming",
    )
    p.add_argument("--no-plots", action="store_true")
    p.set_defaults(func=command)
    p = sub.add_parser(
        "motion-study-check",
        allow_abbrev=False,
        help="Recalculate study tables from the saved inputs and scores",
    )
    p.add_argument("folder", type=Path)
    p.set_defaults(func=command)


def command(a):
    try:
        if a.command == "motion-study-check":
            verify(a.folder)
            return
        out = a.out.resolve()
        base = Design.from_manifest(load(out / "study.json")) if a.resume else Design()
        values = {
            k: getattr(base, k) if getattr(a, k) is None else getattr(a, k)
            for k in ("pattern", "budget", "steps", "repeats", "seed")
        }
        values["steps"] = tuple(values["steps"])
        execute(
            out, Design(**values), run=a.run, resume=a.resume, workers=a.workers, plots=not a.no_plots
        )
    except (OSError, ValueError, RuntimeError, KeyError, TypeError, IndexError, BadZipFile) as e:
        raise SystemExit(f"MLC study stopped. {e}") from e
