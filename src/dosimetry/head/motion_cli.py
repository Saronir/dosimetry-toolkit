"""Synthetic motion experiments, without machine, plan, or patient inputs."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from ..dose import read_3ddose
from .motion import PATTERNS, trajectory
from .motion_mc import finish, prepare, reopen, run_series, verify_score
from .transport import digest, executable

NAMES = {"sweep": "Uniform sweep", "bands": "Variable gaps", "picket": "Picket fence"}


def register_motion(sub):
    p = sub.add_parser("motion", help="Simulate fixed-gantry synthetic MLC delivery", allow_abbrev=False)
    p.add_argument("--pattern", choices=(*PATTERNS, "all"), default="all")
    p.add_argument("--out", type=Path, required=True, help="New output directory")
    p.add_argument(
        "--steps", type=int, default=24, help="Midpoints per irradiating sweep. Dwells use one each."
    )
    p.add_argument(
        "--histories", type=int, default=50000, help="Histories per midpoint or dwell, multiple of 10"
    )
    p.add_argument("--seed", type=int, default=1901, help="First RANMAR seed (1 to 31327)")
    p.add_argument("--workers", type=int, default=1, help="Concurrent egs_app processes (1 to 16)")
    p.add_argument("--run", action="store_true", help="Run EGSnrc for every positive-MU state")
    p.add_argument("--no-plots", action="store_true")
    p.set_defaults(func=command)
    check = sub.add_parser("motion-check", help="Recombine and verify saved synthetic water scores")
    check.add_argument("folder", type=Path, help="One pattern folder or its parent")
    check.set_defaults(func=check_command)


def check_command(a):
    try:
        folders = (
            [a.folder]
            if (a.folder / "schedule.json").is_file()
            else [a.folder / n for n in PATTERNS if (a.folder / n).is_dir()]
        )
        if not folders:
            raise ValueError("No motion schedules found")
        for p in folders:
            g = reopen(p)
            saved = json.loads((p / "score.json").read_text())
            path = p / "combined.3ddose"
            verify_score(path, g)
            if saved["combined_sha256"] != digest(path):
                raise ValueError(f"Changed score in {p}")
            print(f"{p.name}   combined dose and uncertainty match the step files")
    except (OSError, ValueError, KeyError, TypeError, IndexError) as err:
        raise SystemExit(f"Motion readback failed. {err}") from err


def command(a):
    try:
        if not (1 <= a.seed <= 31327 and 1 <= a.steps <= 240 and 1 <= a.workers <= 16):
            raise ValueError("Check --seed, --steps or --workers range")
        if not 10 <= a.histories <= 2_000_000_000 or a.histories % 10:
            raise ValueError("Histories per state must be 10 to 2 billion in multiples of ten")
        if a.run:
            executable()
        names = PATTERNS if a.pattern == "all" else (a.pattern,)
        out = a.out.resolve()
        out.mkdir(parents=True, exist_ok=False)
        for name in names:
            folder = out / name
            d, jobs = prepare(folder, name, a.steps, a.seed, a.histories)
            print(
                f"{name}   {d.mu[-1]:g} MU   {len(jobs)} states   {a.histories * len(jobs):,} planned histories",
                flush=True,
            )
            if a.run:
                run_series(folder, d, jobs, a.workers)
                finish(folder)
        if not a.no_plots:
            draw(out, names, a.run)
        label = (
            "EGSnrc scores combined" if a.run else "Geometric preview only. Add --run for water transport"
        )
        print(label, out)
    except (OSError, ValueError, RuntimeError, KeyError) as err:
        raise SystemExit(f"Motion run stopped. {err}") from err


def draw(out, names, transport):
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import Normalize
    from matplotlib.figure import Figure
    from matplotlib.ticker import PercentFormatter

    blue = "#102f48"
    gray = "#415974"
    teal = "#007974"
    gold = "#c66022"
    n = len(names)
    width = 14 if n == 3 else 6
    height = 10.4 if transport else 7.6
    fig = Figure(figsize=(width, height), facecolor="#f8fbfe")
    fig.text(
        0.058,
        0.948,
        "Moving leaf tests" if n > 1 else "Synthetic MLC motion",
        size=22,
        weight="bold",
        color=blue,
    )
    headline = (
        "EGSnrc water transport    /    20–50 mm depth"
        if transport
        else "Geometric opening    /    no dose calculated"
    )
    fig.text(0.06, 0.907, headline, size=11, color=gray)
    if n > 1:
        fig.text(
            0.943, 0.95, "SYNTHETIC    /    FIXED GANTRY", ha="right", color=teal, size=10, weight="bold"
        )
    style = dict(color=gray, labelsize=9)
    for i, name in enumerate(names):
        folder = out / name
        d = trajectory(name)
        xc = (i + 0.5) / n
        tw = 0.245 if n == 3 else 0.66
        ax = fig.add_axes(
            [xc - tw / 2 + 0.012, 0.708 if transport else 0.632, tw, 0.117 if transport else 0.157]
        )
        ax.set_title(NAMES[name], loc="left", color=blue, fontweight="bold", fontsize=14, pad=13)
        left, right = d.tips[:, 20, :].T
        ax.fill_between(d.time, left, right, color="#b9dfdd")
        ax.plot(d.time, left, color=teal, lw=1.8)
        ax.plot(d.time, right, color=gold, lw=1.8)
        for j, dm in enumerate(np.diff(d.mu)):
            if dm == 0:
                ax.axvspan(d.time[j], d.time[j + 1], color="#bdc9d7", alpha=0.5)
        ax.set(xlim=(0, d.time[-1]), ylim=(-71, 71), yticks=[-50, 0, 50], xlabel="Time (s)")
        ax.tick_params(**style)
        ax.set_ylabel("Tips (mm)", size=9, color=gray)
        ax.spines[["top", "right"]].set_visible(False)
        ax.xaxis.label.set_color(gray)
        ax.set_facecolor("#f8fbfe")
        with np.load(folder / "fluence.npz") as arrays:
            exact = arrays["exact_mu"]
        fields = [(exact, 60, "Exact opening (MU)", "viridis", float(exact.max()))]
        if transport:
            g = read_3ddose(folder / "combined.3ddose")
            z = g.centers[2] * 10
            slab = g.dose[(z >= 20) & (z < 50)].mean(0)
            fields.append((slab / slab.max(), g.x[-1] * 10, "Water dose / field peak", "inferno", 1.0))
        for k, (image, edge, label, cmap, maximum) in enumerate(fields):
            h = 0.208 if transport else 0.312
            w = h * height / width
            x0 = xc - w / 2 - 0.009
            bottom = [0.395, 0.094][k] if transport else 0.178
            ax = fig.add_axes([x0, bottom, w, h])
            norm = Normalize(0, maximum)
            ax.imshow(
                image,
                cmap=cmap,
                norm=norm,
                extent=[-edge, edge, -edge, edge],
                origin="lower",
                interpolation="nearest",
            )
            ax.set_title(label, color=blue, size=10.5, pad=8)
            ax.set(xticks=[-50, 0, 50], yticks=[-50, 0, 50])
            ax.tick_params(**style)
            if transport and k:
                ax.set(xlim=(-80, 80), ylim=(-80, 80))
            bar = fig.add_axes([x0 + w + 0.011, bottom, 0.011 if n == 3 else 0.023, h])
            cb = fig.colorbar(
                ScalarMappable(norm=norm, cmap=cmap), cax=bar, ticks=[0, maximum / 2, maximum]
            )
            if k:
                cb.ax.yaxis.set_major_formatter(PercentFormatter(1, 0))
            else:
                cb.set_ticklabels([f"{v:g}" for v in (0, maximum / 2, maximum)])
            cb.outline.set_visible(False)
            cb.ax.tick_params(**style)
    note = (
        "Leaf pair 21   /   grey bands indicate zero MU   /   map axes in mm"
        if n > 1
        else "Leaf pair 21   /   map axes in mm"
    )
    fig.text(0.5, 0.029, note, ha="center", color=gray, size=9)
    fig.savefig(out / "motion.png", dpi=130)
