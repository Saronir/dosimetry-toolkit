"""Compare one matched water/CT pair using the water 3D peak as a shared denominator."""

from __future__ import annotations
import argparse
import json
from pathlib import Path
import sys

import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE.parents[1] / "src"))
from dosimetry.head.arc_io import verify_arc, read_layers
from dosimetry.head.ct import read_voxels, REPORT, AIR


def compare(water, phantom, destination):
    w, c = [verify_arc(root, display_only=True) for root in (water, phantom)]
    if (
        "phantom" in w
        or "phantom" not in c
        or not all(
            k in w and c.get(k) == w[k]
            for k in ("spec", "engine", "jobs", "delivery_sha256", "machine_sha256")
        )
        or w["mode"] != "transport"
        or c["mode"] != "transport"
    ):
        raise ValueError(
            "Expected matched water and CT runs with the same delivery, engine, steps and history settings"
        )
    score = read_layers(water, w).sum(axis=0, dtype=float)
    ct = read_layers(phantom, c).sum(axis=0, dtype=float) * (c["peak"] / w["peak"])
    info = json.loads((phantom / REPORT).read_text())
    hu, _, ids = read_voxels(phantom)
    air = np.zeros_like(hu, dtype=bool)
    if AIR in info["media"]:
        air = ids == 1 + info["media"].index(AIR)
    ct = np.ma.array(ct, mask=air)
    navy, muted, teal, amber, gray = "#102d43", "#445e71", "#007b75", "#bc5525", "#d2e0e7"
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 11,
            "axes.labelcolor": muted,
            "text.color": navy,
            "xtick.color": muted,
            "ytick.color": muted,
            "axes.edgecolor": gray,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )
    fig = plt.figure(figsize=(15, 9.55), facecolor="#f6f9fb")
    fig.text(0.054, 0.939, "CT phantom and water reference", fontsize=25, fontweight="bold")
    fig.text(
        0.054,
        0.897,
        "Same rotating head and delivery    /    Central XZ plane    /    5 mm voxels",
        color=muted,
        fontsize=13,
    )
    count = c["spec"]["histories"] * len(c["jobs"])
    fig.text(
        0.953,
        0.95,
        "SYNTHETIC HEAD    /    RESEARCH",
        color=teal,
        fontsize=11,
        ha="right",
        weight="bold",
    )
    fig.text(
        0.953,
        0.91,
        f"{len(c['jobs'])} positions   ·   {count:,} histories per run",
        color=muted,
        ha="right",
    )
    scale = max(1.1, np.ceil(ct.max() * 10) / 10)
    cmap = plt.cm.inferno.copy()
    cmap.set_bad("#dce7ed")
    for i, (text, values) in enumerate(
        [("CT numbers", hu), ("Dose in water", score), ("Dose in voxel media", ct)]
    ):
        left = [0.055, 0.364, 0.673][i]
        ax = fig.add_axes([left, 0.455, 0.254, 0.36])
        ax.set_title(text, loc="left", pad=12, fontweight="bold", fontsize=15)
        im = ax.imshow(
            values[:, 20, :],
            vmin=-1000 if i == 0 else 0,
            vmax=1000 if i == 0 else scale,
            cmap="gray" if i == 0 else cmap,
            extent=(-102.5, 102.5, 102.5, -102.5),
            interpolation="nearest",
        )
        ax.set_xticks([-100, -50, 0, 50, 100])
        ax.set_yticks([-100, -50, 0, 50, 100])
        if not i:
            ax.set_ylabel("Room Z (mm)")
        if i:
            ax.tick_params(axis="y", labelleft=False)
        ax.set_xlabel("Room X (mm)")
        pos = ax.get_position()
        if i != 1:
            cb = fig.colorbar(im, cax=fig.add_axes([pos.x1 + 0.011, pos.y0, 0.009, pos.height]))
            if i == 0:
                cb.set_ticks([-1000, -500, 0, 500, 1000])
                cb.ax.set_title("HU", fontsize=10, color=muted)
            else:
                cb.set_ticks([0, 0.25, 0.5, 0.75, 1.0, scale])
                cb.ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
            cb.outline.set_visible(False)
            cb.ax.tick_params(labelsize=10, length=0)
    ax = fig.add_axes([0.067, 0.115, 0.228, 0.206])
    cal = info["calibration"]
    ax.set_title("Mass-density calibration", loc="left", pad=14, fontsize=15, weight="bold")
    ax.set_ylabel("Density (g/cm³)")
    ax.set_xlabel("CT number (HU)")
    ax.plot(
        cal["hu"],
        cal["mass_density_g_cm3"],
        "-o",
        color=teal,
        lw=2,
        ms=6,
        markeredgecolor="white",
        markeredgewidth=0.7,
    )
    ax.set_axisbelow(True)
    ax.grid(axis="y", color=gray, lw=0.7)
    ax = fig.add_axes([0.375, 0.115, 0.552, 0.206])
    ax.set_title("Central profile", loc="left", pad=14, fontsize=15, weight="bold")
    for name, a, col, marker in [("Water", score, amber, "o"), ("CT phantom", ct, teal, "s")]:
        # Avoid comparing an average across different masks at the outer surface.
        profile = np.ma.asarray(a[19:22, 19:22, 4:37]).mean((0, 1))
        profile = np.ma.masked_where(air[19:22, 19:22, 4:37].any((0, 1)), profile)
        ax.plot(np.arange(-80, 81, 5), profile, color=col, lw=2, ms=4, marker=marker, label=name)
    ax.set_xlim(-80, 80)
    ax.set_ylim(0, scale)
    ax.legend(loc="upper right", bbox_to_anchor=(1.02, 1.25), frameon=False, ncol=2)
    ax.set_ylabel("Water peak (%)")
    ax.set_xlabel("Room X (mm)   ·   mean over the central 3 × 3 voxels in Y and Z")
    ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    ax.set_axisbelow(True)
    ax.grid(axis="y", color=gray, lw=0.7)
    fig.text(
        0.055,
        0.019,
        "Both dose maps and profiles use the final 3D water peak. Grey marks air in the CT dose map. Differences include geometry, material and Monte Carlo noise.",
        fontsize=10.6,
        color=muted,
    )
    destination.parent.mkdir(exist_ok=True, parents=True)
    with destination.open("xb") as fp:
        fig.savefig(fp, dpi=144, format="png")
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--water", type=Path, default=BASE.parent / "arc/demo")
    p.add_argument("--ct", type=Path, default=BASE / "demo")
    p.add_argument("--out", type=Path, default=Path("results/ct-comparison.png"))
    args = p.parse_args()
    compare(args.water, args.ct, args.out)
    print(args.out)
