"""Noninteractive, data-driven figures for the MLC study."""

from __future__ import annotations

import numpy as np
from matplotlib.figure import Figure
from matplotlib.ticker import MaxNLocator, NullLocator, PercentFormatter

from .motion import exposure, samples, trajectory

INK = "#132f46"
GRAY = "#435b70"
MUTED = "#d8e3e9"
ACCENT = "#bf4f27"
COLORS = {"bands": "#007f79", "sweep": "#435cac", "picket": "#ad4d1d"}
NAMES = {"bands": "Variable gaps", "sweep": "Uniform sweep", "picket": "Picket fence"}


def axes(fig, box, title):
    ax = fig.add_axes(box)
    ax.set_title(title, loc="left", color=INK, size=14, weight="bold", pad=13)
    ax.tick_params(axis="both", labelcolor=GRAY, length=0, pad=6, labelsize=10)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color=MUTED, lw=0.8)
    for name, s in ax.spines.items():
        s.set_visible(name == "bottom")
        s.set_color("#a9bac5")
    return ax


def canvas(title, caption, height):
    fig = Figure(figsize=(13, height), facecolor="white")
    fig.text(0.072, 0.94, title, size=22, color=INK, weight="bold", va="center")
    fig.text(0.073, 0.892, caption, size=11, color=GRAY, va="center")
    fig.text(
        0.953,
        0.94,
        "SYNTHETIC   /   FIXED GANTRY",
        color=COLORS["bands"],
        size=10,
        weight="bold",
        ha="right",
        va="center",
    )
    return fig


def legend(ax, **kwargs):
    ax.legend(frameon=False, fontsize=9, labelcolor=INK, **kwargs)


def opening(fig, box, tables, patterns):
    ax = axes(fig, box, "Opening error across the field")
    for name in patterns:
        if name == "picket":
            continue
        rows = [r for r in tables["geometry"] if r["pattern"] == name and 8 <= r["states"] <= 96]
        ax.plot(
            [r["states"] for r in rows],
            [r["rms_mu"] for r in rows],
            lw=1.6,
            color=COLORS[name],
            label=NAMES[name],
        )
    for n in (24, 48):
        ax.axvline(n, color=GRAY, lw=1, ls=":", alpha=0.7)
    ax.set_xlim(7, 97)
    ax.set_xticks([8, 12, 24, 36, 48, 60, 72, 84, 96])
    ax.set_ylim(bottom=-0.1)
    ax.yaxis.set_major_locator(MaxNLocator(5, integer=True))
    ax.set_xlabel("Sampled leaf positions", color=GRAY, labelpad=8)
    ax.set_ylabel("RMS error (MU)", color=GRAY, labelpad=7)
    legend(ax, loc="upper right")


def geometry(folder, design, tables):
    names = design.patterns()
    primary = "bands" if "bands" in names else names[0]
    d = trajectory(primary)
    if primary == "picket":
        fig = canvas(
            "Beam holds and dwell weights",
            "Five irradiating dwells separated by four beam-off moves",
            5.6,
        )
        ax = axes(fig, [0.08, 0.18, 0.87, 0.55], "Ideal opening")
        xx = np.arange(-49.75, 50, 0.5)
        ax.plot(xx, exposure(d, xx, [0])[0], color=COLORS[primary], lw=2)
        ax.set(xlabel="X (mm)", ylabel="Opening (MU)")
    else:
        fig = canvas(
            "How leaf sampling changes the opening",
            "Exact spatial integration over the 100 mm jaw square   /   Geometry only",
            7.2,
        )
        opening(fig, [0.072, 0.21, 0.41, 0.55], tables, names)
        gap = 5 if primary == "bands" else 10
        ax = axes(fig, [0.565, 0.21, 0.391, 0.55], f"{gap} mm gap at 24 and 25 positions")
        xx = np.arange(-15, 15, 0.01)
        for n, style, color in ((25, "-", ACCENT), (24, "--", COLORS["bands"])):
            ax.plot(
                xx,
                exposure(d, xx, [-37.5], samples(d, n))[0],
                style,
                color=color,
                lw=1.7,
                label=f"{n} positions",
            )
        ax.set_xlabel("X at isocentre (mm)", color=GRAY, labelpad=8)
        ax.set_ylabel("Sampled opening (MU)", color=GRAY, labelpad=7)
        ax.set_xlim(-15, 15)
        ax.set_ylim(0, gap + 8.5)
        legend(ax, loc="upper right", ncol=2)
        fig.text(
            0.073,
            0.047,
            "At 24 positions the leaves advance 5 mm at a time. At 25 positions the advance is 4.8 mm. The CSV covers 1–240 positions.",
            size=10,
            color=GRAY,
        )
    fig.savefig(folder / "geometry.png", dpi=145)


def noise(fig, box, tables, design):
    ax = axes(fig, box, "Voxel noise in a fixed water region")
    for p in design.patterns():
        rows = [r for r in tables["history"] if r["pattern"] == p]
        x = [r["histories"] for r in rows]
        y = [r["empirical_pct"] for r in rows]
        ax.plot(x, y, "o-", color=COLORS[p], label=NAMES[p], lw=2, ms=6)
    ideal = [r["ideal_pct"] for r in tables["history"] if r["pattern"] == design.patterns()[0]]
    ax.plot(x, ideal, ls="--", color=INK, lw=1.2, label="1 / √N trend")
    ax.set_xscale("log")
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xticks(x, [f"{n:,}" for n in x])
    ax.set_xlim(x[0] * 0.8, x[-1] * 1.25)
    ax.set_ylim(bottom=0, top=max(1, ax.get_ylim()[1] * 1.16))
    ax.yaxis.set_major_formatter(PercentFormatter(100, 0))
    ax.yaxis.set_major_locator(MaxNLocator(5))
    ax.set_xlabel("Histories per delivery", color=GRAY, labelpad=7)
    legend(ax, loc="upper right", ncol=1, handlelength=2)


def contrast(fig, box, tables, design):
    ref = design.steps[-1]
    ax = axes(fig, box, f"Water profiles compared with {ref} positions")
    names = [p for p in design.patterns() if p != "picket"]
    h = 0.65 / len(names)
    for k, name in enumerate(names):
        rows = [r for r in tables["temporal"] if r["pattern"] == name]
        x = np.arange(len(rows))
        centres = x + (k - (len(names) - 1) / 2) * h
        ax.bar(
            centres, [r["difference_pct"] for r in rows], h * 0.89, label=NAMES[name], color=COLORS[name]
        )
        ax.plot(
            centres,
            [r["noise_pct"] for r in rows],
            ls="None",
            marker="_",
            mew=2.7,
            ms=min(27, 210 * h / len(rows)),
            color=INK,
            label="Expected noise" if k == 0 else None,
        )
    tick_indices = x[:: max(1, int(np.ceil(len(x) / 12)))]
    ax.set_xticks(tick_indices, [str(rows[i]["states"]) for i in tick_indices])
    ax.set_xlabel("Sampled leaf positions", labelpad=7, color=GRAY)
    ax.yaxis.set_major_formatter(PercentFormatter(100, 1))
    ax.set_ylim(0, max(1, ax.get_ylim()[1] * 1.28))
    ax.yaxis.set_major_locator(MaxNLocator(5))
    legend(ax, ncol=len(names) + 1, loc="upper center", columnspacing=1.2, handlelength=1.5)


def profile(fig, box, tables, design):
    p = "bands" if "bands" in design.patterns() else design.patterns()[0]
    gap = {"bands": 5, "sweep": 10, "picket": 5}[p]
    title = (
        "Picket fence at five dwell positions"
        if p == "picket"
        else f"Water profile under the {gap} mm gap"
    )
    ax = axes(fig, box, title)
    counts = [5] if p == "picket" else [design.steps[0], design.steps[-1]]
    for i, n in enumerate(counts):
        rows = [
            r for r in tables["profiles"] if r["pattern"] == p and r["gap_mm"] == gap and r["states"] == n
        ]
        x = np.array([r["x_mm"] for r in rows])
        y = np.array([r["mean_per_fluence"] for r in rows]) * 1e13
        se = np.array([r["se_per_fluence"] for r in rows]) * 1e13
        color = ACCENT if i == 0 and len(counts) > 1 else COLORS[p]
        ax.plot(x, y, "o-", color=color, lw=1.8, ms=4, label=f"{n} positions")
        ax.fill_between(x, y - se, y + se, color=color, alpha=0.14, lw=0)
    ax.set_xlabel("X in water (mm)", color=GRAY, labelpad=7)
    ax.set_ylabel("Dose / fluence (× 10⁻¹³)", color=GRAY, labelpad=7)
    ax.set_xlim(-41, 41)
    ax.set_ylim(0, ax.get_ylim()[1] * 1.27)
    legend(ax, ncol=2, loc="upper center")


def draw(folder, design, tables):
    geometry(folder, design, tables)
    if "history" not in tables:
        return
    picket = design.pattern == "picket"
    caption = f"EGSnrc   /   20–50 mm water depth   /   {design.repeats} independent repeats   /   {design.budget:,} histories per delivery in the profile comparison"
    fig = canvas("Moving MLC convergence", caption, 6.5 if picket else 10)
    left, right = 0.073, 0.56
    w = 0.395
    h = 0.5 if picket else 0.255
    y = 0.257 if picket else 0.551
    noise(fig, [left, y, w, h], tables, design)
    if not picket:
        contrast(fig, [right, y, w, h], tables, design)
        opening(fig, [left, 0.135, w, h], tables, design.patterns())
    profile(fig, [right, y if picket else 0.135, w, h], tables, design)
    note = (
        "Shading shows one standard error across repeats. Each line uses the same source normalization."
    )
    if not picket:
        note = "Bars show RMS profile differences. Dark marks estimate noise in each difference. Shaded bands show ±1 standard error across repeats."
    fig.text(left, 0.028, note, size=10, color=GRAY)
    fig.savefig(folder / "convergence.png", dpi=150)
