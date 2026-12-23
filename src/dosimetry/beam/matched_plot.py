"""Plots from pooled, history-level scores. No normalization to machine output."""

import numpy as np
from matplotlib.figure import Figure
from matplotlib.ticker import MaxNLocator

from .matched import NAMES, RATIOS

INK, MUTED, GRID = "#132940", "#466077", "#dae4eb"
BLUE, TEAL, ORANGE = "#225aa6", "#00786e", "#b34c14"
COLORS = (BLUE, TEAL, ORANGE)
LABELS = ("Cube / water volume", "Water volume / air", "Cube / air")


def _header(title, study, height):
    fig = Figure(figsize=(12, height), facecolor="white")
    fig.text(0.055, 1 - 0.43 / height, title, fontsize=20, color=INK, weight="bold")
    if study.beam:
        l, r, b, t = study.beam.field.jaws_mm
        subtitle = (
            f"IAEA 6X {study.beam.part}   /   {(r - l) / 10:.4g} × {(t - b) / 10:.4g} cm jaws   /   100 cm SSD   /   10 cm depth   /   "
            f"{study.repeats * study.histories:,} records   /   XCSE ×{study.xcse}"
        )
    else:
        subtitle = (
            f"Synthetic {study.energy_mev:.5g} MeV photons   /   10 × 10 cm field   /   100 cm SSD   /   10 cm depth   /   "
            f"{study.repeats * study.histories:,} histories   /   XCSE ×{study.xcse}"
        )
    fig.text(
        0.055,
        1 - 0.78 / height,
        subtitle,
        color=MUTED,
        fontsize=10.5,
    )
    return fig


def _style(ax, grid="x"):
    ax.spines[:].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis=grid, color=GRID, linewidth=0.85)
    ax.tick_params(length=0, labelsize=10, pad=6, colors=MUTED)


def _strip(fig, bottom, title, labels, points, errors, ratio=False):
    ax = fig.add_axes([0.26, bottom, 0.49, 0.205])
    fig.text(0.055, bottom + 0.224, title, weight="bold", color=INK, fontsize=13)
    _style(ax)
    ax.xaxis.set_major_locator(MaxNLocator(5))
    ax.set_yticks([])
    ax.set_ylim(-0.5, 2.5)
    if ratio:
        ax.axvline(1, ls="--", color=MUTED, lw=1.2)
    for y, c, label, p, u in zip((2, 1, 0), COLORS, labels, points, errors):
        ax.text(
            -0.418,
            y,
            label,
            transform=ax.get_yaxis_transform(),
            va="center",
            color=INK,
            fontsize=11,
        )
        ax.errorbar(
            p, y, xerr=u, fmt="o", ms=8, color=c, capsize=5, elinewidth=2, capthick=1.7
        )
        ax.text(
            1.04,
            y,
            f"{p:.5g}  ±  {u:.3g}",
            transform=ax.get_yaxis_transform(),
            va="center",
            color=c,
            fontsize=11,
            weight="bold",
        )
    ax.margins(x=0.08)


def comparison(path, study, result):
    fig = _header("Water and A19 dose comparison", study, 8.6)
    score = [result["scores"][name] for name in NAMES]
    ratios = [result["ratios"][k] for k in RATIOS]
    scale = 1e15 if study.beam else 1e12
    _strip(
        fig,
        0.610,
        "Dose per phase-space record  (10⁻¹⁵ Gy)"
        if study.beam
        else "Dose per source fluence  (10⁻¹² Gy cm²)",
        (
            f"Water, {study.cube_mm:.4g} mm cube",
            "Water in A19 volume",
            "Air in modelled A19",
        ),
        [v["dose"] * scale for v in score],
        [v["u"] * scale for v in score],
    )
    _strip(
        fig,
        0.29,
        "Dose ratios",
        LABELS,
        [v["ratio"] for v in ratios],
        [v["u"] for v in ratios],
        True,
    )
    fig.text(
        0.055,
        0.203,
        "Effect of shared histories on relative uncertainty",
        color=INK,
        weight="bold",
        fontsize=13,
    )
    for i, (label, r) in enumerate(zip(LABELS, ratios)):
        x = 0.055 + 0.311 * i
        fig.text(x, 0.157, label, fontsize=11, weight="bold", color=COLORS[i])
        fig.text(
            x, 0.122, f"{r['u_pct']:.3g}%  with covariance", color=INK, fontsize=10.5
        )
        fig.text(
            x,
            0.090,
            f"{100 * r['u_if_covariance_ignored'] / r['ratio']:.3g}%  ignoring covariance",
            color=MUTED,
            fontsize=10.5,
        )
    fig.text(
        0.055,
        0.035,
        "Approximate ±1 SE from record batches. Upstream uncertainty is unknown. Static head approximation for research only."
        if study.beam
        else "Error bars show one statistical standard uncertainty. The reference cube approximates a point. Research use only.",
        fontsize=10,
        color=MUTED,
    )
    fig.savefig(path, dpi=165)


def convergence(path, study, trace):
    fig = _header("Precision of the matched dose ratios", study, 8.6)
    x = np.array([t["records" if study.beam else "histories"] for t in trace]) / 1e6
    step = max(1, int(np.ceil(len(x) / 6)))
    for i, key in enumerate(RATIOS):
        y = 0.66 - 0.266 * i
        a = fig.add_axes([0.080, y, 0.45, 0.158])
        b = fig.add_axes([0.625, y, 0.305, 0.158])
        fig.text(0.08, y + 0.179, LABELS[i], color=INK, weight="bold", fontsize=12)
        fig.text(
            0.625,
            y + 0.179,
            "Relative uncertainty (%)",
            color=INK,
            weight="bold",
            fontsize=11,
        )
        rows = [t["ratios"][key] for t in trace]
        r = np.array([t["ratio"] for t in rows])
        u = np.array([t["u"] for t in rows])
        a.errorbar(
            x,
            r,
            yerr=u,
            fmt="o-",
            ms=3.5,
            capthick=1,
            capsize=3,
            linewidth=1.2,
            elinewidth=0.9,
            color=COLORS[i],
        )
        if i == 0:
            a.axhline(1, ls=":", color=MUTED, lw=1)
        b.plot(x, 100 * u / r, "o-", color=COLORS[i], ms=3.5, lw=1.6)
        b.plot(
            x,
            [t["u_if_covariance_ignored"] * 100 / t["ratio"] for t in rows],
            "x--",
            color=MUTED,
            ms=5,
            lw=1.2,
        )
        b.set_ylim(bottom=0)
        for ax in (a, b):
            _style(ax, grid="y")
            ax.yaxis.set_major_locator(MaxNLocator(4))
            ticks = x[::step]
            if len(x) > 1 and x[-1] - ticks[-1] > 0.6 * step * x[0]:
                ticks = np.append(ticks, x[-1])
            ax.set_xticks(ticks)
            if i == 2:
                ax.set_xlabel(
                    "Cumulative records (millions)"
                    if study.beam
                    else "Cumulative histories (millions)",
                    color=MUTED,
                    labelpad=7,
                )
    fig.text(
        0.055,
        0.026,
        "Disjoint slices in file order. Bars show approximate ±1 SE from record batches. Dashed curves ignore covariance."
        if study.beam
        else "Points pool complete runs in seed order. Bars show ±1 standard uncertainty. Dashed curves ignore covariance.",
        fontsize=10,
        color=MUTED,
    )
    fig.savefig(path, dpi=165)


def collimation(path, field):
    """Render nominal aperture geometry only. There is no particle selection here."""
    from matplotlib.patches import Rectangle

    from .collimation import EDGES, LAYERS

    fig = Figure(figsize=(11.6, 6.3), facecolor="white")
    fig.text(
        0.055,
        0.902,
        "TrueBeam 6X  /  downstream collimation",
        color=INK,
        weight="bold",
        fontsize=20,
    )
    fig.text(
        0.055,
        0.845,
        "Static research geometry    •    Openings projected to 100 cm    •    All dimensions in mm",
        color=MUTED,
        fontsize=11,
    )
    ax = fig.add_axes([0.07, 0.195, 0.516, 0.56])
    ax.set(
        xlim=(-175, 175),
        ylim=(-118, 118),
        xlabel="X  /  leaf travel",
        ylabel="Y  /  upper jaw travel",
    )
    ax.set_aspect("equal")
    ax.set_facecolor("#e9eef3")
    ax.set_xticks(range(-150, 151, 50))
    ax.set_yticks(range(-100, 101, 50))
    _style(ax, "both")
    ax.xaxis.label.set_color(MUTED)
    ax.yaxis.label.set_color(MUTED)
    l, r, b, t = field.jaws_mm
    for (lo, hi), y, z in zip(field.tips_mm, EDGES, EDGES[1:]):
        for u, v in ((-175, lo), (hi, 175)):
            if v > u:
                ax.add_patch(
                    Rectangle(
                        (u, y),
                        v - u,
                        z - y,
                        facecolor="#788fa8",
                        edgecolor="white",
                        lw=0.3,
                    )
                )
        x1, x2 = max(l, lo), min(r, hi)
        y1, y2 = max(b, y), min(t, z)
        if x2 > x1 and y2 > y1:
            ax.add_patch(Rectangle((x1, y1), x2 - x1, y2 - y1, color=TEAL, lw=0))
    for y in EDGES:
        for x in (-160, 160):
            ax.plot([x, x - np.sign(x) * 4], [y, y], lw=0.7, color=MUTED)
    ax.add_patch(Rectangle((l, b), r - l, t - b, fill=False, edgecolor=ORANGE, lw=2.1))
    ax.plot(0, 0, "+", ms=13, mew=2, color=INK)
    ax.plot(0, 0, "+", ms=10, mew=1, color="white")
    for x, color, text in (
        (0.073, ORANGE, "Jaw edges"),
        (0.224, "#788fa8", "Leaf banks"),
        (0.38, TEAL, "Open field"),
    ):
        fig.text(x, 0.075, "■", color=color, fontsize=12)
        fig.text(x + 0.018, 0.075, text, color=INK, fontsize=10)
    fig.text(
        0.635, 0.731, "Distance from target", color=INK, weight="bold", fontsize=13
    )
    layers = [
        ("Upper Y jaws", LAYERS["y_jaw"]),
        ("Lower X jaws", LAYERS["x_jaw"]),
        ("MLC, 60 pairs", LAYERS["mlc"]),
    ]
    for i, (key, (a, c)) in enumerate(layers):
        fig.text(0.635, 0.66 - 0.059 * i, key, color=MUTED, fontsize=11)
        fig.text(
            0.938,
            0.66 - 0.059 * i,
            f"{a}–{c}",
            ha="right",
            color=INK,
            weight="bold",
            fontsize=11,
        )
    fig.text(0.635, 0.441, "Projected jaw edges", color=INK, weight="bold", fontsize=13)
    for i, (label, low, high) in enumerate((("X1 / X2", l, r), ("Y1 / Y2", b, t))):
        fig.text(0.635, 0.37 - 0.059 * i, label, color=MUTED, fontsize=11)
        fig.text(
            0.938,
            0.37 - 0.059 * i,
            f"{low:g}   /   {high:g}",
            ha="right",
            color=INK,
            weight="bold",
            fontsize=11,
        )
    fig.text(
        0.635,
        0.18,
        "The cross marks the central axis.\nThe aperture shows the geometric opening.\nTransport includes scatter and leakage.",
        linespacing=1.5,
        va="top",
        color=MUTED,
        fontsize=10,
    )
    fig.savefig(path, dpi=155)
