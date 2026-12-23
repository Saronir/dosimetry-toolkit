"""Headless paired water benchmark figures."""

import numpy as np
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, MaxNLocator

from .matched_plot import BLUE, GRID, INK, MUTED, ORANGE, TEAL
from .water_analysis import DEPTHS
from .water_benchmark import ARMS
from .water_efficiency import METRICS

COLORS = dict(zip(ARMS, (INK, BLUE, TEAL, ORANGE)))


def page(result, title, height, note, include_analogue=True):
    fig = Figure(figsize=(13, height), facecolor="white")
    fig.text(0.065, 1 - 0.46 / height, title, weight="bold", fontsize=21, color=INK)
    source = (
        "Generated input for testing"
        if result["generated_fixture"]
        else "IAEA 6X  /  " + result["parts"]
    )
    times = result["timing"]
    names = [
        "Analogue",
        f"Split ×{times['split']['split']}",
        f"XCSE ×{times['xcse']['xcse']}",
        "Combined",
    ]
    l, r, b, t = result["field_at_sad_mm"]
    fig.text(
        0.066,
        1 - 0.8 / height,
        f"{source}     /     {r - l:g} × {t - b:g} mm jaws     /     {result['records_per_arm']:,} records per arm     /     {result['jobs_per_arm']} paired jobs     /     100 cm SSD",
        color=MUTED,
        fontsize=11,
    )
    fig.legend(
        handles=[
            Line2D([], [], label=name, color=COLORS[k], lw=2.3)
            for k, name in zip(ARMS, names)
            if include_analogue or k != "analogue"
        ],
        loc="upper right",
        bbox_to_anchor=(0.966, 1 - 0.92 / height),
        ncol=4,
        frameon=False,
        fontsize=10,
        labelcolor=INK,
    )
    fig.text(
        0.065, 0.25 / height, "Research only    /    " + note, color=MUTED, fontsize=9.5
    )
    return fig


def style(ax, title, x, y="", axis="y"):
    ax.set_title(title, loc="left", fontsize=13, color=INK, weight="bold", pad=11)
    ax.set_xlabel(x, color=MUTED, labelpad=6)
    ax.set_ylabel(y, color=MUTED, labelpad=5)
    ax.spines[["left", "top", "right"]].set_visible(False)
    ax.spines["bottom"].set_color(GRID)
    ax.tick_params(colors=MUTED, length=0, pad=6, labelsize=9.5)
    ax.grid(axis=axis, color=GRID, lw=0.85)
    ax.set_axisbelow(True)


def overview(out, result):
    fig = page(
        result,
        "Water transport efficiency",
        10.5,
        "FOM uses summed transport CPU time. Intervals resample paired jobs. Dose differences include covariance. A dash indicates insufficient scores.",
    )
    grid = fig.add_gridspec(
        2,
        2,
        left=0.16,
        right=0.957,
        top=0.82,
        bottom=0.095,
        wspace=0.46,
        hspace=0.43,
        height_ratios=(1.25, 1),
    )
    metrics = result["metrics"]
    for i, (title, key, xlabel) in enumerate(
        (
            ("Relative uncertainty", "relative_se_pct", "Standard error (%)"),
            (
                "Efficiency relative to analogue",
                "fom_vs_analogue",
                "FOM ratio and 95% bootstrap interval"
                if result["jobs_per_arm"] >= 8
                else "FOM ratio, too few jobs for intervals",
            ),
            (
                "Paired dose and ratio differences",
                "delta_pct",
                "Difference from analogue (%)  ±1 SE",
            ),
        )
    ):
        ax = fig.add_subplot(grid[i // 2, i % 2])
        style(ax, title, xlabel, axis="x")
        ax.set_ylim(len(METRICS) - 0.45, -0.6)
        ax.set_yticks(range(len(METRICS)), labels=list(METRICS))
        ax.axvline(1 if i == 1 else 0, color=MUTED, ls="--", lw=1)
        for j, k in enumerate(ARMS):
            if j == 0 and i != 0:
                continue
            grp = [v for v in metrics if v["arm"] == k]
            for idx, v in enumerate(grp):
                row = idx + (j - (1.5 if i == 0 else 2)) * 0.17
                a = v[key]
                if a is None:
                    ax.text(
                        0.025,
                        row,
                        "–",
                        transform=ax.get_yaxis_transform(),
                        va="center",
                        color=COLORS[k],
                    )
                    continue
                if i == 1 and v["fom_low_95"] is not None:
                    ax.plot(
                        [v["fom_low_95"], v["fom_high_95"]],
                        [row, row],
                        c=COLORS[k],
                        lw=1.25,
                    )
                if i == 2:
                    error = v["paired_se_pct"]
                    ax.plot([a - error, a + error], [row, row], c=COLORS[k], lw=1.25)
                ax.scatter(a, row, s=27, color=COLORS[k], zorder=3)
        if i == 1:
            ax.set_xscale("log", base=2)
            left, right = ax.get_xlim()
            step = max(1, int(np.ceil(np.log2(right / left) / 6)))
            ticks = 2.0 ** np.arange(
                np.floor(np.log2(left)), np.ceil(np.log2(right)) + 1, step
            )
            ax.set_xticks(sorted({1, *[x for x in ticks if left <= x <= right]}))
            ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:.3g}×"))
        else:
            ax.xaxis.set_major_locator(MaxNLocator(nbins=6))
    ax = fig.add_subplot(grid[1, 1])
    style(ax, "Transport cost", "CPU seconds per million input records", axis="x")
    vals = [1.0e6 / result["timing"][k]["records_per_cpu_s"] for k in ARMS]
    ax.set_yticks(range(4), labels=["Analogue", "Split", "XCSE", "Combined"])
    ax.set_ylim(3.65, -0.65)
    ax.set_xlim(0, max(vals) * 1.29)
    for j, (k, v) in enumerate(zip(ARMS, vals)):
        ax.barh(j, v, color=COLORS[k], height=0.47)
        ax.text(
            v + 0.025 * max(vals),
            j,
            f"{v:,.1f}",
            va="center",
            fontsize=10,
            color=COLORS[k],
            weight="bold",
        )
    fig.savefig(out / "efficiency.png", dpi=150)


def draw(ax, lines, key, d, delta=False):
    if delta:
        ax.axhline(0, ls="--", color=MUTED, lw=1)
    for k in ARMS:
        if delta and k == "analogue":
            continue
        x, v, u, diff, ud = lines[key, d, k]
        if delta:
            v, u = diff, ud
        ax.fill_between(x, v - u, v + u, color=COLORS[k], lw=0, alpha=0.09)
        ax.plot(x, v, lw=1.3, color=COLORS[k])
    if not delta:
        ax.set_ylim(bottom=0)


def plots(out, result, lines, trace):
    precision_plot(out, result, trace)
    overview(out, result)
    fig = page(
        result,
        "Depth dose at a fixed reference depth",
        8.6,
        "Each arm uses its own 10 × 10 × 8 mm reference at 15 mm depth. Bands show ±1 SE. Lower panels use paired record slices.",
    )
    axes = fig.subplots(2, 2)
    fig.subplots_adjust(
        left=0.083, right=0.965, top=0.788, bottom=0.116, wspace=0.23, hspace=0.51
    )
    for i, row in enumerate(axes):
        for j, ax in enumerate(row):
            style(
                ax,
                (
                    "Full tank",
                    "Buildup",
                    "Difference from analogue",
                    "Buildup difference",
                )[i * 2 + j],
                "Depth in water (mm)",
                "Difference (pp)" if i else "Dose / D15 (%)",
            )
            draw(ax, lines, "pdd", 0, i)
            ax.set_xlim(0, 50 if j else 300)
    fig.savefig(out / "depth-dose.png", dpi=145)
    for key in ("x", "y"):
        for delta in (False, True):
            title = "differences from analogue" if delta else "profiles in water"
            fig = page(
                result,
                f"{key.upper()} {title}",
                11.5,
                "Each depth uses a shared central square for X and Y. Bands show ±1 SE over paired jobs. The strip is 10 mm wide and 8 mm thick.",
                not delta,
            )
            axes = fig.subplots(3, 2)
            fig.subplots_adjust(
                left=0.085,
                right=0.965,
                top=0.84,
                bottom=0.085,
                wspace=0.23,
                hspace=0.53,
            )
            for ax, d in zip(axes.flat, DEPTHS):
                style(
                    ax,
                    f"{d:g} mm depth",
                    "Lateral position (mm)",
                    "Difference (pp)" if delta else "Relative dose (%)",
                )
                draw(ax, lines, key, d, delta)
                ax.set_xlim(-150, 150)
            fig.savefig(
                out / (key + ("-paired.png" if delta else "-profiles.png")), dpi=145
            )


def precision_plot(out, result, trace):
    fig = page(
        result,
        "Precision by record count and CPU time",
        8.7,
        "Points reuse earlier jobs. Each prefix balances all input parts. Bands show ±1 SE. Times sum the native CPU seconds of the included jobs.",
    )
    axes = fig.subplots(2, 2)
    fig.subplots_adjust(
        left=0.09, right=0.965, top=0.79, bottom=0.12, wspace=0.25, hspace=0.52
    )
    for i, key in enumerate(("CAX 100", "D100 / D15")):
        left, right = axes[i]
        style(
            left,
            "Central axis at 100 mm" if i == 0 else "Depth-dose ratio",
            "Cumulative input records (millions)",
            "Dose (Gy per record)" if i == 0 else "D100 / D15",
        )
        style(
            right,
            "Dose uncertainty" if i == 0 else "Ratio uncertainty",
            "Cumulative CPU seconds",
            "Relative SE (%)",
        )
        for name in ARMS:
            points = [r for r in trace if r["arm"] == name and r["metric"] == key]
            x, cpu, y, u, rel = (
                np.array([r[label] for r in points], dtype=float)
                for label in ("records", "cpu_s", "estimate", "u", "relative_se_pct")
            )
            color = COLORS[name]
            left.plot(x / 1e6, y, ".-", color=color, lw=1.5, ms=5)
            left.fill_between(x / 1e6, y - u, y + u, color=color, lw=0, alpha=0.09)
            right.plot(cpu, rel, ".-", color=color, lw=1.5, ms=5)
        for ax in (left, right):
            ax.set_xlim(left=0)
            ax.xaxis.set_major_locator(MaxNLocator(nbins=6))
        left.yaxis.get_offset_text().set_color(MUTED)
        right.set_ylim(bottom=0)
    fig.savefig(out / "convergence.png", dpi=145)
