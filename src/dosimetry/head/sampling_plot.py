"""Headless comparison figures, regenerated from the same tables as the CSVs."""

from __future__ import annotations

import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

from .motion import exposure
from .sampling import ALL, METHODS, REFERENCE, delivery
from .sampling_analysis import band_labels, rms

INK = "#132b40"
GRAY = "#465e70"
GRID = "#dee6ea"
COLORS = {
    "uniform": "#3564ac",
    "random": "#bf5a21",
    "stratified": "#8152a0",
    "adaptive": "#008074",
    "reference": INK,
}
MARKERS = {"uniform": "o", "random": "s", "stratified": "^", "adaptive": "D", "reference": ""}
DIFF = LinearSegmentedColormap.from_list(
    "dose difference", ["#194879", "#57a6b9", "#fafaf5", "#eda956", "#ac3633"]
)


def _page(title, caption, design, height=8):
    fig = Figure(figsize=(13, height), facecolor="white")
    fig.text(0.07, 0.929, title, color=INK, weight="bold", size=22)
    fig.text(0.07, 0.884, caption, color=GRAY, size=11)
    label = design["pattern"].upper()
    if design["gap_mm"] is not None:
        label += f"   {design['gap_mm']:g} mm"
    fig.text(
        0.95,
        0.936,
        "SYNTHETIC    /    " + label,
        ha="right",
        color=COLORS["adaptive"],
        size=10,
        weight="bold",
    )
    return fig


def _axes(fig, box, title, axis="x"):
    ax = fig.add_axes(box)
    ax.set_title(title, loc="left", size=13, color=INK, weight="bold", pad=13)
    ax.spines[:].set_visible(False)
    ax.tick_params(colors=GRAY, length=0, labelsize=10, pad=6)
    ax.set_axisbelow(True)
    if axis:
        ax.grid(axis=axis, color=GRID, lw=0.8)
    return ax


def _caption(d):
    return (
        f"{d['states']} positions per method     /     {d['budget']:,} histories per delivery"
        f"     /     {d['repeats']} independent repeats"
    )


def _labels(ax):
    ax.set_yticks(range(4), [m.capitalize() for m in METHODS])
    ax.set_ylim(3.55, -0.55)
    ax.xaxis.set_major_locator(MaxNLocator(5))


def _rms_panel(fig, box, title, rows, key, digits):
    ax = _axes(fig, box, title)
    _labels(ax)
    all_values = [[r[key] for r in rows if r["method"] == m] for m in METHODS]
    limit = max(max(map(max, all_values)), 0.01)
    for i, (method, values) in enumerate(zip(METHODS, all_values)):
        v = rms(values)
        ax.barh(i, v, color=COLORS[method], height=0.48, alpha=0.84)
        ax.scatter(
            values, [i] * len(values), s=28, color="white", ec=COLORS[method], lw=1.3, zorder=3
        )
        ax.text(
            max(values) + limit * 0.045,
            i,
            f"{v:.{digits}f}",
            color=INK,
            va="center",
            fontsize=10,
            weight="bold",
        )
    ax.set_xlim(0, limit * 1.28)


def _maps(fig, images, limit, unit, bottom=0.185):
    for i, (m, img) in enumerate(zip(METHODS, images)):
        ax = _axes(fig, [0.073 + i * 0.225, bottom, 0.195, 0.264], m.capitalize(), None)
        extent = 50 if unit == "MU" else 52.5
        im = ax.imshow(
            img,
            origin="lower",
            interpolation="nearest",
            cmap=DIFF,
            vmin=-limit,
            vmax=limit,
            extent=(-extent, extent, -extent, extent),
            aspect="auto",
        )
        ax.set_xticks([-40, 0, 40])
        ax.set_yticks([-40, 0, 40])
        if i:
            ax.tick_params(labelleft=False)
        else:
            ax.set_ylabel("Y (mm)", color=GRAY)
        ax.set_xlabel("X (mm)", color=GRAY)
    bar = fig.colorbar(
        im,
        cax=fig.add_axes([0.351, 0.067, 0.3, 0.016]),
        orientation="horizontal",
        ticks=[-limit, -limit / 2, 0, limit / 2, limit],
    )
    bar.outline.set_visible(False)
    bar.ax.tick_params(colors=GRAY, labelsize=9, length=0)
    fig.text(0.675, 0.07, unit, va="center", size=10, color=GRAY)


def geometry(folder, plan, tables):
    d = plan["design"]
    fig = _page(
        "How the MLC was sampled",
        f"{d['states']} apertures per method     /     {d['repeats']} repeats     /     Geometric opening at isocentre",
        d,
        8.5,
    )
    _rms_panel(
        fig, [0.142, 0.605, 0.328, 0.186], "Opening RMS error (MU)", tables["geometry"], "rms_mu", 3
    )
    ax = _axes(fig, [0.608, 0.605, 0.335, 0.186], "Sample locations in repeat 1")
    _labels(ax)
    traj = delivery(d["pattern"], d["gap_mm"])
    x = np.arange(-49.975, 50, 0.05)
    y = np.arange(-47.5, 50, 5)
    exact = exposure(traj, x, y)
    images = []
    for i, m in enumerate(METHODS):
        c = next(c for c in plan["cases"] if c["method"] == m)
        pts = c["jobs"][: c["states"]]
        ax.scatter(
            [p["mu"] for p in pts],
            [i] * len(pts),
            s=[30 * p["weight"] * len(pts) for p in pts],
            color=COLORS[m],
            alpha=0.83,
            edgecolors="none",
        )
        images.append(exposure(traj, x, y, pts) - exact)
    ax.set(xlim=(-2, traj.mu[-1] + 2))
    ax.set_xlabel("Cumulative MU     /     Dot area scales with MU weight", color=GRAY)
    fig.text(
        0.142,
        0.53,
        "Bars pool the squared errors. Circles show individual repeats.",
        color=GRAY,
        size=9,
    )
    fig.text(
        0.073,
        0.476,
        "Sampled opening minus exact opening, repeat 1",
        color=INK,
        weight="bold",
        size=13,
    )
    # Use one symmetric scale for all four maps, including the largest excursion.
    limit = max(0.01, float(np.ceil(np.max(np.abs(images)) * 100) / 100))
    _maps(fig, images, limit, "MU", bottom=0.15)
    fig.savefig(folder / "geometry.png", dpi=150)


def _paired_panel(fig, box, title, rows, fields, labels, digits=1):
    ax = _axes(fig, box, title)
    _labels(ax)
    vals = [r[k] for r in rows for k in fields if r[k] is not None]
    limit = max(0.01, max(vals))
    for i, row in enumerate(rows):
        color = COLORS[row["method"]]
        for k, field in enumerate(fields):
            v = row[field]
            pos = i + (k - 0.5) * 0.32
            if v is None:
                ax.text(0, pos, "unresolved", va="center", color=GRAY, size=8)
                continue
            ax.barh(pos, v, color=color, alpha=1 if k == 0 else 0.39, height=0.26)
            ax.text(v + 0.025 * limit, pos, f"{v:.{digits}f}", va="center", size=8.5, color=INK)
    ax.set_xlim(0, limit * 1.22)
    handles = [
        Line2D([], [], lw=6, color=INK, alpha=1 if k == 0 else 0.39, label=label)
        for k, label in enumerate(labels)
    ]
    ax.legend(
        handles=handles,
        ncol=2,
        frameon=False,
        loc="upper left",
        bbox_to_anchor=(-0.03, -0.15),
        labelcolor=GRAY,
        fontsize=9,
        handlelength=1.25,
    )


def comparison(folder, plan, tables):
    d = plan["design"]
    rows = tables["comparison"]
    fig = _page("MLC sampling in water", _caption(d), d)
    _paired_panel(
        fig,
        [0.144, 0.60, 0.328, 0.188],
        "Opening RMS in profile region (MU)",
        rows,
        ("core_rms_mu", "binned_rms_mu"),
        ("Continuous", "5 mm average"),
        digits=3,
    )
    _rms_panel(
        fig,
        [0.621, 0.60, 0.328, 0.188],
        "Single-delivery profile RMSE (%)",
        tables["deliveries"],
        "difference_pct",
        2,
    )
    fig.text(
        0.621,
        0.528,
        "Bars pool squared errors. Circles show individual repeats.",
        color=GRAY,
        size=9,
    )
    _paired_panel(
        fig,
        [0.144, 0.214, 0.328, 0.188],
        "Mean profile versus reference (%)",
        rows,
        ("mean_difference_pct", "combined_se_pct"),
        ("RMS difference", "Combined standard error"),
    )
    _paired_panel(
        fig,
        [0.621, 0.214, 0.328, 0.188],
        "Variation in a single delivery (%)",
        rows,
        ("transport_sd_pct", "schedule_sd_pct"),
        ("EGSnrc noise", "Sampling SD"),
    )
    fig.text(
        0.07,
        0.06,
        f"Profiles at 20–50 mm depth. Percentages use the RMS of the mean reference profile "
        f"({d['reference_states']} strata, {d['reference_factor']}× histories per repeat).",
        color=GRAY,
        size=10,
    )
    fig.savefig(folder / "comparison.png", dpi=150)


def profiles(folder, plan, tables):
    d = plan["design"]
    labels = band_labels(d)
    fig = _page(
        "Lateral water profiles",
        "Mean dose per common source fluence at 20–50 mm depth     /     Bands show ±1 standard error across repeats",
        d,
    )
    handles = []
    for i, label in enumerate(labels):
        box = (
            [0.095, 0.168, 0.84, 0.566]
            if len(labels) == 1
            else [0.091 + (i % 2) * 0.478, 0.506 - (i // 2) * 0.371, 0.373, 0.237]
        )
        ax = _axes(fig, box, label, "y")
        for m in ALL:
            rows = [r for r in tables["profiles"] if r["method"] == m and r["band"] == label]
            x = [r["x_mm"] for r in rows]
            mean = np.array([r["mean_per_fluence"] for r in rows]) * 1e12
            se = np.array([r["se_per_fluence"] for r in rows]) * 1e12
            ax.fill_between(x, mean - se, mean + se, color=COLORS[m], alpha=0.10, lw=0)
            (line,) = ax.plot(
                x,
                mean,
                color=COLORS[m],
                ls="--" if m == REFERENCE else "-",
                lw=1.65,
                ms=3.7,
                marker=MARKERS[m],
                label=m.capitalize(),
            )
            if i == 0:
                handles.append(line)
        ax.set(xlim=(-40, 40), xticks=[-40, -20, 0, 20, 40])
        ax.yaxis.set_major_locator(MaxNLocator(4))
        if len(labels) == 1 or i >= 2:
            ax.set_xlabel("X (mm)", color=GRAY)
        if i % 2 == 0:
            ax.set_ylabel("Dose / fluence  (×10⁻¹²)", color=GRAY)
    fig.legend(
        handles=handles,
        ncol=5,
        frameon=False,
        loc="center",
        bbox_to_anchor=(0.5, 0.832),
        labelcolor=INK,
    )
    fig.text(
        0.07,
        0.027,
        "All curves retain the same source normalization. The reference is an independent estimate with finite sampling and transport uncertainty.",
        size=10,
        color=GRAY,
    )
    fig.savefig(folder / "profiles.png", dpi=150)


def water_maps(folder, plan, water):
    d = plan["design"]
    mask = np.abs(water["x_mm"]) <= 50.0001
    ref = water[REFERENCE]
    peak = ref.max()
    images = [100 * (water[m] - ref)[mask][:, mask] / peak for m in METHODS]
    fig = _page(
        "Where dose differences occur",
        "Mean dose over all repeats, averaged at 20–50 mm depth     /     Same display scale for all methods",
        d,
        8.5,
    )
    ax = _axes(fig, [0.073, 0.562, 0.32, 0.237], "Reference dose", None)
    im = ax.imshow(
        100 * ref[mask][:, mask] / peak,
        origin="lower",
        extent=(-52.5, 52.5, -52.5, 52.5),
        vmin=0,
        vmax=100,
        cmap="viridis",
        interpolation="nearest",
        aspect="equal",
    )
    ax.set(xlabel="X (mm)", ylabel="Y (mm)", xticks=[-40, 0, 40], yticks=[-40, 0, 40])
    bar = fig.colorbar(
        im, cax=fig.add_axes([0.332, 0.562, 0.011, 0.237]), ticks=[0, 25, 50, 75, 100]
    )
    bar.ax.tick_params(colors=GRAY, length=0)
    bar.outline.set_visible(False)
    fig.text(0.455, 0.761, "Reading the maps", size=13, weight="bold", color=INK)
    fig.text(0.455, 0.704, "The reference slab peak sets 100% for every map.", color=GRAY, size=11)
    fig.text(
        0.455, 0.654, "Blue is lower than the reference. Orange is higher.", color=GRAY, size=11
    )
    fig.text(
        0.455,
        0.604,
        "Each pixel spans 5 mm. Differences include Monte Carlo noise.",
        color=GRAY,
        size=11,
    )
    fig.text(
        0.073,
        0.456,
        "Method minus reference, as a percentage of the reference peak",
        size=13,
        weight="bold",
        color=INK,
    )
    _maps(fig, images, max(0.01, float(np.ceil(np.max(np.abs(images))))), "% of peak", bottom=0.139)
    fig.savefig(folder / "water.png", dpi=150)


def draw(folder, plan, tables, water):
    geometry(folder, plan, tables)
    if water is not None:
        comparison(folder, plan, tables)
        profiles(folder, plan, tables)
        water_maps(folder, plan, water)
