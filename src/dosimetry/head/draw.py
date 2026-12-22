"""Figures made from the input parameters and unsmoothed water scores."""

from __future__ import annotations

import numpy as np
from matplotlib import colors, patches, transforms
from matplotlib.figure import Figure
from matplotlib.ticker import MaxNLocator, PercentFormatter

from .model import rectangles

NAVY = "#122e45"
GRAY = "#4c6579"
GRID = "#d5e2e9"
TEAL = "#007f7d"
GOLD = "#c87422"
INK = dict(open="#155a97", offset="#008174", stair="#cf5b19", rotated="#734bb0", closed="#455564")
LABELS = dict(
    open="Open", offset="Offset jaws", stair="Stepped MLC", rotated="Rotated MLC", closed="Closed MLC"
)


def page(title, subtitle):
    fig = Figure(figsize=(15, 8.8), facecolor="#fbfcfe")
    fig.text(0.055, 0.946, title, color=NAVY, fontsize=23, weight="bold", va="center")
    fig.text(0.055, 0.902, subtitle, color=GRAY, fontsize=11)
    fig.text(
        0.950,
        0.945,
        "SYNTHETIC   /   RESEARCH ONLY",
        color=TEAL,
        weight="bold",
        size=10,
        ha="right",
        va="center",
    )
    return fig


def style(ax, xlabel="", ylabel="", grid=True):
    ax.set_facecolor("#fbfcfe")
    ax.spines[["top", "right"]].set_visible(False)
    for sp in ax.spines.values():
        sp.set_color("#b5cad6")
    ax.tick_params(colors=GRAY, labelsize=9, length=3)
    ax.set_xlabel(xlabel, fontsize=10, color=GRAY)
    ax.set_ylabel(ylabel, fontsize=10, color=GRAY)
    ax.set_axisbelow(True)
    if grid:
        ax.grid(color=GRID, alpha=0.77, lw=0.65)


def title(ax, label):
    ax.set_title(label, color=NAVY, loc="left", fontsize=12, weight="bold", pad=10)


def row(fig, names, y, h):
    # The nominal fields and corresponding dose maps use the same physical axes.
    w = h * 8.8 / 15
    centers = np.linspace(0.136, 0.864, len(names)) if len(names) > 1 else [0.5]
    for name, xpos in zip(names, centers):
        ax = fig.add_axes([xpos - w / 2, y, w, h])
        style(ax, grid=False)
        title(ax, LABELS[name])
        ax.set_aspect("equal")
        ax.xaxis.set_major_locator(MaxNLocator(4, steps=[1, 2, 5, 10]))
        ax.yaxis.set_major_locator(MaxNLocator(4, steps=[1, 2, 5, 10]))
        yield name, ax


def model_plot(m, out, names, data):
    ss, w, sad = m["source"], m["water"], m["sad_mm"]
    ssd = w["ssd_mm"]
    n = len(m["leaf_edges_mm"]) - 1
    fig = page(
        "Synthetic linac head",
        f"Focal radius {ss['radius_mm']:g} mm   /   SAD {sad:g} mm   /   "
        f"SSD {ssd:g} mm   /   {n} leaf pairs   /   nominal openings at isocentre",
    )
    ax = fig.add_axes([0.062, 0.542, 0.584, 0.275])
    style(ax, "Distance from source (mm)", "Transverse position (mm)", False)
    title(ax, "Beam path   ·   component projections")
    end = ssd + w["nz"] * w["dz_mm"]
    h = w["nxy"] * w["pitch_mm"] * 0.5
    ax.add_patch(patches.Rectangle((ssd, -h), end - ssd, 2 * h, color="#c7e9f4"))
    ax.axvline(sad, color="#468ba8", lw=1, ls=":")
    p = m["primary"]
    gap = min(50, p["projected_radius_mm"] * 0.7)
    slope = gap / sad
    ax.fill([0, end, end], [0, end * slope, -end * slope], color="#fbe2ad", alpha=0.83)
    ax.plot([end, 0, end], [slope * end, 0, -slope * end], color=GOLD, lw=1)
    ax.axhline(0, color="#846336", lw=0.7, ls="--")
    ax.scatter([0], [0], color=GOLD, s=35, zorder=5)
    ax.text(0, -0.065 * h, "Focus", ha="left", va="top", size=9, color=GRAY)
    block_half = m["block_half_width_mm"]
    height = max(h, block_half, p["outer_radius_mm"], end * slope)
    parts = [
        ("Primary", p["z_mm"], p["outer_radius_mm"], p["projected_radius_mm"]),
        ("Y jaws", m["y_jaw_z_mm"], block_half, gap),
        ("X jaws", m["x_jaw_z_mm"], block_half, gap),
        ("MLC", m["mlc_z_mm"], block_half, gap),
    ]
    for i, (tag, (a, b), size, width) in enumerate(parts):
        for sign in (-1, 1):
            ax.fill(
                [a, a, b, b],
                sign * np.array([size, a * width / sad, b * width / sad, size]),
                color=[NAVY, "#4f7188", "#4f7188", TEAL][i],
            )
        ax.text((a + b) / 2, height * 1.04, tag, ha="center", va="bottom", fontsize=9, color=NAVY)
    ax.text((ssd + end) / 2, height * 1.04, "Water", fontsize=9, color=NAVY, ha="center", va="bottom")
    ax.set(xlim=(-0.02 * end, 1.02 * end), ylim=(-1.25 * height, 1.35 * height))
    ax.text(0.99, 0.025, "Illustrative opening", color=GRAY, ha="right", size=8, transform=ax.transAxes)
    spec = fig.add_axes([0.735, 0.542, 0.216, 0.275])
    style(spec, "Photon energy (MeV)", "Probability density (1/MeV)")
    title(spec, "Input spectrum")
    edges = np.asarray(ss["energy_edges_MeV"])
    spec.bar(
        edges[:-1],
        np.asarray(ss["bin_probabilities"]) / np.diff(edges),
        width=np.diff(edges),
        color=TEAL,
        align="edge",
        edgecolor="white",
    )
    avg = data["analytic_mean_energy_MeV"]
    spec.axvline(avg, ls="--", lw=1.3, color=GOLD)
    spec.text(
        0.98,
        0.94,
        f"Mean {avg:.3f} MeV",
        color=NAVY,
        ha="right",
        va="top",
        transform=spec.transAxes,
        fontsize=10,
    )
    spec.set_xlim(0, edges[-1])
    for name, ax in row(fig, names, 0.133, 0.257):
        f = m["fields"][name]
        ang = f["collimator_deg"]
        tr = transforms.Affine2D().rotate_deg(ang) + ax.transData
        ax.set_facecolor("#e7eef4")
        for x1, x2, y1, y2 in rectangles(m, name):
            ax.add_patch(
                patches.Rectangle((x1, y1), x2 - x1, y2 - y1, transform=tr, color=INK[name], lw=0.4)
            )
        a, b, c, d = f["jaws_mm"]
        ax.add_patch(patches.Rectangle((a, c), b - a, d - c, fill=False, ec=NAVY, lw=1.3, transform=tr))
        ax.axhline(0, ls=":", lw=0.8, c=NAVY, alpha=0.65)
        ax.axvline(0, ls=":", lw=0.8, c=NAVY, alpha=0.65)
        lim = ss["target_half_width_mm"] * 0.84
        lim = max(
            lim,
            max(abs(v) for v in f["jaws_mm"]) * 1.18,
            1.06
            * max(
                abs(a * np.cos(np.deg2rad(ang)) - b * np.sin(np.deg2rad(ang)))
                for a in f["jaws_mm"][:2]
                for b in f["jaws_mm"][2:]
            ),
            1.06
            * max(
                abs(a * np.sin(np.deg2rad(ang)) + b * np.cos(np.deg2rad(ang)))
                for a in f["jaws_mm"][:2]
                for b in f["jaws_mm"][2:]
            ),
        )
        ax.set(xlim=(-lim, lim), ylim=(-lim, lim))
        area = data["fields"][name]["area_mm2"]
        ax.text(
            0.5,
            -0.205,
            f"{area / 100:g} cm²   /   {ang:g}°",
            ha="center",
            fontsize=10,
            color=NAVY,
            transform=ax.transAxes,
        )
    fig.text(
        0.055,
        0.021,
        "Apertures in mm   ·   Black outline shows the jaws. Coloured regions show geometric openings. "
        "The beam path above shows both jaw pairs in projection.",
        fontsize=9,
        color=GRAY,
    )
    fig.savefig(out / "head.png", dpi=145)


def water_plot(m, out, report, curves, runs):
    names = list(curves)
    slab = report["fields"][names[0]]["slab_mm"]
    width = report["fields"][names[0]]["central_width_mm"]
    count = runs[names[0]]["histories"]
    unit = report["normalization"]
    ref = report["reference"]
    fig = page(
        "Water dose through the synthetic head",
        f"EGSnrc    /    {count:,} photon histories per field    /    "
        f"Mean dose at {slab[0]:g}–{slab[1]:g} mm depth    /    Relative to {unit}",
    )
    high = max(1.2, max(float(v["plane"].max() / ref) for v in curves.values()))
    norm = colors.Normalize(0, high)
    fov = 0.5 * m["water"]["nxy"] * m["water"]["pitch_mm"]
    for name, ax in row(fig, names, 0.574, 0.26):
        im = ax.imshow(
            curves[name]["plane"] / ref,
            cmap="inferno",
            norm=norm,
            origin="lower",
            extent=[-fov, fov, -fov, fov],
            interpolation="nearest",
        )
        ax.spines[:].set_visible(False)
        ax.tick_params(labelsize=8.5, pad=1.8)
    bar = fig.add_axes([0.565, 0.495, 0.377, 0.014])
    fig.colorbar(im, cax=bar, orientation="horizontal", format=PercentFormatter(1, 0))
    bar.tick_params(colors=GRAY, labelsize=9, length=2)
    bar.spines[:].set_visible(False)
    fig.text(
        0.06, 0.49, "Transverse maps   ·   x to the right, y upward   ·   mm", color=GRAY, fontsize=10
    )
    depth = fig.add_axes([0.073, 0.123, 0.395, 0.269])
    prof = fig.add_axes([0.555, 0.123, 0.394, 0.269])
    style(depth, "Depth in water (mm)", "Relative dose")
    style(prof, "Transverse x (mm)", "Relative dose")
    title(depth, f"Depth curve   ·   central {width:g} × {width:g} mm")
    title(prof, f"Transverse profile   ·   central {width:g} mm strip")
    ymax = max(1.2, 1.05 * max(max(c["depth"].max(), c["profile"].max()) / ref for c in curves.values()))
    for name, c in curves.items():
        kw = dict(color=INK[name], label=LABELS[name], lw=1.9, ls="--" if name == "rotated" else "-")
        depth.plot(c["z"], c["depth"] / ref, **kw)
        prof.plot(c["x"], c["profile"] / ref, **kw)
    depth.set_xlim(0, m["water"]["nz"] * m["water"]["dz_mm"])
    prof.set_xlim(-fov, fov)
    for ax in (depth, prof):
        ax.set_ylim(0, ymax)
        ax.yaxis.set_major_formatter(PercentFormatter(1, 0))
    handles, labels = depth.get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        ncol=len(names),
        loc="lower center",
        bbox_to_anchor=(0.5, 0.009),
        frameon=False,
        fontsize=10,
        labelcolor=NAVY,
        handlelength=2.8,
    )
    fig.savefig(out / "water.png", dpi=145)
