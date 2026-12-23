"""Headless water study plots. Lines join sampled estimates without smoothing."""

import numpy as np
from matplotlib.figure import Figure
from matplotlib.lines import Line2D

from .matched_plot import BLUE, GRID, INK, MUTED, ORANGE, TEAL
from .water_field import BINS
from .water_peak import GRID as PEAK_GRID
from .water_scores import Curve, xy_difference


def page(w, result, title, rows, cols, height, note):
    f = Figure(figsize=(13, height), facecolor="white")
    f.text(0.065, 1 - 0.44 / height, title, weight="bold", fontsize=21, color=INK)
    a, b, c, d = w.study.beam.field.jaws_mm
    meta = result["comparator"]
    factors = (
        f"   /   split ×{w.vr[0]}, XCSE ×{w.vr[1]}" if w.vr and w.vr != (1, 1) else ""
    )
    input_label = (
        "Generated input" if result["generated_fixture"] else f"6X part {w.parts}"
    )
    source = (meta["provenance"] + " scans") if meta else "no comparator scans"
    f.text(
        0.065,
        1 - 0.78 / height,
        f"{input_label}    /    {b - a:g} × {d - c:g} mm jaws    /    100 cm SSD    /    {result['records']:,} records    /    {w.njobs} jobs    /    {source}{factors}",
        fontsize=10 if factors or w.additional else 11,
        color=MUTED,
    )
    axes = f.subplots(rows, cols, squeeze=False)
    f.subplots_adjust(
        left=0.079,
        right=0.966,
        bottom=0.94 / height,
        top=1 - 1.58 / height,
        wspace=0.26,
        hspace=0.53,
    )
    for ax in axes.flat:
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.spines["bottom"].set_color(GRID)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color=GRID, linewidth=0.8)
        ax.tick_params(length=0, pad=6, labelcolor=MUTED, labelsize=9)
        ax.xaxis.label.set_color(MUTED)
        ax.yaxis.label.set_color(MUTED)
    f.text(
        0.065, 0.15 / height, "Research only   /   " + note, fontsize=9.5, color=MUTED
    )
    return f, axes


def label(ax, title, x, y):
    ax.set_title(title, loc="left", weight="bold", color=INK, pad=10, fontsize=12)
    ax.set_xlabel(x, labelpad=6)
    ax.set_ylabel(y, labelpad=5)


def line(ax, curve, color, reference, marker="o"):
    q, u = curve.values()
    ax.fill_between(curve.axis, q - u, q + u, color=color, alpha=0.14, lw=0)
    ax.plot(curve.axis, q, color=color, lw=1.4)
    if reference is not None:
        ax.scatter(
            *reference,
            marker=marker,
            facecolors="white",
            edgecolors=color,
            s=30,
            lw=1.4,
            zorder=4,
        )


def legend(f, items, height):
    handles = [
        Line2D(
            [],
            [],
            label=name,
            color=color,
            lw=2 if not m else 0,
            marker=m,
            markerfacecolor="white",
            markeredgewidth=1.4,
            markersize=6,
        )
        for name, color, m in items
    ]
    f.legend(
        handles=handles,
        loc="upper right",
        bbox_to_anchor=(0.97, 1 - 0.88 / height),
        frameon=False,
        ncol=len(items),
        labelcolor=INK,
        fontsize=10,
    )


def pdd_plot(folder, w, result, curves, ref):
    f, axes = page(
        w,
        result,
        "Central-axis depth dose",
        1,
        2,
        5.8,
        (
            "Bands include peak reselection across whole jobs. The fitted peak sets 100%. Raw bins can exceed 100%."
            if result["peak_fit"]
            else "Sparse buildup. Bands are conditional on the sampled peak when available."
        ),
    )
    key = ("pdd", 0)
    curve = curves[key]
    width = result["strip_and_pdd_width_mm"]
    for ax, xmax, title in zip(
        axes[0],
        [300, 50],
        [f"Full tank   /   {width:g} mm square", "Buildup and near surface"],
    ):
        line(ax, curve, BLUE, ref.get(key))
        if not np.any(curve.jobs):
            ax.text(0.5, 0.65, "No scored PDD", ha="center", transform=ax.transAxes)
        ax.set_xlim(0, xmax)
        ax.set_ylim(bottom=0)
        peak = result["sampled_dmax_mm"]
        if peak is not None and peak <= xmax:
            ax.axvline(peak, color=ORANGE, ls="--", lw=1.2)
        if curve.peak:
            fit = curve.peak
            ax.plot(PEAK_GRID, 100 * fit.fitted / fit.fitted.max(), color=TEAL, lw=2.0)
            ax.axvline(fit.summary["dmax_mm"], color=TEAL, lw=1.4)
            if xmax == 50:
                ax.axvspan(*fit.summary["percentile_95_mm"], color=TEAL, alpha=0.08)
                ax.text(
                    0.98,
                    0.06,
                    f"Fitted dmax {fit.summary['dmax_mm']:g} ± {fit.summary['u_dmax_mm']:.1f} mm",
                    ha="right",
                    transform=ax.transAxes,
                    color=INK,
                )
        label(ax, title, "Depth in water (mm)", "PDD (%)")
    items = [("EGSnrc", BLUE, None), ("Sampled maximum", ORANGE, None)]
    if curve.peak:
        items.append(("Fit and 95% dmax interval", TEAL, None))
    if key in ref:
        items.append(("Reference", BLUE, "o"))
    legend(f, items, 5.8)
    f.savefig(folder / "pdd.png", dpi=145)


def profile_plot(folder, w, result, curves, ref):
    depths = result["depths_mm"]
    for start in range(0, len(depths), 6):
        page_depths = depths[start : start + 6]
        rows = (len(page_depths) + 1) // 2
        height = 2.55 + 3.05 * rows
        slab, width = result["profile_slab_mm"], result["strip_and_pdd_width_mm"]
        f, axes = page(
            w,
            result,
            "Lateral profiles in water",
            rows,
            2,
            height,
            f"Shared {width:g} × {width:g} mm CAX square. Shading shows ±1 paired SE. Cross-strip width {width:g} mm, depth slab {slab:g} mm.",
        )
        for ax, d in zip(axes.flat, page_depths):
            for k, color, marker in (
                ("profile_x", BLUE, "o"),
                ("profile_y", TEAL, "s"),
            ):
                key = (k, d)
                line(ax, curves[key], color, ref.get(key), marker)
            missing = [k for k in "xy" if not curves["profile_" + k, d].reference.any()]
            if missing:
                ax.text(
                    0.5,
                    0.8,
                    "No CAX score on " + " and ".join(missing).upper(),
                    ha="center",
                    transform=ax.transAxes,
                )
            ax.set_xlim(-150, 150)
            ax.set_ylim(bottom=0)
            ax.axhline(50, color=MUTED, lw=0.8, ls=":")
            label(ax, f"{d:g} mm depth", "Lateral position (mm)", "Relative dose (%)")
        for ax in list(axes.flat)[len(page_depths) :]:
            ax.set_visible(False)
        items = [("X", BLUE, None), ("Y", TEAL, None)]
        if any(k != "pdd" for k, d in ref):
            items.extend([("X reference", BLUE, "o"), ("Y reference", TEAL, "s")])
        legend(f, items, height)
        f.savefig(
            folder / ("profiles" + (f"-{start // 6 + 1}" if start else "") + ".png"),
            dpi=145,
        )


def residual_plot(folder, w, result, curves, comparison, ref):
    keys = list(ref) if ref else [("xy", d) for d in result["depths_mm"]]
    for start in range(0, len(keys), 6):
        group = keys[start : start + 6]
        rows = (len(group) + 1) // 2
        height = 2.55 + 2.9 * rows
        title = (
            "EGSnrc minus reference" if ref else "X minus Y at equal lateral positions"
        )
        note = (
            "Bars show ±1 MC SE. Reference uncertainty is unavailable."
            if ref
            else "Shared central square. Shading shows ±1 SE with paired X and Y scores."
        )
        f, axes = page(
            w, result, title, rows, 2, height, note + " Units are percentage points."
        )
        for ax, (k, d) in zip(axes.flat, group):
            ax.axhline(0, color=MUTED, lw=0.9, ls="--")
            if ref:
                points = [
                    t
                    for t in comparison
                    if t["kind"] == k
                    and (not d or t["depth_mm"] == d)
                    and t["status"] == "compared"
                ]
                if points:
                    x, y, u = (
                        [p[a] for p in points]
                        for a in (
                            "position_mm" if d else "depth_mm",
                            "delta_pp",
                            "u_mc_pp",
                        )
                    )
                    ax.errorbar(
                        x, y, yerr=u, fmt="o", color=ORANGE, capsize=3, ms=4, lw=1
                    )
                else:
                    ax.text(
                        0.5,
                        0.65,
                        "No comparable points",
                        ha="center",
                        transform=ax.transAxes,
                    )
            else:
                x, y, u = xy_difference(curves, d)
                ax.fill_between(x, y - u, y + u, color=ORANGE, alpha=0.14)
                ax.plot(x, y, color=ORANGE, lw=1.3)
            name = {"profile_x": "X", "profile_y": "Y", "xy": "X − Y", "pdd": "PDD"}[k]
            label(
                ax,
                name + (f"   /   {d:g} mm depth" if d else ""),
                "Lateral position (mm)" if d else "Depth (mm)",
                "Difference (pp)",
            )
        for ax in list(axes.flat)[len(group) :]:
            ax.set_visible(False)
        f.savefig(
            folder / ("residuals" + (f"-{start // 6 + 1}" if start else "") + ".png"),
            dpi=145,
        )


def diagnostics(folder, w, result, current, occl, hist):
    f, axes = page(
        w,
        result,
        "Field size, lateral transport and detector volume",
        2,
        2,
        9.1,
        "Clearance is a TG-155 screen. Side currents exclude end faces. Neither check proves LCPE. Sparse bins are omitted from the balance plot.",
    )
    a, b, c, d = axes.flat
    for region, color in (("CAX", BLUE), ("A19_body", TEAL)):
        rows = [t for t in result["clearance"] if t["region"] == region]
        z = [t["depth_mm"] for t in rows]
        a.plot(
            z,
            [t["min_geometric_clearance_mm"] for t in rows],
            color=color,
            label=region.replace("_", " "),
            lw=1.7,
        )
        a.scatter(
            z,
            [
                np.nan
                if t["min_profile_clearance_mm"] is None
                else t["min_profile_clearance_mm"]
                for t in rows
            ],
            color=color,
            s=22,
        )
    a.axhline(
        result["r_lcpe_mm"],
        ls="--",
        color=ORANGE,
        lw=1.2,
        label=f"rLCPE {result['r_lcpe_mm']:.1f} mm",
    )
    a.legend(frameon=False, ncol=3, fontsize=8)
    label(
        a,
        "Geometric edge distance and 50% crossings (dots)",
        "Depth (mm)",
        "Nearest edge (mm)",
    )
    b.axhline(0, color=MUTED, lw=0.9, ls="--")
    any_data = False
    for width, color in zip((w.pitch, 3 * w.pitch, 5 * w.pitch), (BLUE, TEAL, ORANGE)):
        rows = [t for t in current if t["faces"] == "all" and t["width_mm"] == width]
        for_plot = [t for t in rows if t["diagnostic"] != "sparse"]
        if for_plot:
            any_data = True
            b.errorbar(
                [(t["z_start_mm"] + t["z_end_mm"]) / 2 for t in for_plot],
                [100 * t["net_over_sum"] for t in for_plot],
                yerr=[100 * t["u_net_over_sum"] for t in for_plot],
                color=color,
                fmt="o",
                capsize=2,
                ms=3,
                lw=0.9,
                label=f"{width} mm",
            )
        if width == w.pitch * 5:
            for key, col in (("in", TEAL), ("out", ORANGE)):
                c.step(
                    [t["z_start_mm"] for t in rows] + [300],
                    [t[key + "_MeV_per_record"] for t in rows]
                    + [rows[-1][key + "_MeV_per_record"]],
                    where="post",
                    lw=1.5,
                    color=col,
                    label=key.capitalize(),
                )
    if any_data:
        b.legend(frameon=False, ncol=3, fontsize=8)
    else:
        b.text(
            0.5,
            0.7,
            "Insufficient crossings for a balance estimate",
            ha="center",
            transform=b.transAxes,
            color=MUTED,
        )
    label(
        b,
        "Lateral kinetic energy balance   /   ±1 SE",
        "Depth (mm)",
        "(Out − in) / (out + in) (%)",
    )
    label(
        c,
        f"Electrons and positrons   /   {5 * w.pitch} mm column",
        "Depth (mm)",
        "MeV per record",
    )
    c.legend(frameon=False, ncol=2, fontsize=9)
    d.axhline(1, ls="--", color=MUTED, lw=1)
    valid = [
        row
        for row in result["volume_averaging"]
        if row["cube_over_mask"] is not None
        and min(row["nonzero_mask_jobs"], row["nonzero_cube_jobs"]) >= 2
    ]
    if valid:
        d.errorbar(
            [t["depth_mm"] for t in valid],
            [t["cube_over_mask"] for t in valid],
            yerr=[t["u_cube_over_mask"] for t in valid],
            fmt="o",
            color=BLUE,
            capsize=4,
        )
    else:
        d.text(0.5, 0.7, "Insufficient deposits", ha="center", transform=d.transAxes)
    label(
        d,
        f"Water only   /   {w.study.cube_mm:g} mm cube and A19 cavity",
        "Depth (mm)",
        "Cube / cavity",
    )
    f.savefig(folder / "diagnostics.png", dpi=145)

    f, axes = page(
        w,
        result,
        "Apparent source visibility",
        2,
        2,
        9.2,
        "Forward photons near CAX, re-aimed at each point. The apparent origin includes scatter. Obstruction is geometric and does not change transport.",
    )
    a, b, c, d = axes.flat
    a.grid(False)
    im = a.imshow(
        np.log10(1 + hist.T),
        origin="lower",
        extent=[BINS[0], BINS[-1]] * 2,
        cmap="viridis",
        interpolation="nearest",
    )
    f.colorbar(im, ax=a, label="log₁₀(1 + photons)", pad=0.035)
    label(a, "Back-projection to the target plane", "X (mm)", "Y (mm)")
    src = result["occlusion"]
    for radius, color in zip((1, 2, 3), (BLUE, TEAL, ORANGE)):
        values = [t[f"blocked_core_{radius}mm"] for t in src["cax"]]
        b.plot(
            result["depths_mm"],
            [100 * v if v is not None else np.nan for v in values],
            marker="o",
            lw=1.2,
            ms=4,
            color=color,
            label=f"{radius} mm core",
        )
    b.legend(frameon=False, ncol=3, fontsize=8)
    b.set_ylim(-4, 110)
    label(
        b,
        f"CAX   /   {src['photons_in_1_2_3mm_cores'][1]:,} photons in 2 mm core",
        "Depth (mm)",
        "Blocked (%)",
    )
    for ax, axis in zip((c, d), "xy"):
        for z in result["depths_mm"]:
            rows = [t for t in occl if t["axis"] == axis and t["depth_mm"] == z]
            ax.plot(
                [t["position_mm"] for t in rows],
                [
                    np.nan
                    if t["blocked_core_2mm"] is None
                    else 100 * t["blocked_core_2mm"]
                    for t in rows
                ],
                label=f"{z:g} mm",
                lw=1.5,
            )
        ax.set_ylim(-4, 104)
        label(
            ax,
            f"{axis.upper()} visibility scan   /   2 mm core",
            "Lateral position (mm)",
            "Blocked (%)",
        )
    if len(result["depths_mm"]) <= 8:
        handles, labels = c.get_legend_handles_labels()
        f.legend(
            handles,
            labels,
            loc="upper right",
            bbox_to_anchor=(0.963, 1 - 0.89 / 9.2),
            ncol=len(handles),
            frameon=False,
            fontsize=9,
            labelcolor=INK,
        )
    f.savefig(folder / "source_visibility.png", dpi=145)


def plots(folder, w, result, curves, comparison, ref, current, occl, hist):
    sensitivity_plot(folder, w, result, curves)
    pdd_plot(folder, w, result, curves, ref)
    profile_plot(folder, w, result, curves, ref)
    residual_plot(folder, w, result, curves, comparison, ref)
    diagnostics(folder, w, result, current, occl, hist)


def sensitivity_plot(folder, w, result, curves):
    """Hold the raw dose strips fixed while switching the normalization."""
    f, axes = page(
        w,
        result,
        "Peak selection and profile normalization",
        2,
        2,
        8.9,
        "Peak estimates resample whole jobs. Bars show ±1 SE for paired X − Y means. Both lower panels use identical raw strips.",
    )
    ax, b, c, e = axes.flat
    fit = curves["pdd", 0].peak
    label(ax, "Fitted peak across bootstrap draws", "Depth in water (mm)", "Draws (%)")
    if fit:
        ax.hist(
            fit.draw_depths,
            bins=np.arange(4.5, 46),
            weights=np.full(len(fit.draw_depths), 100 / len(fit.draw_depths)),
            color=TEAL,
        )
        ax.axvline(
            fit.summary["dmax_mm"], color=INK, ls="--", lw=1.2, label="Fitted peak"
        )
        ax.axvline(
            result["sampled_dmax_mm"],
            color=ORANGE,
            ls=":",
            lw=1.5,
            label="Sampled maximum",
        )
        ax.legend(frameon=False, fontsize=9)
    else:
        ax.text(
            0.5, 0.5, "Insufficient buildup scores", ha="center", transform=ax.transAxes
        )
    label(
        b, "Mean X − Y at 10–40 mm off axis", "Depth in water (mm)", "Difference (pp)"
    )
    b.axhline(0, ls="--", color=MUTED, lw=0.9)
    rows = result["normalization_contrasts"]
    for mode, color in (("separate", ORANGE), ("shared", BLUE)):
        use = [r for r in rows if r[mode + "_pp"] is not None]
        b.errorbar(
            [r["depth_mm"] for r in use],
            [r[mode + "_pp"] for r in use],
            yerr=[r["u_" + mode + "_pp"] for r in use],
            color=color,
            fmt="o",
            ms=5,
            capsize=3,
            label=mode.capitalize(),
        )
    b.legend(frameon=False, fontsize=9, loc="best", ncol=2)
    d = max(result["depths_mm"])
    for ax, title in ((c, "Separate central strips"), (e, "Shared central square")):
        label(
            ax,
            f"{d:g} mm depth   /   {title}",
            "Lateral position (mm)",
            "Relative dose (%)",
        )
        for k, color in zip("xy", (BLUE, TEAL)):
            curve = curves["profile_" + k, d]
            if ax is c:
                curve = Curve(curve.axis, curve.jobs, curve.anchor)
            line(ax, curve, color, None)
        ax.axhline(100, color=MUTED, ls=":", lw=0.9)
        ax.set_xlim(-150, 150)
    top = max(c.get_ylim()[1], e.get_ylim()[1], 105)
    c.set_ylim(0, top)
    e.set_ylim(0, top)
    legend(f, [("X", BLUE, None), ("Y", TEAL, None)], 8.9)
    f.savefig(folder / "normalization.png", dpi=145)
