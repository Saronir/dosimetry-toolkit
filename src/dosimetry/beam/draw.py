"""Longitudinal section drawn from the same solids exported for EGSnrc."""

from .a19 import CENTRE, sections


def draw_chamber(path):
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    navy, gold, gas, water = "#203d52", "#e89c34", "#fff7de", "#d8eef2"
    fig, ax = plt.subplots(figsize=(11, 4.6))
    fig.subplots_adjust(left=0.075, right=0.98, bottom=0.20, top=0.80)
    ax.set_facecolor(water)
    ax.set_aspect("equal")
    for layer in sections():
        x = [layer.start - CENTRE, layer.end - CENTRE]
        for i in reversed(range(len(layer.media))):
            y = [layer.top[i], layer.bottom[i]]
            color = gas if layer.media[i] == "air" else navy
            if i == 0 and len(layer.media) == 3:
                color = gold
            ax.fill_between(
                x,
                [-v for v in y],
                y,
                facecolor=color,
                edgecolor=color,
                lw=0.6,
                antialiased=False,
            )
    ax.axvline(0, color="#b63953", ls="--", lw=1.2)
    ax.annotate(
        "",
        xy=(0, 4.65),
        xytext=(-CENTRE, 4.65),
        arrowprops={"arrowstyle": "<->", "color": navy},
    )
    ax.text(-CENTRE / 2, 5.15, "13.0 mm to centroid", ha="center", color=navy)
    ax.text(0.65, 5.1, "CAX", color="#a5203f", weight="bold")
    ax.text(5.1, 1.6, "0.620 cm³ air", color=navy, ha="center")
    ax.text(19, 0, "Approximate rear assembly", color="white", ha="center", va="center")
    ax.set(
        xlim=(-15, 32),
        ylim=(-6.5, 6.5),
        xlabel="Position along chamber axis (mm)",
        ylabel="Transverse position (mm)",
    )
    ax.set_xticks([-13, -10, -5, 0, 5, 10, 15, 20, 25, 30])
    ax.tick_params(length=0, pad=6, colors=navy)
    for spine in ax.spines.values():
        spine.set_visible(False)
    fig.text(
        0.075,
        0.91,
        "Exradin A19   /   Model cross-section",
        color=navy,
        fontsize=17,
        weight="bold",
    )
    fig.text(
        0.075,
        0.843,
        "Research geometry in water   •   Rounded tip and stem are approximations",
        color=navy,
        fontsize=11,
    )
    labels = [
        ("C552 shell and rear assembly", navy),
        ("C552 collector", gold),
        ("Air cavity", gas),
        ("Water", water),
    ]
    fig.legend(
        handles=[Patch(facecolor=c, label=s) for s, c in labels],
        loc="lower center",
        bbox_to_anchor=(0.52, 0.001),
        ncol=4,
        frameon=False,
        labelcolor=navy,
    )
    fig.savefig(path, dpi=160)
    plt.close(fig)
