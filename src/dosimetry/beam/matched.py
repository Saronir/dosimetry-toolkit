"""One native egs_chamber job for three dose scores from the same histories."""

import math
from dataclasses import dataclass

from ..head.deck import block, geo, material
from .a19 import (
    AIR_DENSITY,
    VOLUME,
    box,
    chamber_media,
    envelope,
    insert,
    photon_source,
    transport,
)
from .collimation import ALLOY
from .truebeam import BATCH, Beam, source

NAMES = ("water_ref", "water_mask", "a19_gas")
PAIRS = ((0, 1), (1, 2), (0, 2))
RATIOS = ("ref_over_mask", "mask_over_gas", "ref_over_gas")
# World, phantom, XCSE box, replay box, then either one cube or 12 x 3 ConeStack slots.
REGION_COUNTS = (4, 5, 40, 40)


@dataclass(frozen=True)
class Study:
    histories: int = 250_000  # per independent job
    repeats: int = 4
    seed: int = 6011
    xcse: int = 64
    cube_mm: float = 4.0
    energy_mev: float | None = 2.0
    beam: Beam | None = None

    def __post_init__(self):
        for key, low, high in (
            ("histories", 1000, 2_000_000_000),
            ("repeats", 1, 256),
            ("seed", 1, 31327),
            ("xcse", 1, 512),
        ):
            value = getattr(self, key)
            if type(value) is not int or not low <= value <= high:
                raise ValueError(f"{key} must be an integer from {low} to {high}")
        if self.histories % 10 or self.seed + self.repeats - 1 > 31327:
            raise ValueError(
                "Use a multiple of ten histories and RANMAR first seeds <= 31327"
            )
        limits = [("cube_mm", 1, 6)]
        if self.beam is None:
            limits.append(("energy_mev", 0.1, 20))
        else:
            if not isinstance(self.beam, Beam) or self.energy_mev is not None:
                raise ValueError("TrueBeam is incompatible with a fixed photon energy")
            if self.histories % BATCH:
                raise ValueError(f"Use a multiple of {BATCH} input records per job")
            if self.beam.offset + self.histories * self.repeats > self.beam.records:
                raise ValueError(
                    "Not enough unused input records. Reduce records or repeats. Recycling is disabled."
                )
        for key, low, high in limits:
            v = getattr(self, key)
            if (
                type(v) not in (float, int)
                or not math.isfinite(v)
                or not low <= v <= high
            ):
                raise ValueError(f"{key} must be between {low} and {high}")

    @property
    def samples(self):
        return self.histories // BATCH if self.beam else self.histories

    def interval(self, index):
        start = self.beam.offset + index * self.histories
        return start, start + self.histories

    def seeds(self, index):
        if not 0 <= index < self.repeats:
            raise ValueError("Unknown repeat")
        return self.seed + index, 9373

    def masses(self):
        # g. The PEGSless water_liquid definition has density 1 g/cm³.
        return ((self.cube_mm / 10) ** 3, VOLUME / 1000, VOLUME / 1000 * AIR_DENSITY)


def _water_box(name, size, x=0):
    return geo(
        name,
        "box",
        "box size = " + size,
        block("transformation", f"translation = {x} 0 0"),
        material("water"),
        f"set label = {name}_region 0",
    )


def _geometry(study):
    # The native IAEA reader supplies single-precision direction cosines.
    # Allow 100 nm of surface roundoff for both copies of the cone stack.
    tol = 1e-5 if study.beam else None
    real, volumes, regions = insert("chamber", "gas_mask", boundary_cm=tol)
    virtual, _, _ = insert("virtual", "virtual_mask", virtual=True, boundary_cm=tol)
    if not math.isclose(sum(volumes), VOLUME / 1000) or len(regions) != 8:
        raise ValueError("Unexpected active volume or regions")
    # In cm. The stack fits x in [-1.30, 3.50], |y|,|z| <= 0.5.
    # Separate IPSS and CS surfaces avoid scoring on a material boundary.
    parts = [
        box("world", "80 80 140" if study.beam else "40 40 140", "air", -45),
        box("tank", "30 30 30", "water", 5),
        _water_box("enhanced", "7.4 3.6 3.6", 1.1),
        _water_box("capture", "5.6 1.8 1.8", 1.1),
        _water_box("replay", "5.2 1.3 1.3", 1.1),
        _water_box("cube", f"{study.cube_mm / 10:.14g}"),
        virtual,
        real,
    ]
    if study.beam:
        parts.extend(study.beam.field.geometry())
    for name, child in zip(("ipss", *NAMES), ("capture", "cube", "virtual", "chamber")):
        if name != "ipss":
            parts.append(envelope("inside_" + name, "replay", child))
            child = "inside_" + name
        parts += [
            envelope("shell_" + name, "enhanced", child),
            envelope("bath_" + name, "tank", "shell_" + name),
            envelope(
                name,
                "world",
                "bath_" + name + (" y_jaw x_jaw mlc" if study.beam else ""),
            ),
        ]
    return block("geometry definition", *parts, "simulation geometry = ipss")


def render(study, index=0):
    """IPSS captures tracks once. water_ref owns the RNG replay for all three."""
    s1, s2 = study.seeds(index)
    scoring = []
    for name, label, mass in zip(
        ("ipss", *NAMES),
        ("capture_region", "cube_region", "virtual_mask", "gas_mask"),
        (1.0, *study.masses()),
    ):
        options = []
        if name == NAMES[0]:
            # egs_chamber reads subgeom regions in global numbering.
            options = ["subgeometries = " + " ".join(NAMES), "subgeom regions = 3"]
        # The bath is the first child. Bound XCSE before the jaw and leaf
        # regions. A negative single factor repeats over the inclusive range.
        stop = REGION_COUNTS[len(scoring)] - 1
        scoring.append(
            block(
                "calculation geometry",
                "geometry name = " + name,
                "cavity regions = " + label,
                f"cavity mass = {mass:.14g}",
                "cavity geometry = " + ("capture" if name == "ipss" else "replay"),
                "enhance regions = " + " ".join(map(str, range(2, stop + 1)))
                if study.beam
                else "enhance regions = -2",
                f"enhancement = -{study.xcse}"
                if study.beam
                else f"enhancement = {study.xcse}",
                *options,
            )
        )
    for (i, j), key in zip(PAIRS, RATIOS):
        scoring.append(f"correlated geometries = {NAMES[i]} {NAMES[j]} {key}")
    variance = ["TmpPhsp = 1", "cs enhancement = 1"]
    if study.xcse > 1:
        variance.append(
            block(
                "range rejection",
                f"rejection = {study.xcse}",
                "Esave = 0.521",
                "cavity geometry = capture",
                "rejection range medium = water",
            )
        )
    if study.beam:
        start, stop = study.interval(index)
        title = (
            f"# Matched A19 | IAEA 6X part {study.beam.part} | records [{start},{stop}) | "
            f"research only\n# SHA256 {study.beam.sha256}"
        )
        media = chamber_media(block("alloy", f"density correction file = {ALLOY}"))
        beam_source = source()
    else:
        title = "# Matched A19 | synthetic photons | 100 cm SSD | 10 cm depth | research only"
        media = chamber_media()
        beam_source = photon_source(study.energy_mev)
    return (
        "\n\n".join(
            [
                title,
                block("run control", f"ncase = {study.histories}", "nbatch = 10"),
                block("rng definition", "type = ranmar", f"initial seeds = {s1} {s2}"),
                block("variance reduction", *variance),
                _geometry(study),
                media,
                beam_source,
                transport(),
                block("scoring options", "silent = 0", *scoring),
            ]
        )
        + "\n"
    )
