"""Approximate Exradin A19. Local s in mm grows from the tip towards the stem."""

import itertools
import math
from dataclasses import dataclass

import numpy as np

from ..head.deck import block, geo, material, nums

OUTER = 3.55
WALL = 0.50
BORE = OUTER - WALL
WIRE = 0.50
LENGTH = 21.6
VOLUME = 620.0
CENTRE = 13.0
AIR_DENSITY = 1.20478997e-3  # g/cm3, air_dry_nearsealevel, check local file
# A rounded nose represented by straight segments. No zero radii in ConeStack.
U = np.array([0.0, 0.025, 0.10, 0.22, 0.40, 0.65, 1.0])
R = np.maximum(0.005, np.sqrt(U * (2 - U)))


@dataclass(frozen=True)
class Slice:
    start: float
    end: float
    top: tuple
    bottom: tuple
    media: tuple

    def integral(self, profile=None):
        """Air volume and first moment, optionally weighted by a linear spline."""
        if "air" not in self.media:
            return 0.0, 0.0
        j = self.media.index("air")
        knots = [self.start, self.end]
        if profile is not None:
            x, y = profile
            s = x + CENTRE
            if s[0] > self.start or s[-1] < self.end:
                raise ValueError("Profile must span the full collecting volume")
            knots = [self.start, *s[(s > self.start) & (s < self.end)], self.end]
        # Three-point Gaussian quadrature is exact here (polynomial degree <= 4).
        v = moment = 0.0
        for a, b in itertools.pairwise(knots):
            for node, weight in (
                (-math.sqrt(0.6), 5 / 9),
                (0.0, 8 / 9),
                (math.sqrt(0.6), 5 / 9),
            ):
                t = (a + b + node * (b - a)) / 2
                f = (t - self.start) / (self.end - self.start)

                def radius(i, f=f):
                    return self.top[i] * (1 - f) + self.bottom[i] * f if i >= 0 else 0.0

                area = math.pi * (radius(j) ** 2 - radius(j - 1) ** 2)
                dv = weight * (b - a) / 2 * area
                if profile is not None:
                    dv *= np.interp(t - CENTRE, x, y)
                v += dv
                moment += dv * t
        return v, moment


def _sections(nose):
    # Choose the rear plane from the exact frustum volume, subtracting the
    # entire collector. Split the nose at the end of the straight collector.
    z = WALL + U * nose
    r = BORE * R
    v = math.pi / 3 * np.sum(np.diff(z) * (r[:-1] ** 2 + r[:-1] * r[1:] + r[1:] ** 2))
    rear = z[-1] + (VOLUME + math.pi * WIRE**2 * LENGTH - v) / (math.pi * BORE**2)
    front = rear - LENGTH
    edges = sorted({0.0, *z, front, rear})
    layers = []
    for a, b in itertools.pairwise(edges):

        def radii(t, a=a):
            shell = OUTER * np.interp(t / z[-1], U, R)
            inner = (np.interp(t, z, r),) if a >= WALL else ()
            rod = (WIRE,) if a >= front else ()
            return rod + inner + (shell,)

        media = (
            ("c552",)
            if a < WALL
            else (("c552",) if a >= front else ()) + ("air", "c552")
        )
        layers.append(Slice(a, b, radii(a), radii(b), media))
    # The guard and rear assembly are lumped into solid C552. No cable.
    layers.append(Slice(rear, rear + 2.0, (OUTER,), (OUTER,), ("c552",)))
    layers.append(Slice(rear + 2.0, rear + 4.0, (OUTER,), (5.0,), ("c552",)))
    layers.append(Slice(rear + 4.0, rear + 24.0, (5.0,), (5.0,), ("c552",)))
    return layers


def sections():
    """Constrain the unknown nose length by the specified gas centroid."""
    lo, hi = 2.0, 7.0
    for _ in range(45):
        nose = (lo + hi) / 2
        layers = _sections(nose)
        moment = sum(layer.integral()[1] for layer in layers)
        if moment < CENTRE * VOLUME:
            lo = nose
        else:
            hi = nose
    if abs(moment / VOLUME - CENTRE) > 1e-8:
        raise ValueError("Cannot match nominal A19 centroid")
    return layers


def radial_factor(position_mm, relative_dose):
    """Estimate Prp from a high-resolution flattened beam profile along +x."""
    x, y = np.asarray(position_mm, float), np.asarray(relative_dose, float)
    if (
        x.ndim != 1
        or x.shape != y.shape
        or len(x) < 3
        or not np.all(np.isfinite([x, y]))
        or np.any(np.diff(x) <= 0)
        or np.any(y < 0)
    ):
        raise ValueError("Expected ordered finite profile samples")
    integral = sum(layer.integral((x, y))[0] for layer in sections())
    centre = np.interp(0.0, x, y)
    if centre <= 0 or integral <= 0:
        raise ValueError("Profile has no central dose")
    return float(centre * VOLUME / integral)


def insert(name, label, *, virtual=False, boundary_cm=None):
    """Render the physical stack or its all-water twin with the same scoring mask."""
    layers = sections()
    volumes = [layer.integral()[0] / 1000 for layer in layers]
    stride = max(len(layer.media) for layer in layers)
    regions = [
        i * stride + layer.media.index("air")
        for i, layer in enumerate(layers)
        if "air" in layer.media
    ]

    chamber = geo(
        name,
        "cones",
        "type = EGS_ConeStack",
        *([f"boundary tolerance = {boundary_cm}"] if boundary_cm else []),
        f"axis = {-CENTRE / 10} 0 0 1 0 0",
        *(
            block(
                "layer",
                f"thickness = {(l.end - l.start) / 10:.14g}",
                "top radii = " + nums(l.top, 0.1),
                "bottom radii = " + nums(l.bottom, 0.1),
                "media = " + " ".join(("water" if virtual else m) for m in l.media),
            )
            for l in layers
        ),
        f"set label = {label} " + " ".join(map(str, regions)),
    )

    return chamber, volumes, regions


def box(name, size, medium, z):
    return geo(
        name,
        "box",
        "box size = " + size,
        block("transformation", f"translation = 0 0 {z}"),
        material(medium),
    )


def envelope(name, base, insert):
    return geo(
        name,
        "genvelope",
        "base geometry = " + base,
        "inscribed geometries = " + insert,
    )


def chamber_media(*extra_media):
    media = block(
        "media definition",
        "ae = 0.521",
        "ap = 0.01",
        "ue = 50.511",
        "up = 50",
        block("water", "density correction file = water_liquid"),
        block("air", "density correction file = air_dry_nearsealevel"),
        block("c552", "density correction file = c-552air-equivalentplastic"),
        *extra_media,
    )
    return media


def photon_source(energy=2.0):
    beam = block(
        "source",
        "name = test",
        "library = egs_collimated_source",
        "charge = 0",
        "distance = 100",
        block("source shape", "type = point", "position = 0 0 -110"),
        block(
            "target shape",
            "library = egs_rectangle",
            "rectangle = -5 -5 5 5",
            block("transformation", "translation = 0 0 -10"),
        ),
        block("spectrum", "type = monoenergetic", f"energy = {energy:.12g}"),
    )
    return block("source definition", beam, "simulation source = test")


def transport():
    return block(
        "MC transport parameter",
        "Global ECUT = 0.521",
        "Global PCUT = 0.01",
        "Boundary crossing algorithm = EXACT",
    )


def chamber_deck():
    """Stand-alone egs_chamber geometry test, 2 MeV photons, 100 cm SSD."""
    chamber, volumes, regions = insert("a19", "a19_air")
    mass = sum(volumes) * AIR_DENSITY
    geometry = block(
        "geometry definition",
        chamber,
        box("tank", "30 30 30", "water", 5),
        envelope("immersed", "tank", "a19"),
        box("world", "40 40 140", "air", -45),
        envelope("experiment", "world", "immersed"),
        "simulation geometry = experiment",
    )
    scoring = block(
        "scoring options",
        block(
            "calculation geometry",
            "geometry name = experiment",
            "cavity regions = a19_air",
            "cavity geometry = a19",
            "enhance regions = a19_air",
            "enhancement = -1",
            f"cavity mass = {mass:.14g}",
        ),
    )
    deck = "\n\n".join(
        [
            "# RESEARCH | A19 approximation | synthetic 2 MeV | cavity dose only",
            block("run control", "ncase = 1000000", "nbatch = 10"),
            block("rng definition", "type = ranmar", "initial seeds = 33 97"),
            # Read explicit unit factors to avoid missing-option warnings in egs_chamber.
            block("variance reduction", "cs enhancement = 1"),
            geometry,
            chamber_media(),
            photon_source(),
            transport(),
            scoring,
            block(
                "view control",
                "xmin = -2",
                "xmax = 4",
                "ymin = -1",
                "ymax = 1",
                "zmin = -1",
                "zmax = 1",
                "set color = water 90 170 215 20",
                "set color = air 255 205 95 120",
                "set color = c552 80 110 125 200",
            ),
        ]
    )
    return deck + "\n", {
        "active_cm3": sum(volumes),
        "centroid_from_tip_mm": CENTRE,
        "local_air_regions": regions,
        "air_density_g_cm3": AIR_DENSITY,
        "cavity_mass_g": mass,
        "air_volumes_cm3": [v for v in volumes if v],
        "axis": "tip to stem along +x",
        "limitations": "Approximate nose and solid guard/stem. Synthetic source. Score is dose to air.",
    }
