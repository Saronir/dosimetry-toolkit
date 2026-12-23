"""Generate stand-alone egs_app input. EGSnrc coordinates are in cm, the phantom is fixed in the room."""

from __future__ import annotations

import math
import re
from textwrap import indent

from .model import grid_mm, validate
from .room import rotation

AIR = "AIR700ICRU"
WATER = "H2O700ICRU"
W = "W700ICRU"


def nums(values, scale=1.0):
    return " ".join(f"{float(v) * scale:.14g}" for v in values)


def block(tag, *rows):
    return f":start {tag}:\n" + indent("\n".join(rows), "    ") + f"\n:stop {tag}:"


def geo(name, lib, *rows):
    return block("geometry", f"name = {name}", f"library = egs_{lib}", *rows)


def material(media, *regions):
    return block("media input", "media = " + media, *(f"set medium = {row}" for row in regions))


def xyz(name, x, y, z, medium):
    return geo(
        name,
        "ndgeometry",
        "type = EGS_XYZGeometry",
        *(f"{axis}-planes = {nums(edges, 0.1)}" for axis, edges in zip("xyz", [x, y, z])),
        material(medium),
    )


def planes(name, axis, positions, sad, ssd):
    # In the downstream half-space local IPlanes coordinates are
    # (distance from focus, -axis.y*x + axis.x*y). Wedges turn about the source.
    angles = [math.degrees(math.atan2(p, sad)) for p in positions]
    return geo(
        name, "iplanes", "axis = " + nums([0, 0, -ssd / 10, *axis, 0]), "angles = " + nums(angles)
    )


def _placement(gantry, collimator=0):
    matrix = rotation(gantry, collimator)
    if (matrix == ((1, 0, 0), (0, 1, 0), (0, 0, 1))).all():
        return None
    # EGS_RotationMatrix uses Rx(alpha) Ry(beta) Rz(gamma) with passive
    # signs. Native radians avoid rounding a nine-entry matrix in the deck.
    beta = math.radians(math.remainder(gantry, 360))
    gamma = -math.radians(math.remainder(collimator, 360))
    return block("transformation", f"rotation = 0 {beta:.17g} {gamma:.17g}")


def focused_collimators(*, layers, h, jaws, tips, edges, ax, ay, sad, ssd, metal=W, air=AIR):
    """Finite focused jaw and MLC slabs. Distances in mm, ssd is focus to local origin."""
    g = []

    def slab(component, dimensions, openings):
        limits = [d - ssd for d in layers[component]]
        g.append(xyz(component + "_body", [-h, h], [-h, h], limits, metal))
        g.append(
            geo(
                component,
                "ndgeometry",
                f"dimensions = {component}_body {dimensions}",
                "hownear method = 1",
                material(f"{metal} {air}", *openings),
            )
        )

    for jaw, axis, limits in [("y_jaw", ay, jaws[2:]), ("x_jaw", ax, jaws[:2])]:
        g.append(planes(jaw + "_opening", axis, limits, sad, ssd))
        slab(jaw, jaw + "_opening", ["0 1"])

    # Partition the whole MLC by unique focused tip planes. A region
    # is air only between the two tips of its own row, tungsten elsewhere.
    cuts = sorted({t for pair in tips if pair[0] < pair[1] for t in pair})
    if cuts:
        g.append(planes("tips", ax, cuts, sad, ssd))
        g.append(planes("rows", ay, edges, sad, ssd))
        openings = []
        for i, (left, right) in enumerate(tips):
            if left < right:
                # Each IPlanes has 2N sectors, with the forward intervals first.
                start = i * 2 * len(cuts)
                first, last = start + cuts.index(left), start + cuts.index(right) - 1
                openings.append(f"{first} {last} 1")
        slab("mlc", "tips rows", openings)
    else:
        g.append(xyz("mlc", [-h, h], [-h, h], [v - ssd for v in layers["mlc"]], metal))
    return g


def geometry(m, name, *, gantry=None, phantom=None):
    f, p = m["fields"][name], m["primary"]
    sad, ssd = m["sad_mm"], m["water"]["ssd_mm"]
    angle = math.radians(f["collimator_deg"]) if gantry is None else 0.0
    c, s = math.cos(angle), math.sin(angle)
    ax, ay = (s, -c), (c, s)
    x, y, z = grid_mm(m, centered=gantry is not None)
    h = m["block_half_width_mm"]
    world = (
        max(
            h,
            p["outer_radius_mm"],
            x[-1],
            m["source"]["target_half_width_mm"] * ssd / sad
            + m["source"]["radius_mm"] * abs(1 - ssd / sad),
        )
        + 20
    )
    zlim = [-ssd - 20, z[-1] + 20]
    if gantry is not None:
        # The source and every material body must remain inside the air envelope.
        if ssd != sad or math.hypot(x[-1], max(abs(z))) >= sad - m["mlc_z_mm"][1]:
            raise ValueError("Arc requires a centred phantom clear of the rotating head")
        world = sad + max(h * 2, p["outer_radius_mm"])
        zlim = [-world, world]
    if phantom is not None and gantry is None:
        raise ValueError("Voxel phantoms require the centred room geometry")
    voxel = geo(
        "phantom",
        "ndgeometry",
        "type = EGS_XYZGeometry",
        "egsphant file = ../phantom.egsphant",
        "use egsphant densities = yes",
    )
    g = [
        xyz("air_world", [-world, world], [-world, world], zlim, AIR),
        xyz("water", x, y, z, WATER) if phantom is None else voxel,
    ]
    front, back = p["z_mm"]
    cone = p["projected_radius_mm"] / sad
    outer = p["outer_radius_mm"]
    layer = block(
        "layer",
        f"thickness = {(back - front) / 10:.12g}",
        "top radii = " + nums([front * cone, outer], 0.1),
        "bottom radii = " + nums([back * cone, outer], 0.1),
        f"media = {AIR} {W}",
    )
    g.append(
        geo(
            "primary",
            "cones",
            "type = EGS_ConeStack",
            f"axis = 0 0 {(front - ssd) / 10:.12g} 0 0 1",
            layer,
        )
    )

    g.extend(focused_collimators(
        layers={k: m[k + "_z_mm"] for k in ("y_jaw", "x_jaw", "mlc")},
        h=h, jaws=f["jaws_mm"], tips=f["tips_mm"], edges=m["leaf_edges_mm"],
        ax=ax, ay=ay, sad=sad, ssd=ssd,
    ))
    placed = ["water" if phantom is None else "phantom"]
    for part in ("primary", "y_jaw", "x_jaw", "mlc"):
        c = 0 if part == "primary" else f["collimator_deg"]
        move = _placement(gantry, c) if gantry is not None else None
        if move is not None:
            g.append(geo("room_" + part, "gtransformed", "my geometry = " + part, move))
            part = "room_" + part
        placed.append(part)
    g.append(
        geo(
            "linac",
            "genvelope",
            "base geometry = air_world",
            "inscribed geometries = " + " ".join(placed),
        )
    )
    return block("geometry definition", *g, "simulation geometry = linac")


def source(m, *, gantry=None):
    s = m["source"]
    sad, ssd = m["sad_mm"] / 10, m["water"]["ssd_mm"] / 10
    width = s["target_half_width_mm"] / 10
    radius = s["radius_mm"] / 10

    def move(z):
        return block("transformation", f"translation = 0 0 {z:.14g}")

    if radius:
        spot = block("source shape", "library = egs_circle", f"radius = {radius:.14g}", move(-ssd))
    else:
        spot = block("source shape", "type = point", f"position = 0 0 {-ssd:.14g}")
    target = block(
        "target shape",
        "library = egs_rectangle",
        "rectangle = " + nums([-width, -width, width, width]),
        move(sad - ssd),
    )
    spectrum = block(
        "spectrum",
        "type = tabulated spectrum",
        "spectrum mode = 0",
        "energies = " + nums(s["energy_edges_MeV"]),
        "probabilities = " + nums(s["bin_probabilities"]),
    )
    beam = block(
        "source",
        "name = photons",
        "library = egs_collimated_source",
        "charge = 0",
        f"distance = {sad:.14g}",
        spot,
        target,
        spectrum,
    )
    placement = _placement(gantry) if gantry is not None else None
    if placement is not None:
        placed = block(
            "source",
            "name = rotating_source",
            "library = egs_transformed_source",
            "source name = photons",
            placement,
        )
        return block("source definition", beam, placed, "simulation source = rotating_source")
    return block("source definition", beam, "simulation source = photons")


def render(m, name, histories, seeds, scorer=None, *, gantry=None, phantom=None):
    validate(m)
    if name not in m["fields"]:
        raise ValueError("Unknown test field")
    if type(histories) is not int or not 10 <= histories <= 2_000_000_000 or histories % 10:
        raise ValueError("Histories must be a multiple of 10 between 10 and 2 billion")
    if (
        len(seeds) != 2
        or any(type(i) is not int for i in seeds)
        or not 1 <= seeds[0] <= 31327
        or not 1 <= seeds[1] <= 30080
    ):
        raise ValueError("Invalid RANMAR seeds")
    scorer = scorer or ("synthetic_" + name)
    if not re.fullmatch(r"[a-z][a-z0-9_]{0,40}", scorer):
        raise ValueError("Invalid scorer name")
    medium_name = "water" if phantom is None else "phantom"
    binding = "" if phantom is None else "\n# CT phantom SHA256 " + phantom["egsphant_sha256"]
    detector = block(
        "ausgab object",
        f"name = {scorer}",
        "library = egs_dose_scoring",
        "region dose = no",
        "medium dose = no",
        block("output dose file", f"geometry name = {medium_name}", "file type = 3ddose"),
    )
    return (
        "\n\n".join(
            [
                f"# SYNTHETIC {name} | software tests only | egs_app -p 700icru | cm, MeV{binding}",
                block("run control", f"ncase = {histories}", "nbatch = 10"),
                block("rng definition", "type = ranmar", f"initial seeds = {seeds[0]} {seeds[1]}"),
                geometry(m, name, gantry=gantry, phantom=phantom),
                source(m, gantry=gantry),
                block("ausgab object definition", detector),
                block(
                    "MC transport parameter",
                    "Global ECUT = 0.700",
                    "Global PCUT = 0.010",
                    "Rayleigh scattering = Off",
                    "Electron-step algorithm = EGSnrc",
                    "Boundary crossing algorithm = EXACT",
                ),
                block(
                    "view control",
                    f"set color = {AIR} 175 215 235 10",
                    f"set color = {W} 190 145 65 255",
                    *(
                        [f"set color = {WATER} 20 155 205 75"]
                        if phantom is None or WATER in phantom["media"]
                        else []
                    ),
                ),
            ]
        )
        + "\n"
    )
