"""A synthetic, time-parametrised arc. All positions are signed isocentre mm."""

from __future__ import annotations

import csv
import math
from dataclasses import asdict, dataclass
from fractions import Fraction
from itertools import accumulate

import numpy as np

from .deck import render
from .model import default_model
from .primary import viewer_files

# 12 two-second control intervals. Motion continues during the beam hold.
DELTA_MU = (12, 14, 21, 24, 0, 16, 21, 23, 15, 18, 22, 14)
KNOTS = tuple(accumulate(DELTA_MU, initial=0))
TOTAL = KNOTS[-1]
SECONDS = 24
N = 41
PITCH = 5
SCHEMA = "dosimetry.synthetic_arc.v1"


@dataclass(frozen=True)
class Spec:
    steps: int = 48
    histories: int = 400000
    seed: int = 7101
    start: float = 300.0
    sweep: float = 240.0
    collimator: float = 15.0
    amplitude: float = 30.0
    field: str = "dynamic"

    def __post_init__(self):
        if type(self.steps) is not int or not 12 <= self.steps <= 240 or self.steps % 12:
            raise ValueError("Steps must be a multiple of 12 in [12, 240]")
        if type(self.seed) is not int or not 1 <= self.seed <= 31327:
            raise ValueError("Seed must be an integer in [1, 31327]")
        if (
            type(self.histories) is not int
            or not 10 <= self.histories <= 2_000_000_000
            or self.histories % 10
        ):
            raise ValueError(
                "Histories per active step must be a multiple of 10 in [10, 2 billion]"
            )
        angles = (self.start, self.sweep, self.collimator, self.amplitude)
        if (
            any(type(a) not in (float, int) or not -360 <= a <= 360 for a in angles)
            or abs(self.collimator) + abs(self.amplitude) > 360
        ):
            raise ValueError("Angles and collimator excursion must stay within +/-360 degrees")
        if self.field not in ("dynamic", "open", "offset"):
            raise ValueError("Unknown field")


def mu(f):
    s = 12 * f
    i = min(11, int(s))
    return float(KNOTS[i] + DELTA_MU[i] * (s - i))


def pose(spec, f):
    """Continuous unwrapped gantry. Shift a skewed aperture across the leaf rows."""
    t = float(f)
    phase = math.tau * t
    g = spec.start + spec.sweep * t
    c = spec.collimator + spec.amplitude * math.sin(phase)
    if spec.field != "dynamic":
        field = default_model()["fields"][spec.field]
        return g, c, field["jaws_mm"], field["tips_mm"]
    dx, dy = 12 * math.sin(phase * 2 + 0.3), 7 * math.cos(phase * 2)
    rx, ry = 27 + 6 * math.cos(phase * 3), 35 + 5 * math.sin(phase * 2)
    tips = []
    for row in range(40):
        y = -97.5 + 5 * row - dy
        mid = dx + 0.21 * y + 3.5 * math.sin(y / 10 + phase * 3)
        half = rx * math.sqrt(max(0, 1 - (y / ry) ** 2)) * (1 + 0.16 * math.sin(phase * 2 + y / 7))
        tips.append([round(mid - half, 2), round(mid + half, 2)])
    return g, c, [-50, 50, -45, 45], tips


def model(spec, f):
    g, c, jaws, tips = pose(spec, f)
    m = default_model()
    m["water"].update(nxy=N, nz=N, pitch_mm=PITCH, dz_mm=PITCH)
    m["fields"]["open"] = dict(collimator_deg=c, jaws_mm=jaws, tips_mm=tips)
    return g, m


def schedule(spec):
    """Transport midpoints. Omit zero-MU intervals without renumbering the seeds."""
    jobs = []
    for i in range(spec.steps):
        lo, hi = Fraction(i, spec.steps), Fraction(i + 1, spec.steps)
        a, b = mu(lo), mu(hi)
        if a == b:
            continue
        g, c, _, _ = pose(spec, (lo + hi) / 2)
        jobs.append(
            dict(
                step=i,
                gantry_deg=g,
                collimator_deg=round(c, 10),
                t0=float(SECONDS * lo),
                t1=float(SECONDS * hi),
                mu0=a,
                mu1=b,
                weight=(b - a) / TOTAL,
                ranmar=[spec.seed, 17000 + i],
            )
        )
    return jobs


def job_input(spec, job, phantom=None):
    g, m = model(spec, Fraction(2 * job["step"] + 1, 2 * spec.steps))
    return m, render(m, "open", spec.histories, job["ranmar"], gantry=g, phantom=phantom)


def frames(spec):
    # Include every boundary and transport midpoint even off the 25 Hz clock.
    grid = {Fraction(i, 600) for i in range(601)}
    grid.update(Fraction(i, 2 * spec.steps) for i in range(2 * spec.steps + 1))
    return sorted(grid)


def playback(folder, spec):
    viewer_files(model(spec, 0)[1], "open", folder)
    path = folder / "delivery.csv"
    header = path.read_text().splitlines()[0]
    points = frames(spec)
    with path.open("w", newline="") as out:
        out.write(header + "\n")
        writer = csv.writer(out, lineterminator="\n")
        for i, f in enumerate(points):
            g, c, jaws, tips = pose(spec, f)
            on = i + 1 < len(points) and mu(points[i + 1]) > mu(f)
            writer.writerow(
                [
                    float(SECONDS * f),
                    mu(f),
                    g,
                    round(c, 10),
                    0,
                    *jaws,
                    int(on),
                    *np.asarray(tips).T.ravel(),
                ]
            )
    return len(points)


def description(spec, mode, phantom=None):
    result = dict(
        schema=SCHEMA,
        clinical_use=False,
        mode=mode,
        spec=asdict(spec),
        jobs=schedule(spec),
        duration_s=SECONDS,
        total_mu=TOTAL,
        frame_count=len(frames(spec)),
        water=dict(n=N, pitch_mm=PITCH, axes="ZYX", positive_z="down", centre_mm=[0, 0, 0]),
    )
    if phantom is not None:
        from .ct import CT_ARC

        result.update(schema=CT_ARC, grid=result.pop("water"), phantom=phantom)
    return result
