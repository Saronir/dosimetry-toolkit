"""Fixed-gantry synthetic MLC motion. Time and accumulated MU are separate axes."""

from __future__ import annotations

import csv
from dataclasses import dataclass

import numpy as np

from .model import default_model, validate
from .primary import viewer_files

PATTERNS = ("sweep", "bands", "picket")


@dataclass
class Delivery:
    time: np.ndarray  # knot times in s
    mu: np.ndarray  # cumulative MU
    tips: np.ndarray  # knot, leaf pair, signed left/right x in isocentre mm

    def check(self):
        n = len(self.time)
        if n < 2 or self.time.shape != (n,) or self.mu.shape != (n,) or self.tips.shape != (n, 40, 2):
            raise ValueError("Inconsistent synthetic trajectory dimensions")
        if not all(np.isfinite(v).all() for v in (self.time, self.mu, self.tips)):
            raise ValueError("Nonfinite trajectory")
        if self.time[0] != 0 or np.any(np.diff(self.time) <= 0):
            raise ValueError("Time must start at zero and increase")
        if self.mu[0] != 0 or self.mu[-1] <= 0 or np.any(np.diff(self.mu) < 0):
            raise ValueError("MU must start at zero, never decrease and end positive")
        if np.any(self.tips[:, :, 0] > self.tips[:, :, 1]) or np.max(abs(self.tips)) > 250:
            raise ValueError("Invalid leaf positions")
        return self


def trajectory(pattern):
    model = default_model()
    mid = np.asarray(model["leaf_edges_mm"][:-1]) + 2.5
    if pattern in ("sweep", "bands"):
        widths = (
            np.full(40, 10.0)
            if pattern == "sweep"
            else np.array([5.0, 10.0, 15.0, 20.0])[np.digitize(mid, [-25, 0, 25])]
        )
        times = [0, 12]
        mu = [0, 120]
        centers = [-60, 60]
    elif pattern == "picket":
        # Only the dwells contribute. Travel occupies four 1 s, zero-MU intervals.
        widths = np.full(40, 5.0)
        centers = np.repeat([-40.0, -20.0, 0.0, 20.0, 40.0], 2)
        mu = np.cumsum([0, 10, 0, 20, 0, 40, 0, 20, 0, 10])
        times = np.cumsum([0, 1, 1, 2, 1, 4, 1, 2, 1, 1])
    else:
        raise ValueError("Unknown motion pattern")
    tips = np.asarray(centers)[:, None, None] + widths[None, :, None] * np.array([-0.5, 0.5])
    return Delivery(np.asarray(times, float), np.asarray(mu, float), tips).check()


def field_model(tips):
    m = default_model()
    m["fields"]["open"]["tips_mm"] = np.asarray(tips).tolist()
    return validate(m)


def samples(d, steps):
    """Split moving intervals at equal MU fractions. Static holds need one score."""
    d.check()
    if type(steps) is not int or not 1 <= steps <= 240:
        raise ValueError("Choose 1 to 240 steps")
    for i, delta in enumerate(np.diff(d.mu)):
        if delta == 0:
            continue
        n = 1 if np.array_equal(d.tips[i], d.tips[i + 1]) else steps
        for j in range(n):
            f = (j + 0.5) / n
            yield dict(
                interval=i,
                fraction=f,
                time_s=float(d.time[i] + f * (d.time[i + 1] - d.time[i])),
                mu=float(d.mu[i] + f * delta),
                delta_mu=float(delta / n),
                weight=float(delta / (n * d.mu[-1])),
            )


def state(d, sample):
    i = sample["interval"]
    return d.tips[i] + sample["fraction"] * (d.tips[i + 1] - d.tips[i])


def exposure(d, x, y, points=None):
    """Direct MU at voxel centres, local frame, with exact piecewise linear motion.

    For each tip and point, measure the fraction of the interval with tip <= x.
    The difference of the two fractions is the open fraction for ordered banks.
    """
    d.check()
    x, y = np.asarray(x, float), np.asarray(y, float)
    rows = np.searchsorted(default_model()["leaf_edges_mm"], y, side="right") - 1
    valid = (y >= -50) & (y < 50)
    xx = x[None, :, None]
    result = np.zeros((len(y), len(x)))
    if points is None:
        for j, dm in enumerate(np.diff(d.mu)):
            if dm == 0:
                continue
            a = d.tips[j, rows[valid], :][:, None, :]
            b = d.tips[j + 1, rows[valid], :][:, None, :]
            span = abs(b - a)
            fraction = np.divide(xx - np.minimum(a, b), span, out=(xx >= a).astype(float), where=span > 0)
            fraction = np.clip(fraction, 0, 1)
            result[valid] += dm * (fraction[:, :, 0] - fraction[:, :, 1])
    else:
        for sample in points:
            # Treat interpolation roundoff as a tie at either leaf edge. The
            # [left, right) convention then counts a shared boundary once.
            # Static tips keep their exact coordinates. Only this preview uses
            # the tolerance, leaving the sampled state and EGSnrc decks intact.
            i = sample["interval"]
            travel = np.abs(d.tips[i + 1] - d.tips[i])
            tolerance = 4 * np.finfo(float).eps * travel
            tips = (state(d, sample) - tolerance)[rows[valid]]
            result[valid] += sample["delta_mu"] * ((x >= tips[:, 0:1]) & (x < tips[:, 1:2]))
    result[:, (x < -50) | (x >= 50)] = 0
    return result


def playback(d, out):
    """Dense snapshots for display. Use original knots for numerical work."""
    d.check()
    viewer_files(field_model(d.tips[0]), "open", out)
    path = out / "delivery.csv"
    header = path.read_text().splitlines()[0].split(",")
    with path.open("w", newline="") as fp:
        w = csv.writer(fp, lineterminator="\n")
        w.writerow(header)
        for i, dt in enumerate(np.diff(d.time)):
            n = int(np.ceil(25 * dt))
            for k in range(n):
                f = k / n
                tips = state(d, {"interval": i, "fraction": f})
                w.writerow(
                    [
                        d.time[i] + f * dt,
                        d.mu[i] + f * (d.mu[i + 1] - d.mu[i]),
                        0,
                        0,
                        0,
                        -50,
                        50,
                        -50,
                        50,
                        int(d.mu[i + 1] > d.mu[i]),
                        *tips.T.ravel(),
                    ]
                )
        w.writerow([d.time[-1], d.mu[-1], 0, 0, 0, -50, 50, -50, 50, 0, *d.tips[-1].T.ravel()])
