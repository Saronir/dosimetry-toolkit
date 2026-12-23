"""Synthetic arc coordinate conventions. The dose-file Z axis increases downwards."""

from __future__ import annotations
import math
import numpy as np


def rotation(gantry_deg, collimator_deg=0.0):
    """Local beam to the common EGSnrc room. Source starts at (0, 0, -SAD).

    At G=90 the source is on +X. The viewer uses positive Z up, so
    R_room = diag(1,1,-1) @ R_viewer @ diag(1,1,-1).
    """
    g, c = map(math.radians, (gantry_deg, collimator_deg))
    a, b = math.cos(g), math.sin(g)
    u, v = math.cos(c), math.sin(c)
    m = np.array([[a * u, -a * v, -b], [v, u, 0.0], [b * u, -b * v, a]])
    m[abs(m) < 1.0e-14] = 0.0
    if not np.allclose(m.T @ m, np.eye(3), atol=1e-12, rtol=0) or np.linalg.det(m) < 0:
        raise ValueError("Invalid rotation")
    return m
