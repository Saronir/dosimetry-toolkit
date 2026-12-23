"""Static, focused lower-head approximation for the cylindrical IAEA source."""

import math
from dataclasses import dataclass

from ..head.deck import focused_collimators

# Research dimensions, measured from the target in mm. Apertures at SAD 1000.
LAYERS = {"y_jaw": [290, 350], "x_jaw": [370, 430], "mlc": [480, 549]}
EDGES = (*range(-110, -40, 5), *(i / 2 for i in range(-80, 80, 5)), *range(40, 111, 5))
ALLOY = "tungstenalloy_mallory2000"


def _numbers(values, size):
    if (
        not isinstance(values, (tuple, list))
        or len(values) != size
        or any(type(v) not in (int, float) or not math.isfinite(v) for v in values)
    ):
        raise ValueError(f"Expected {size} finite collimator coordinates in mm")
    return tuple(float(v) for v in values)


@dataclass(frozen=True)
class Field:
    jaws_mm: tuple = (-50, 50, -50, 50)
    tips_mm: tuple = ((-160, 160),) * 60

    def __post_init__(self):
        x1, x2, y1, y2 = _numbers(self.jaws_mm, 4)
        if not (-160 <= x1 < x2 <= 160 and -110 <= y1 < y2 <= 110):
            raise ValueError(
                "Ordered X1 X2 Y1 Y2 required within ±160 mm X and ±110 mm Y"
            )
        if not isinstance(self.tips_mm, (list, tuple)) or len(self.tips_mm) != 60:
            raise ValueError("Expected 60 rows of [left, right] MLC tip positions")
        tips = tuple(_numbers(row, 2) for row in self.tips_mm)
        if any(not -160 <= a <= b <= 160 for a, b in tips):
            raise ValueError("Use ordered MLC tips within ±160 mm")
        if not any(
            max(a, x1) < min(b, x2) and max(lo, y1) < min(hi, y2)
            for (a, b), lo, hi in zip(tips, EDGES, EDGES[1:])
        ):
            raise ValueError("The MLC and jaws have no common opening")
        object.__setattr__(self, "jaws_mm", (x1, x2, y1, y2))
        object.__setattr__(self, "tips_mm", tips)

    def geometry(self):
        return focused_collimators(
            layers=LAYERS,
            h=200,
            jaws=self.jaws_mm,
            tips=self.tips_mm,
            edges=EDGES,
            ax=(0, -1),
            ay=(1, 0),
            sad=1000,
            ssd=1100,
            metal="alloy",
            air="air",
        )
