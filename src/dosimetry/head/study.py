"""Experimental design for independent statistical and temporal sampling tests."""

from __future__ import annotations

from dataclasses import asdict, dataclass

from .motion import PATTERNS

DEFAULT_STEPS = (12, 24, 25, 48)
BASELINE = 24


@dataclass(frozen=True)
class Case:
    pattern: str
    states: int
    budget: int
    repeat: int
    seed: int

    @property
    def tag(self):
        return f"{self.pattern}-s{self.states:03}-n{self.budget}-r{self.repeat:02}"

    @property
    def histories(self):
        return self.budget // self.states

    @property
    def steps(self):
        # The picket fence has exactly five irradiating dwells at every resolution.
        return BASELINE if self.pattern == "picket" else self.states


@dataclass(frozen=True)
class Design:
    pattern: str = "bands"
    budget: int = 1200000
    repeats: int = 3
    steps: tuple[int, ...] = DEFAULT_STEPS
    seed: int = 6101

    def patterns(self):
        if self.pattern == "all":
            return PATTERNS
        if self.pattern not in PATTERNS:
            raise ValueError("Unknown pattern")
        return (self.pattern,)

    def cases(self):
        if type(self.repeats) is not int or not 2 <= self.repeats <= 32:
            raise ValueError("Use 2 to 32 independent repeats")
        if type(self.seed) is not int or not 1 <= self.seed <= 31327:
            raise ValueError("First RANMAR seed must be in 1..31327")
        if type(self.budget) is not int or self.budget <= 0 or self.budget % 4:
            raise ValueError("Choose a positive history budget divisible by four")
        if (
            len(self.steps) < 2
            or any(type(s) is not int or not 1 <= s <= 240 for s in self.steps)
            or BASELINE not in self.steps
            or tuple(sorted(set(self.steps))) != self.steps
        ):
            raise ValueError(
                "Use distinct increasing steps in 1..240, including 24 and another resolution"
            )
        result = []
        for pattern in self.patterns():
            base = 5 if pattern == "picket" else BASELINE
            levels = [(base, self.budget // 4), (base, self.budget), (base, 4 * self.budget)]
            if pattern != "picket":
                levels.extend((n, self.budget) for n in self.steps if n != base)
            for i, (n, total) in enumerate(levels):
                if total % (n * 10) or not 10 <= total // n <= 2_000_000_000:
                    raise ValueError(
                        f"{total:,} histories cannot be split into {n} equal states with 10 to 2 billion histories each in multiples of 10. Change --budget or --steps."
                    )
                for r in range(self.repeats):
                    # Pattern-specific second seeds are disjoint in motion_mc.schedule.
                    first = self.seed + i * self.repeats + r
                    if first > 31327:
                        raise ValueError("First RANMAR seed would exceed 31327. Lower --seed.")
                    result.append(Case(pattern, n, total, r + 1, first))
        return result

    def manifest(self):
        cases = self.cases()
        return dict(
            schema="dosimetry.mlc_study.v1",
            clinical_use=False,
            design={**asdict(self), "steps": list(self.steps)},
            cases=[dict(**asdict(c), folder=c.tag, histories_per_state=c.histories) for c in cases],
            scores=sum(c.states for c in cases),
            histories=sum(c.budget for c in cases),
        )

    @classmethod
    def from_manifest(cls, record):
        settings = dict(record["design"])
        settings["steps"] = tuple(settings["steps"])
        design = cls(**settings)
        if design.manifest() != record:
            raise ValueError("Study manifest and derived simulations differ")
        return design
