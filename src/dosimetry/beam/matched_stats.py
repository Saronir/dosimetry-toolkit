"""Accumulate EGS_ScoringArray history moments and the three egs_chamber cross sums."""

import math
import re
from dataclasses import dataclass

import numpy as np

from .matched import NAMES, PAIRS, RATIOS, REGION_COUNTS
from .truebeam import BATCH

# Use the conversion in EGS_ChamberApplication::outputResults, not a different
# precision than the engine. The collimated source reports fluence N/(100 cm)^2.
NORM = 1.602e-10 * 100**2
NUM = r"[0-9.eE+\-]+"


@dataclass(frozen=True)
class Moments:
    n: int
    sums: np.ndarray
    products: np.ndarray

    def __add__(self, other):
        return Moments(
            self.n + other.n, self.sums + other.sums, self.products + other.products
        )


def read_state(text, n):
    """Read ONLY the final native scoring block for this specific four-geometry deck."""
    lines = text.strip().splitlines()[-7:]
    if len(lines) != 7 or lines[0].split() != ["4", str(n % 65536)]:
        raise ValueError("Expected four-geometry egs_chamber scoring state")
    # egsStoreI64 writes high and low base-10^9 words per integer.
    if list(map(int, lines[1].split())) != [*divmod(n, 10**9), *divmod(n >> 16, 10**9)]:
        raise ValueError("Incomplete or wrong history count in model.egsdat")
    rows = np.array([row.split() for row in lines[2:6]], float)
    pairs = np.array(lines[6].split(), float)
    if (
        rows.shape != (4, 3)
        or pairs.shape != (3,)
        or not np.isfinite(rows).all()
        or not np.isfinite(pairs).all()
        or np.any(rows < 0)
        or np.any(pairs < 0)
        or np.any(rows[:, 0] % 1)
        or np.any(rows[:, 0] > n % 65536)
        or np.any(rows[0, 1:])
    ):
        raise ValueError("Invalid history tallies or nonzero IPSS score")
    products = np.diag(rows[1:, 2])
    for (i, j), v in zip(PAIRS, pairs):
        products[i, j] = products[j, i] = v
    return Moments(n, rows[1:, 1], products), rows[1:, 0] == n % 65536


def evaluate(moments, masses, *, records=False):
    """Covariance of the mean, not the covariance of individual steps or hits."""
    n, s, b = moments.n, moments.sums, moments.products
    if n < 2 or np.any(s <= 0) or np.any(np.diag(b) <= 0):
        raise ValueError("Missing dose. Increase histories for the entire study.")
    # C_ij / (D_i D_j) is dimensionless. Scale factors cancel in this form.
    relative = (n * b / np.outer(s, s) - 1) / (n - 1)
    diag = np.diag(relative)
    if np.any(diag <= 0) or np.any(diag > 1.00003):
        raise ValueError("Invalid score variance")
    rho = relative / np.sqrt(np.outer(diag, diag))
    if not np.isfinite(rho).all() or np.linalg.eigvalsh(rho)[0] < -3e-5:
        raise ValueError("Inconsistent history cross products")
    # For IAEA, native fluence counts records and n counts BATCH-record blocks.
    norm = 1.602e-10 / BATCH if records else NORM
    dose = norm * s / n / np.asarray(masses)
    cov = relative * np.outer(dose, dose)
    # Rows encode d log(D_i / D_j) / d log(D). Propagate all ratios jointly.
    contrasts = np.array([[1.0, -1.0, 0.0], [0.0, 1.0, -1.0], [1.0, 0.0, -1.0]])
    ratios = np.array([dose[i] / dose[j] for i, j in PAIRS])
    rcov = (contrasts @ relative @ contrasts.T) * np.outer(ratios, ratios)
    if np.any(np.diag(rcov) <= 0) or not np.isfinite(rcov).all():
        raise ValueError("Unresolved ratio variance. Inspect the scoring data.")
    # The product of the first two factors must reproduce the direct ratio,
    # including the covariance of the two factors with a shared water score.
    jac = ratios[1::-1]
    variance = jac @ rcov[:2, :2] @ jac
    if not np.isclose(variance, rcov[2, 2], rtol=1e-9, atol=0):
        raise ValueError("Ratio covariance closure failed")
    scores = {
        key: {
            "dose": dose[i],
            "u": math.sqrt(cov[i, i]),
            "u_pct": 100 * math.sqrt(diag[i]),
        }
        for i, key in enumerate(NAMES)
    }
    factors = {}
    for k, ((i, j), key) in enumerate(zip(PAIRS, RATIOS)):
        u = math.sqrt(rcov[k, k])
        factors[key] = {
            "ratio": ratios[k],
            "u": u,
            "u_pct": 100 * u / ratios[k],
            "u_if_covariance_ignored": ratios[k] * math.sqrt(diag[i] + diag[j]),
            "score_correlation": rho[i, j],
        }
    return {
        **(
            {"records": n * BATCH, "statistical_blocks": n}
            if records
            else {"histories": n}
        ),
        "scores": scores,
        "ratios": factors,
        "score_covariance": cov.tolist(),
        "score_correlation": rho.tolist(),
        "ratio_covariance": rcov.tolist(),
        "u_product": math.sqrt(variance),
    }


def _match(pattern, log):
    found = re.findall(pattern, log, re.MULTILINE)
    if len(found) != 1:
        raise ValueError(f"Missing or ambiguous EGSnrc record {pattern}")
    return found[0]


def check_transport(log, study, index):
    # Upstream issues an informational 'missing/wrong' for each geometry
    # without its own children. Only water_ref should own subgeometries.
    allowed = r"^initScoring: missing/wrong 'sub geometries' +for geometry '(?:ipss|water_mask|a19_gas)' *$"
    cleaned = re.sub(allowed, "", log, flags=re.MULTILINE)
    if re.search(
        r"(?im)fatal|segmentation fault|\bwarning\s*:|\berror\s*:|"
        r"too many iterations|negative step|geometry error|stack overflow|failed to|"
        r"missing/wrong|input ignored|different medium|no cavity regions",
        cleaned,
    ):
        raise ValueError("EGSnrc reported a transport or input problem")
    if (
        "Finished simulation" not in log
        or not re.search(r"(?m)^finishSimulation\(egs_chamber\) +0\s*$", log)
        or "scoring phase-space at cavity of 'ipss'" not in log
        or "photon cross-section enhancement = On" not in log
    ):
        raise ValueError("Incomplete egs_chamber run or missing variance reduction")
    _match(
        r"subgeometries:\s+2\) water_ref\s+- water_ref\s+- water_mask\s+- a19_gas\s+\(regions: 3\)",
        log,
    )
    for k, (name, count) in enumerate(zip(("ipss", *NAMES), REGION_COUNTS), 1):
        ids, factors = _match(
            rf"^ +{k}\) {name}\s+regions *:([ 0-9]*)\n +enhancement:([ 0-9]*)$", log
        )
        expected = list(range(2, count)) if study.xcse > 1 else []
        if list(map(int, ids.split())) != expected or list(
            map(int, factors.split())
        ) != [study.xcse] * len(expected):
            raise ValueError("Wrong XCSE region list or enhancement factor")
    if study.xcse > 1:
        survival = float(_match(rf"RR with survival probability ({NUM})", log))
        if not math.isclose(survival, 1 / study.xcse, rel_tol=1e-5):
            raise ValueError("Wrong range roulette survival probability")
    elif "Range rejection = off" not in log:
        raise ValueError("Unexpected range rejection in unit-factor control")
    seeds = _match(r"initial seeds\s*=\s*(\d+)\s+(\d+)", log)
    n, fluence = _match(rf"last case\s*=\s*(\d+)\s+fluence\s*=\s*({NUM})", log)
    expected_fluence = study.histories if study.beam else study.histories / 10000
    if study.beam:
        _match(r"^ *Transformed IAEA phase space source from tb6x *$", log)
        _match(r"^\s*\d+\s+alloy\s+AE=", log)
        if re.search(
            r"(?i)rewind|reached the end of the phase space|reuse the last chunk|error reading|failed to read",
            log,
        ):
            raise ValueError("Source rewound or failed to read")
    if (
        tuple(map(int, seeds)) != study.seeds(index)
        or int(n) != study.samples
        or not math.isclose(float(fluence), expected_fluence, rel_tol=1e-5)
    ):
        raise ValueError("Wrong seed pair, history count or fluence")
    for key, value in (
        ("Global Ecut", 0.521),
        ("Global Pcut", 0.01),
        *([] if study.beam else [("monoenergetic", study.energy_mev)]),
    ):
        if not math.isclose(
            float(_match(rf"{key}\s+({NUM})", log)), value, rel_tol=1e-5
        ):
            raise ValueError(f"Wrong {key}")
    for medium in ("water", "air", "c552"):
        _match(rf"^\s*\d+\s+{medium}\s+AE=", log)


def read_job(folder, study, index):
    log = (folder / "engine.log").read_text(errors="replace")
    check_transport(log, study, index)
    state = (folder / "model.egsdat").read_text()
    if study.beam:
        # IAEA storeState serializes reads, first, last, position and block count.
        expected = [study.histories, 1, study.histories, study.histories, study.samples]
        words = [str(w) for v in expected for w in divmod(v, 10**9)]
        if (
            sum(line.split(maxsplit=10)[:10] == words for line in state.splitlines())
            != 1
        ):
            raise ValueError(
                "IAEA record counts disagree with native source checkpoint"
            )
    moments, last = read_state(state, study.samples)
    results = evaluate(moments, study.masses(), records=bool(study.beam))
    # The printed dose uncertainty is a percentage. Ratio uncertainty is
    # absolute. The native checkpoint contains more figures than the log.
    for name in ("ipss", *NAMES):
        value, pct = _match(rf"^{name}\s+({NUM})\s+\+/-\s+({NUM})\s*%", log)
        if name == "ipss":
            if float(value) != 0:
                raise ValueError("The IPSS handoff deposited energy")
            continue
        expected = results["scores"][name]
        if not math.isclose(
            float(value), expected["dose"], rel_tol=6e-5
        ) or not math.isclose(
            float(pct), expected["u_pct"], abs_tol=0.00055, rel_tol=2e-5
        ):
            raise ValueError(f"Native dose disagrees with checkpoint for {name}")
    for (i, j), key in zip(PAIRS, RATIOS):
        value, u = _match(
            rf"^{NAMES[i]}\s+{NAMES[j]}\s+{key}\s+({NUM})\s+\+/-\s+({NUM})", log
        )
        expected = results["ratios"][key]
        if not math.isclose(
            float(value), expected["ratio"], abs_tol=6e-6, rel_tol=2e-5
        ):
            raise ValueError(f"Native ratio disagrees with checkpoint for {key}")
        # The state explicitly includes the final history's cross product.
        # Some releases print scg before that last update in outputResults.
        log_u = float(u)
        if not math.isfinite(log_u) or log_u < 0:
            raise ValueError(f"Invalid native uncertainty for {key}")
        if not (last[i] and last[j]) and not math.isclose(
            log_u, expected["u"], rel_tol=1e-4, abs_tol=7e-6
        ):
            raise ValueError(f"Native uncertainty disagrees with checkpoint for {key}")
    return moments
