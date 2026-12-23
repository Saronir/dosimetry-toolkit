"""Reference water, conventional pulsed MV photons. See simulations/beam."""

import json
import math
from datetime import date
from pathlib import Path
from statistics import mean, stdev

from .a19 import radial_factor


def keys(mapping, required):
    expected = set(required.split())
    if not isinstance(mapping, dict) or set(mapping) != expected:
        raise ValueError(f"Expected exactly {sorted(expected)}")


def number(x, label, low=0.0, high=math.inf):
    if type(x) not in (int, float) or not math.isfinite(x) or not low < x < high:
        raise ValueError(f"{label} must be finite and in ({low}, {high})")
    return x


def names(mapping, labels):
    for label in labels.split():
        s = mapping[label]
        if not isinstance(s, str) or not s.strip():
            raise ValueError(f"Missing {label}")


def read_json(path):
    def unique(pairs):
        if len(dict(pairs)) != len(pairs):
            raise ValueError("Duplicate JSON key")
        return dict(pairs)

    return json.loads(Path(path).read_text(), object_pairs_hook=unique)


def kq_a19(q):
    """McEwen et al. (2014), photon addendum Eq. 1 and Table I."""
    number(q, "photon-only %dd(10)x", 63, 86)
    return 0.9934 + 0.001384 * q - 0.00002125 * q * q


def signed_reading(values, label):
    if not isinstance(values, list) or not values:
        raise ValueError(f"Provide {label} readings in nC")
    for v in values:
        number(v, label, -math.inf)
        if not v or (v > 0) != (values[0] > 0):
            raise ValueError(f"Expected consistent nonzero signs in {label}")
    return mean(values)


def pulsed_ion(high, low, ratio):
    """TG-51 two-voltage estimate using the same bias polarity, equal MU."""
    if not 1 <= high / low < ratio:
        raise ValueError("Inconsistent two-voltage readings or signs")
    if not math.isfinite(ratio) or ratio < 2:
        raise ValueError("This implementation requires a voltage ratio of at least two")
    ion = (ratio - 1) / (ratio - high / low)
    if ion > 1.05:
        raise ValueError("Pion exceeds two-voltage scope")
    return ion


def from_readings(c, beam, curves):
    keys(
        c,
        "method chamber_serial electrometer_id certificate_id ndw_co60_Gy_per_nC "
        "dd10x_percent temperature_C pressure_kPa MU_per_reading "
        "high_V low_V high_nC opposite_nC low_nC polarity_policy "
        "Pelec Pleak Prp",
    )
    names(c, "chamber_serial electrometer_id certificate_id")
    ndw = number(c["ndw_co60_Gy_per_nC"], "N_D,w in Gy/nC", 0.01, 0.1)
    mu = number(c["MU_per_reading"], "MU")
    temp = number(c["temperature_C"], "temperature in Celsius", 0, 50)
    pressure = number(c["pressure_kPa"], "station pressure kPa", 50, 120)
    vh = number(c["high_V"], "operating voltage", -301, 301)
    vl = number(c["low_V"], "reduced voltage", -301, 301)
    if not 0 < abs(vl) < abs(vh) <= 300 or vl * vh <= 0:
        raise ValueError("Expected same-sign biases with 0 < |VL| < |VH| <= 300 V")
    high = signed_reading(c["high_nC"], "operating")
    opposite = signed_reading(c["opposite_nC"], "opposite")
    low = signed_reading(c["low_nC"], "reduced")
    if high * opposite >= 0:
        raise ValueError("Opposite-polarity charge must reverse sign")
    pol = abs((high - opposite) / (2 * high))
    if c["polarity_policy"] not in ("correct_to_mean", "match_uncorrected_certificate"):
        raise ValueError("Specify certificate polarity treatment")
    prp = c["Prp"]
    if prp == "profile_x":
        if beam["mode"] != "flattened":
            raise ValueError("FFF requires independent Prp")
        profile = curves.get(("profile_x", 100.0, 100.0, 100.0))
        if not profile:
            raise ValueError("Missing reference profile_x")
        prp = radial_factor(*zip(*profile))
    factors = {
        "PTP": (273.2 + temp) / 295.2 * (101.33 / pressure),
        "Ppol": pol if c["polarity_policy"] == "correct_to_mean" else 1.0,
        "Pion": pulsed_ion(high, low, vh / vl),
        "Pelec": number(c["Pelec"], "Pelec", 0.9, 1.1),
        "Pleak": number(c["Pleak"], "Pleak", 0.99, 1.01),
        "Prp": number(prp, "Prp", 0.9, 1.1),
    }
    kq = kq_a19(c["dd10x_percent"])
    corrected = abs(high) * math.prod(factors.values())
    dose = corrected * ndw * kq
    warnings = []
    if abs(pol - 1) > 0.004:
        warnings.append("Review measured polarity effect and chamber suitability")
    if abs(factors["Pleak"] - 1) >= 0.001:
        warnings.append("Review leakage and dosimetry system")
    if len(c["high_nC"]) < 2:
        warnings.append("Single reading, repeatability unknown")
    return {
        "factors": factors,
        "kQ": kq,
        "measured_Ppol": pol,
        "mean_signed_nC": high,
        "repeat_sd_nC": stdev(c["high_nC"]) if len(c["high_nC"]) > 1 else None,
        "corrected_nC": corrected,
        "dose_water_Gy_per_reading": dose,
        "Gy_per_MU": dose / mu,
        "warnings": warnings,
    }


def reference(beam, curves):
    keys(
        beam,
        "schema provenance machine_id beam_id measurement_date mode setup calibration",
    )
    names(beam, "machine_id beam_id measurement_date")
    date.fromisoformat(beam["measurement_date"])
    if (
        beam["schema"] != "dosimetry.water_photons.v1"
        or beam["provenance"] not in ("synthetic", "measured")
        or beam["mode"] not in ("flattened", "FFF")
    ):
        raise ValueError("Unknown photon beam schema, provenance or mode")
    if beam["setup"] != {
        "medium": "water",
        "ssd_mm": 1000,
        "depth_mm": 100,
        "field_at_surface_mm": [100, 100],
        "central_axis": True,
    }:
        raise ValueError(
            "Expected reference liquid water, 100 cm SSD, 10 cm depth, open 10x10 cm"
        )
    c = beam["calibration"]
    if beam["provenance"] == "measured":
        fields = [beam["machine_id"], beam["beam_id"]]
        if isinstance(c, dict):
            fields.extend(str(v) for v in c.values())
        if any(v.startswith(("SIM-", "FABRICATED", "DEMO", "6X-test")) for v in fields):
            raise ValueError(
                "Replace synthetic identifiers before importing measured data"
            )
    if not isinstance(c, dict):
        raise TypeError("Specify a calibration record")
    if c.get("method") == "independent_output":
        keys(c, "method report_id Gy_per_MU")
        names(c, "report_id")
        result = {
            "Gy_per_MU": number(c["Gy_per_MU"], "Reference Gy/MU"),
            "warnings": [],
        }
    elif c.get("method") == "A19_TG51":
        result = from_readings(c, beam, curves)
    else:
        raise ValueError("Choose A19_TG51 or independent_output")
    number(result["Gy_per_MU"], "Reference Gy/MU", 0, 0.1)
    result["cGy_per_MU"] = 100 * result["Gy_per_MU"]
    return result
