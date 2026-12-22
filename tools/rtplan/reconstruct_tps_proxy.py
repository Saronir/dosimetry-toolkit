#!/usr/bin/env python3
"""Build an approximate original-CP-grid, offline phantom TPS research proxy.

Does not modify the original source, mapped trajectories or existing DICOM files.
No clinical use, treatment delivery, or clinical TPS import.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import shutil
import tempfile

import numpy as np
import pydicom

from compare_plan_log import checked, interp, metrics
from coordinate_transform import circular_delta, device_keys
from mapped_input import read_inputs, read_mapped_beam
from reconstruct_rtplan import digest, rotation_directions, save_research_dicom
from reconstruct_full_plan import compose_full
from validate_full_rtplan import validate_full


def brackets(mu, target):
    """Select last zero-MU and first final-MU samples; require unique interior targets."""
    left, right, frac = [], [], []
    for i, t in enumerate(target):
        lo, hi = int(np.searchsorted(mu, t, "left")), int(np.searchsorted(mu, t, "right"))
        if i == 0:
            l = r = hi - 1
        elif i == len(target) - 1:
            l = r = lo
        elif hi > lo:
            if hi - lo != 1:
                raise ValueError(f"Ambiguous interior MU plateau at target {t:.12g}")
            l = r = lo
        else:
            l, r = lo - 1, lo
        if l < 0 or r >= len(mu):
            raise ValueError("Target outside source MU range")
        left.append(l)
        right.append(r)
        frac.append(0. if l == r else (t - mu[l]) / (mu[r] - mu[l]))
    return np.asarray(left), np.asarray(right), np.asarray(frac)


def proxy_beam(plan, mapped, kind):
    """Resample via MU, retaining no pre-/post-irradiation duplicates in output.

    A nonmonotonic proxy is rejected, never forced to move in a particular direction.
    Residuals use all irradiating interval endpoints, including both sides of holds.
    """
    u = checked(plan, "normalized_meterset").copy()
    if u.ndim != 1 or len(u) < 2 or u[0] != 0 or u[-1] != 1 or np.any(np.diff(u) <= 0):
        raise ValueError("TPS proxy requires strictly increasing original CP weights from 0 to 1")
    source_dirs = np.asarray(plan["gantry_direction"])
    direction = source_dirs[0]
    if direction not in ("CW", "CC") or np.any(source_dirs[:-1] != direction) or source_dirs[-1] != "NONE":
        raise ValueError("TPS proxy requires an original single-direction arc")
    _, sd = rotation_directions(plan["gantry_deg"], 1)
    if not np.array_equal(sd, source_dirs):
        raise ValueError("Original CP angles do not encode a single short-step arc")

    mu = checked(mapped, "cumulative_mu_" + kind)
    if mu.ndim != 1 or len(mu) < 3 or mu[0] != 0 or mu[-1] <= 0 or np.any(np.diff(mu) < 0):
        raise ValueError("Invalid mapped cumulative MU")
    n = len(mu)
    if not np.array_equal(mapped["snapshot"], np.arange(n)):
        raise ValueError("Missing or inconsistent mapped snapshot indices")
    target = u * mu[-1]
    if np.any(np.diff(target) <= 0):
        raise ValueError("Collapsed proxy MU interval")
    l, r, f = brackets(mu, target)
    axes = ["gantry_deg", "collimator_deg", "couch_rotation_deg", *device_keys(plan).values()]
    proxy = {"snapshot": np.arange(len(u)), "cumulative_mu_" + kind: target,
             "device_MLCX_boundaries_mm": np.asarray(mapped["device_MLCX_boundaries_mm"]).copy()}
    if not np.array_equal(proxy["device_MLCX_boundaries_mm"], plan["device_MLCX_boundaries_mm"]):
        raise ValueError("Source and mapped MLC boundaries differ")
    active = np.diff(mu) > 0
    endpoints = np.r_[active, False] | np.r_[False, active]
    q = mu[endpoints]
    # Reinterpolate proxy at original dose-bearing interval endpoints for a geometry
    # residual (not a fluence/dose metric; interpolation between CPs is an assumption).
    audit = {}
    against_original = {}
    for axis in axes:
        k = axis + "_" + kind
        angular = axis.endswith("_deg")
        raw = checked(mapped, k)
        if raw.shape != (n, *np.asarray(plan[axis]).shape[1:]):
            raise ValueError(f"Shape mismatch: {k}")
        v = interp(raw, l, r, f, angle=angular)
        proxy[k] = v
        if angular:
            unwrapped = np.r_[v[0], v[0] + np.cumsum(circular_delta(v[1:], v[:-1]))]
            predicted = np.interp(q, target, unwrapped) % 360.
        else:
            predicted = np.column_stack([np.interp(q, target, col) for col in v.T])
        audit[axis] = metrics(predicted, raw[endpoints], angular)
        against_original[axis] = metrics(v, np.asarray(plan[axis]), angular)
    # Check serialized angles, not just the in-memory interpolants. Identical
    # angles with CW/CC would denote full turns, not a stopped gantry.
    _, dirs = rotation_directions(proxy["gantry_deg_" + kind], 1)
    if np.any(dirs[:-1] != direction) or dirs[-1] != "NONE":
        bad = np.flatnonzero(dirs[:-1] != direction)
        raise ValueError(f"Proxy contains stationary/opposite gantry intervals at CPs {bad[:12].tolist()}; not forcing rotation")
    raw_a = checked(mapped, "gantry_deg_" + kind, (n,))
    raw_d = circular_delta(raw_a[1:], raw_a[:-1])
    sign = 1 if direction == "CW" else -1
    opposing = raw_d * sign < 0
    hold = checked(mapped, "beam_hold_" + kind, (n,)) != 0
    positive_hold = float(np.diff(mu)[hold[:-1] | hold[1:]].sum())
    report = {
        "kind": kind, "raw_snapshot_count": n, "proxy_control_points": len(u),
        "arc_direction": str(direction), "total_mu": float(mu[-1]),
        "start_raw_index": int(l[0]), "end_raw_index": int(l[-1]),
        "leading_zero_mu_intervals_excluded": int(l[0]),
        "trailing_zero_mu_intervals_excluded": int(n - 1 - l[-1]),
        "interior_zero_mu_intervals_excluded": int(np.sum(np.diff(mu)[l[0]:l[-1]] == 0)),
        "raw_opposite_direction_intervals": int(np.sum(opposing)),
        "raw_opposite_direction_positive_mu_intervals": int(np.sum(opposing & active)),
        "raw_opposite_direction_positive_mu": float(np.diff(mu)[opposing & active].sum()),
        "raw_positive_mu_touching_nonzero_hold": positive_hold,
        "proxy_vs_raw_irradiating_endpoint_residuals": audit,
        "proxy_vs_original_plan_cp_residuals": against_original,
    }
    return proxy, report


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--plan", required=True, type=Path, help="Original source RTPLAN")
    p.add_argument("--mapped-dir", required=True, type=Path, help="Existing full_reconstruction output")
    p.add_argument("--out", required=True, type=Path, help="New output directory")
    p.add_argument("--kind", choices=("expected", "actual"), default="expected")
    p.add_argument("--accept-experimental-mapping", action="store_true")
    p.add_argument("--write-dicom", action="store_true", help="Otherwise preview arrays and report only")
    p.add_argument("--confirm-isolated-phantom-research", action="store_true",
                   help="Confirm authorized non-patient phantom and isolated non-clinical research environment")
    p.add_argument("--allow-positive-mu-at-hold", action="store_true")
    args = p.parse_args(argv)
    stage = None
    try:
        if not args.accept_experimental_mapping:
            raise ValueError("Explicit --accept-experimental-mapping required")
        if args.write_dicom and not args.confirm_isolated_phantom_research:
            raise ValueError("Write requires --confirm-isolated-phantom-research")
        out = args.out.expanduser().absolute()
        if out.exists():
            raise ValueError("Output exists; no overwrite")
        src = args.plan.expanduser()
        root = args.mapped_dir.expanduser()
        source, summary, fg, order = read_inputs(src, root)
        plans, pms, maps, reports = {}, {}, {}, {}
        for n in order:
            plan, pm, mapped, fingerprint = read_mapped_beam(source, summary, root, n)
            if not summary["beams"][str(n)]["writer_preflight"]["passed"]:
                raise ValueError(f"Beam {n}: original writer preflight failed")
            try:
                proxy, report = proxy_beam(plan, mapped, args.kind)
            except ValueError as e:
                raise ValueError(f"Beam {n}: {e}") from e
            b = summary["beams"][str(n)]
            if report["raw_snapshot_count"] != b["source_snapshot_count"] or not np.isclose(
                    report["total_mu"], b["mu"][args.kind]["total"], rtol=0, atol=1e-8):
                raise ValueError(f"Beam {n}: mapped array count or MU differs from summary")
            if args.write_dicom and report["raw_positive_mu_touching_nonzero_hold"] > 0 and not args.allow_positive_mu_at_hold:
                raise ValueError(f"Beam {n}: positive MU near hold, review preview and acknowledge before writing")
            report["input_mapped_trajectory_sha256"] = fingerprint
            report["mapped_hash_verified"] = "mapped_trajectory_sha256" in b
            plans[n], pms[n], maps[n], reports[str(n)] = plan, pm, proxy, report
        result = {
            "schema": "dosimetry.tps_grid_proxy.v1", "kind": args.kind,
            "coordinate_mapping_verified": False, "clinical_use": False,
            "backend_compatibility_verified": False, "dicom_written": False,
            "sampling_policy": "Original plan normalized MU grid; linear interpolation; last initial zero-MU and first final-MU samples",
            "limitations": "Approximate research proxy. No dose equivalence, physical validation, IOD or TPS acceptance established. Raw maps unchanged.",
            "source_plan_sha256": digest(src), "beam_count": len(order),
            "input_full_summary_sha256": digest(root/"full_reconstruction_summary.json"),
            "fraction_group_number": fg, "beams": reports,
            "total_control_points": sum(b["proxy_control_points"] for b in reports.values()),
            "raw_total_snapshots": sum(b["raw_snapshot_count"] for b in reports.values()),
        }
        if not all(r["mapped_hash_verified"] for r in reports.values()):
            print("Warning: legacy reconstruction lacks saved map hashes. Only consistency checks are available.")
        out.parent.mkdir(parents=True, exist_ok=True)
        stage = Path(tempfile.mkdtemp(prefix=".tps-research-proxy-", dir=out.parent))
        for n in order:
            bd = stage/f"beam_{n:04d}"
            bd.mkdir()
            np.savez_compressed(bd/"mapped_trajectory.npz", **maps[n])
        if args.write_dicom:
            d = compose_full(source, fg, order, plans, pms, maps, args.kind)
            d.SoftwareVersions = "0.4.0"
            d.RTPlanLabel = f"LOG_{args.kind[0].upper()}_TPS_PROXY"
            d.RTPlanName = f"Experimental {args.kind} original CP grid proxy"
            d.RTPlanDescription = "UNVALIDATED RESEARCH PROXY ONLY. NOT FOR DELIVERY OR CLINICAL DECISIONS."
            d.SeriesDescription = "EXPERIMENTAL TPS RESEARCH PROXY - NOT FOR TREATMENT"
            d.SeriesNumber = 903 if args.kind == "actual" else 904
            dest = stage/f"RP_RESEARCH_TPS_PROXY_{args.kind}.dcm"
            save_research_dicom(d, dest)
            result["roundtrip"] = validate_full(pydicom.dcmread(dest), maps, args.kind, fg, source)
            result["dicom_written"] = True
        (stage/"tps_proxy_summary.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
        if out.exists():
            raise FileExistsError(out)
        stage.rename(out)
        stage = None
        print(f"Research proxy: {out}")
        print(f"Snapshots {result['raw_total_snapshots']} -> CPs {result['total_control_points']}")
        for n, b in reports.items():
            e = b["proxy_vs_raw_irradiating_endpoint_residuals"]
            print(f"Beam {n}: {b['arc_direction']} | {b['raw_snapshot_count']} -> {b['proxy_control_points']} CPs | "
                  f"gantry max residual {e['gantry_deg']['max_abs']:.5g} deg | MLC max residual {e['device_MLCX_positions_mm']['max_abs']:.5g} mm")
        print("DICOM written:", result["dicom_written"], "| Backend acceptance not established")
    except (OSError, ValueError, TypeError, KeyError, IndexError) as e:
        p.exit(1, f"TPS proxy failed: {e}\n")
    finally:
        if stage is not None:
            shutil.rmtree(stage, ignore_errors=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
