#!/usr/bin/env python3
"""Check a saved full or proxy RP against the original RP and full-resolution maps."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import pydicom

from mapped_input import read_inputs, read_mapped_beam
from reconstruct_tps_proxy import proxy_beam
from validate_full_rtplan import validate_full


def check(source_plan, mapped_dir, rp, kind, proxy=False):
    source, summary, fg, order = read_inputs(source_plan, mapped_dir)
    maps, residuals, legacy = {}, {}, []
    for n in order:
        plan, _, mapped, _ = read_mapped_beam(source, summary, mapped_dir, n)
        if "mapped_trajectory_sha256" not in summary["beams"][str(n)]:
            legacy.append(n)
        if proxy:
            maps[n], r = proxy_beam(plan, mapped, kind)
            residuals[str(n)] = r["proxy_vs_raw_irradiating_endpoint_residuals"]
        else:
            maps[n] = mapped
    ds = pydicom.dcmread(rp)
    label = f"LOG_{kind[0].upper()}_" + ("TPS_PROXY" if proxy else "FULL_MC")
    if ds.get("RTPlanLabel") != label:
        raise ValueError(f"Incorrect reconstruction type or stream. Expected {label}")
    # Report geometry on older exports even if their Type 2 fields are absent.
    # All writer-side validators remain strict. The CLI returns a nonzero status.
    missing = []
    result = validate_full(ds, maps, kind, fg, source, missing_type2=missing)
    result["missing_type2_attributes"] = missing
    for n in order:
        result["beams"][str(n)]["source_mu_touching_hold"] = summary["beams"][str(n)]["mu"][kind]["positive_mu_touching_nonzero_hold"]
    result.update(representation="original_cp_proxy" if proxy else "full_resolution",
                  beams_without_saved_map_hashes=legacy,
                  source_snapshot_count=summary["total_snapshots"],
                  backend_acceptance_verified=False)
    if proxy:
        result["proxy_vs_raw_irradiating_endpoint_residuals"] = residuals
    return result


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-plan", type=Path, required=True)
    p.add_argument("--mapped-dir", type=Path, required=True, help="Full-resolution output, also for proxy checks")
    p.add_argument("--rp", type=Path, required=True, help="Saved research RP to check")
    p.add_argument("--kind", choices=["actual", "expected"], required=True)
    p.add_argument("--proxy", action="store_true", help="Recompute the proxy from the full maps for comparison")
    args = p.parse_args(argv)
    try:
        result = check(**vars(args))
        print(json.dumps(result, indent=2, allow_nan=False))
        if result["missing_type2_attributes"]:
            p.exit(2, "Numeric readback passed, missing Type 2 attributes: " +
                   ", ".join(result["missing_type2_attributes"]) + "\n")
    except (OSError, ValueError, KeyError, TypeError, IndexError, AttributeError, pydicom.errors.InvalidDicomError) as e:
        p.exit(1, f"RP check failed: {e}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
