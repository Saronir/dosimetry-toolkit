"""Reconstruct every score, pool raw sufficient statistics and export plots."""

import csv

import numpy as np

from ..head.transport import write_json
from .matched import NAMES, RATIOS
from .matched_run import check_job, directory, manifest, restore
from .matched_stats import evaluate, read_job
from .reference import read_json
from .truebeam import BATCH


def _csv(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def _flat(result):
    row = {
        k: result[k]
        for k in ("histories", "records", "statistical_blocks")
        if k in result
    }
    for group in ("scores", "ratios"):
        for key, items in result[group].items():
            row.update({key + "_" + name: value for name, value in items.items()})
    return row


def analyze(out):
    from .matched_plot import collimation, comparison, convergence

    study = restore(out)
    data = read_json(out / "engine.json")
    pooled = None
    trace = []
    runs = []
    for index in range(study.repeats):
        folder = directory(out, index)
        receipt = check_job(study, index, folder)
        try:
            raw = read_job(folder, study, index)
            result = evaluate(raw, study.masses(), records=bool(study.beam))
        except ValueError as exc:
            raise ValueError(f"{folder} rejected. {exc}") from exc
        pooled = raw if pooled is None else pooled + raw
        trace.append(evaluate(pooled, study.masses(), records=bool(study.beam)))
        runs.append(
            {
                "repeat": index + 1,
                "seed1": receipt["ranmar"][0],
                "seed2": receipt["ranmar"][1],
                "elapsed_s": receipt["elapsed_s"],
                **(receipt["source"] if study.beam else {}),
                **_flat(result),
            }
        )
    final = trace[-1]
    warnings = []
    if max(q["u_pct"] for q in final["scores"].values()) > 5:
        warnings.append(
            "Large statistical errors. Increase records before interpreting ratios."
            if study.beam
            else "Large statistical errors. Increase histories before interpreting ratios."
        )
    # Equal-size run means provide a check on the analytic SE.
    empirical = None
    if len(runs) > 1:
        empirical = {
            k: float(
                np.std([row[k + "_dose"] for row in runs], ddof=1) / np.sqrt(len(runs))
            )
            for k in NAMES
        }
    meta = manifest(study)
    report = {
        "schema": "dosimetry.a19_result.v1",
        "settings": meta["settings"],
        "scope": "Research only. Synthetic photon field. Finite-volume reference. No Gy/MU or kQ.",
        "uncertainty": "One standard error of the Monte Carlo mean. First-order ratio propagation.",
        "dose_unit": "Gy per source fluence (Gy cm^2)",
        "score_order": NAMES,
        "ratio_order": RATIOS,
        "engine_hashes": data,
        "repeat_based_u_dose": empirical,
        "warnings": warnings,
        **final,
    }
    if study.beam:
        collimation(out / "collimation.png", study.beam.field)
        warnings.append(
            "Primary IDs unavailable. Uncertainty is approximate and excludes upstream latent variance and head modelling errors."
        )
        report.update(
            schema="dosimetry.a19_result.iaea.v1",
            source=meta["source"],
            scope="Research only. Cylindrical 6X input and approximate static jaws and MLC. No Gy/MU or kQ.",
            uncertainty=f"Standard error across disjoint blocks of {BATCH} records. First-order covariance propagation.",
            dose_unit="Gy per sampled phase-space record",
        )
        for run in runs:
            run.update(run.pop("counts"))
    _csv(out / "runs.csv", runs)
    _csv(out / "convergence.csv", [_flat(r) for r in trace])
    for name in ("scores", "ratios"):
        _csv(out / (name + ".csv"), [{"name": k, **v} for k, v in final[name].items()])
    comparison(out / "comparison.png", study, final)
    convergence(out / "convergence.png", study, trace)
    write_json(out / "summary.json", report)
    return report
