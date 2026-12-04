#!/usr/bin/env python3
"""Run the post hoc pooled GEO E1 follow-up. Persist aggregates only."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import sys
import time
from tempfile import TemporaryDirectory

import numpy as np
from threadpoolctl import threadpool_limits

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "pipeline"))
import geo_pipeline as geo

PLAN = ROOT / "revision/E1_GEO_POOLED_OOF_ADDENDUM_20261204.md"
HASHES = ROOT / "revision/E1_GEO_POOLED_OOF_PRERUN_SHA256.txt"
OUTER_SCOPE = "E1/GEO/pooled/outer"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_binding():
    bound = {}
    for line in HASHES.read_text().splitlines():
        expected, filename = line.split(maxsplit=1)
        if digest(ROOT / filename) != expected:
            raise ValueError(f"Pre-run SHA-256 mismatch: {filename}")
        bound[filename] = expected
    for required in (PLAN, Path(__file__).resolve(), Path(geo.__file__).resolve()):
        if required.relative_to(ROOT).as_posix() not in bound:
            raise ValueError("Incomplete pre-run manifest")
    return bound


def metrics(values):
    q = np.quantile(values, [0.25, 0.5, 0.75])
    return {"n": len(values), "mean": float(np.mean(values)),
            "sd": float(np.std(values, ddof=1)),
            "median": float(q[1]), "q1": float(q[0]), "q3": float(q[2])}


def comparison(train_values, heldout_values, gene_retained):
    a, b = metrics(train_values), metrics(heldout_values)
    diff = b["mean"] - a["mean"]
    scale = ((a["sd"] ** 2 + b["sd"] ** 2) / 2) ** 0.5
    movement = None
    if gene_retained:
        to_zero, to_training = abs(b["mean"]), abs(diff)
        movement = ("closer_to_zero" if to_zero < to_training
                    else "closer_to_training" if to_training < to_zero
                    else "equal")
    return {"training": a, "held_out": b, "held_out_minus_training": diff,
            "signed_smd": diff / scale if scale else None,
            "held_out_mean_proximity": movement,
            "smaller_absolute_mean": abs(b["mean"]) < abs(a["mean"]) if gene_retained else None}


def tuning(train, inner, scope, fit_log, notify):
    pairs = [(train.take(a), train.take(b)) for a, b in inner]
    fold_data = [(geo.Prep(a), a, b) for a, b in pairs]
    baseline_scores = []
    for i, (prep, a, b) in enumerate(fold_data):
        fit, _ = geo.checked_fit(prep, a, "M4", 0., 0.,
                                 {"scope": scope, "stage": "inner", "fold": i,
                                  "baseline_only": True}, fit_log)
        x, _ = prep.transform(b, "M4")
        baseline_scores.append(geo.macro_auc(b, fit.predict(x)))
    candidates = [{"baseline": True, "lambda": 0., "rho": 0.,
                   "score": float(np.mean(baseline_scores)), "nonzero": False}]
    lambdas = [0.0001, 0.001, 0.01, 0.1, 1.]
    for round_index in range(3):
        evaluated = {(c["lambda"], c["rho"]) for c in candidates if not c["baseline"]}
        for lam in sorted(lambdas, reverse=True):
            for rho in (0., .5, 1.):
                if (lam, rho) in evaluated:
                    continue
                scores = []
                retained = False
                for i, (prep, a, b) in enumerate(fold_data):
                    fit, records = geo.checked_fit(
                        prep, a, "M5", lam, rho,
                        {"scope": scope, "stage": "inner", "fold": i,
                         "baseline_only": False, "expansion_round": round_index},
                        fit_log)
                    x, _ = prep.transform(b, "M5")
                    scores.append(geo.macro_auc(b, fit.predict(x)))
                    retained |= records[-1]["diagnostics"]["nonzero_penalized_coefficients"] > 0
                candidates.append({"baseline": False, "lambda": lam, "rho": rho,
                                   "score": float(np.mean(scores)), "nonzero": retained})
                notify()
        selected = geo.choose(candidates, tolerance=1e-6)
        edge = (not selected["baseline"] and selected["nonzero"]
                and selected["lambda"] in (min(lambdas), max(lambdas)))
        if not edge or round_index == 2:
            break
        lambdas.append(min(lambdas) / 10 if selected["lambda"] == min(lambdas)
                       else max(lambdas) * 10)
    return selected, bool(edge), round_index, candidates


def components(prep, fit, data):
    if fit is None:
        return np.zeros(len(data.y))
    x, n_base = prep.transform(data, "M5")
    beta = fit.coef_
    gene = x[:, n_base:] @ beta[n_base:]
    logit = fit.intercept_ + x[:, :n_base] @ beta[:n_base] + gene
    if not np.isfinite(gene).all() or not np.allclose(
            logit, fit.intercept_ + x @ beta, rtol=0, atol=1e-8):
        raise ValueError("Gene component reconstruction failed")
    return gene


def evaluate_fold(train, heldout, i, scratch, notify):
    scope = f"{OUTER_SCOPE}/{i}"
    inner = geo.donor_folds(train, 5, scope + "/inner")
    validate_folds(train, inner)
    fit_log = scratch / f"fold_{i}_fits.jsonl"
    selected, edge, expansions, candidates = tuning(train, inner, scope, fit_log, notify)
    prep = geo.Prep(train)
    context = {"scope": scope, "stage": "outer_refit", "fold": None}
    # M4 is also refitted when the selected M5 has genes, matching the original workflow.
    geo.checked_fit(prep, train, "M4", 0., 0.,
                    dict(context, baseline_only=True), fit_log)
    fit = None
    nonzero = 0
    branch = "no_gene_selected"
    if not selected["baseline"]:
        fit, records = geo.checked_fit(prep, train, "M5", selected["lambda"],
                                       selected["rho"], dict(context, baseline_only=False), fit_log)
        nonzero = records[-1]["diagnostics"]["nonzero_penalized_coefficients"]
        branch = "gene_retained" if nonzero else "refit_gene_block_zero"
        if not nonzero:
            fit = None
    train_gene = components(prep, fit, train)
    heldout_gene = components(prep, fit, heldout)
    sources = {"all": comparison(train_gene[train.y == 0], heldout_gene[heldout.y == 0], bool(nonzero))}
    for source in np.unique(train.source):
        sources[str(source)] = comparison(
            train_gene[(train.y == 0) & (train.source == source)],
            heldout_gene[(heldout.y == 0) & (heldout.source == source)], bool(nonzero))
    with fit_log.open() as stream:
        records = [json.loads(line) for line in stream]
    return {"fold": i + 1, "status": "complete", "n_train": len(train.y),
            "n_held_out": len(heldout.y), "selection": selected,
            "branch": branch, "nonzero_genes": nonzero, "persistent_boundary": edge,
            "expansion_rounds": expansions, "tuning_candidates": candidates,
            "fit_attempts": len(records),
            "controls": sources}


def validate_folds(data, splits):
    tests = np.concatenate([test for _, test in splits])
    if len(splits) != 5 or not np.array_equal(np.sort(tests), np.arange(len(data.y))):
        raise ValueError("Invalid test coverage")
    for train, heldout in splits:
        if np.intersect1d(data.donor[train], data.donor[heldout]).size:
            raise ValueError("Operational donor spans training and held-out sets")
        for idx in (train, heldout):
            for source in np.unique(data.source):
                if set(data.y[idx][data.source[idx] == source]) != {0, 1}:
                    raise ValueError("Missing source-by-diagnosis stratum")


def difference_summary(rows, key):
    values = [x["controls"][key]["held_out_minus_training"] for x in rows]
    if not values:
        return None
    return {"median": float(np.median(values)), "min": min(values), "max": max(values)}


def summarize(rows, sources):
    completed = [row for row in rows if row["status"] == "complete"]
    active = [row for row in completed if row["branch"] == "gene_retained"]
    return {
        "attempted_folds": len(rows), "completed_folds": len(completed),
        "gene_retaining_folds": len(active),
        "controls": {
            source: {
                "all_completed_differences": difference_summary(completed, source),
                "gene_retaining_differences": difference_summary(active, source),
                "gene_retaining_both_criteria": sum(
                    row["controls"][source]["held_out_mean_proximity"] == "closer_to_zero"
                    and row["controls"][source]["smaller_absolute_mean"] for row in active),
                "gene_retaining_smaller_absolute_mean": sum(
                    row["controls"][source]["smaller_absolute_mean"] for row in active),
                "gene_retaining_proximity_counts": {
                    m: sum(row["controls"][source]["held_out_mean_proximity"] == m for row in active)
                    for m in ("closer_to_zero", "closer_to_training", "equal")},
            }
            for source in ("all", *sources)
        },
    }


def run(output):
    binding = verify_binding()
    data, inputs = geo.load_geo()
    if (len(data.y), len(data.genes), int((data.y == 0).sum())) != (381, 16364, 168):
        raise ValueError("Prepared GEO differs from expected development dimensions")
    splits = geo.donor_folds(data, 5, OUTER_SCOPE)
    validate_folds(data, splits)
    output.mkdir(parents=True, exist_ok=False)
    started = datetime.now(timezone.utc).isoformat()
    start_clock = time.monotonic()
    rows = []
    # Detailed transient solver logs contain training hashes, not participant rows.
    with TemporaryDirectory(prefix="geo-e1-fit-") as directory, threadpool_limits(limits=1):
        for i, (train, heldout) in enumerate(splits):
            print(f"E1 GEO: starting fold {i + 1}/5", flush=True)
            steps = 0
            def notify():
                nonlocal steps
                steps += 1
                if steps % 5 == 0:
                    print(f"E1 GEO: fold {i + 1}/5, {steps} gene candidates complete", flush=True)
            try:
                row = evaluate_fold(data.take(train), data.take(heldout), i, Path(directory), notify)
            except Exception as error:
                row = {"fold": i + 1, "status": "failed", "error_type": type(error).__name__}
            rows.append(row)
            geo.write_json(output / "PARTIAL_AGGREGATE.json", {"folds": rows})
            print(f"E1 GEO: fold {i + 1}/5 {row['status']}", flush=True)

    result = {"analysis": "post hoc GEO-only pooled E1 out-of-fold diagnostic",
              "started_UTC": started, "finished_UTC": datetime.now(timezone.utc).isoformat(),
              "elapsed_seconds": time.monotonic() - start_clock, "binding": binding,
              "input_sha256": inputs, "outer_operational_donor_overlap": 0,
              "test_partition_records_covered_once": len(data.y),
              "completed_held_out_records": sum(row["n_held_out"] for row in rows
                                               if row["status"] == "complete"),
              "GEO_record_n": len(data.y), "GEO_control_n": int((data.y == 0).sum()),
              "PPMI_accessed": False, "PPMI_scored": False,
              "summary": summarize(rows, tuple(map(str, np.unique(data.source)))), "folds": rows}
    geo.write_json(output / "AGGREGATE_RESULTS.json", result)
    print(f"E1_GEO_OOF_COMPLETE {result['summary']['completed_folds']}/5 {output}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--preflight", action="store_true")
    args = parser.parse_args()
    if args.preflight:
        verify_binding()
        data, _ = geo.load_geo()
        splits = geo.donor_folds(data, 5, OUTER_SCOPE)
        validate_folds(data, splits)
        for i, (train, _) in enumerate(splits):
            fold = data.take(train)
            validate_folds(fold, geo.donor_folds(fold, 5, f"{OUTER_SCOPE}/{i}/inner"))
        assert comparison(np.array([-3., -2.]), np.array([-0.5, 0.]), True)[
            "held_out_mean_proximity"] == "closer_to_zero"
        assert comparison(np.zeros(2), np.zeros(2), False)["signed_smd"] is None
        print("E1_GEO_PREFLIGHT_PASSED: five nested splits, no fits", flush=True)
    elif args.output is None:
        parser.error("--output is required for analysis")
    else:
        run(args.output)


if __name__ == "__main__":
    main()
