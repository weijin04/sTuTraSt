#!/usr/bin/env python3
"""Evaluate ML against the independent 4194-zeolite 298 K MD gold dataset."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import statistics
import time
from pathlib import Path


FEATURES = ["AvgA", "MaxA", "StdA", "Tort", "PLD", "PLD/LCD", "Vacc", "FDSi", "ASA"]


def metrics(reference, prediction) -> dict:
    import numpy as np
    from scipy.stats import spearmanr
    from sklearn.metrics import r2_score

    error = np.asarray(prediction) - np.asarray(reference)
    absolute = np.abs(error)
    rank = (
        0.0
        if np.ptp(prediction) <= 1e-12
        else float(spearmanr(reference, prediction).statistic)
    )
    if not math.isfinite(rank):
        rank = 0.0
    return {
        "directions": int(len(error)),
        "within_factor_2_fraction": float(np.mean(absolute <= math.log10(2.0))),
        "within_factor_sqrt10_fraction": float(np.mean(absolute <= 0.5)),
        "within_factor_10_fraction": float(np.mean(absolute <= 1.0)),
        "median_factor_error": float(10.0 ** np.median(absolute)),
        "mean_absolute_log10_error": float(np.mean(absolute)),
        "rmse_log10": float(np.sqrt(np.mean(error * error))),
        "mean_signed_log10_bias": float(np.mean(error)),
        "spearman_rank_correlation": rank,
        "r2_log10": float(r2_score(reference, prediction)),
    }


def aggregate(values: list[dict]) -> dict:
    import numpy as np

    return {
        key: {
            "median": float(np.median([item[key] for item in values])),
            "percentile_2_5": float(np.percentile([item[key] for item in values], 2.5)),
            "percentile_97_5": float(np.percentile([item[key] for item in values], 97.5)),
        }
        for key in values[0]
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--repeats", type=int, default=20)
    parser.add_argument("--test-fraction", type=float, default=0.1)
    parser.add_argument("--seed", type=int, default=71698)
    args = parser.parse_args()
    if args.repeats < 1 or not 0.0 < args.test_fraction < 1.0:
        parser.error("repeats must be positive and test-fraction must be between 0 and 1")

    import numpy as np
    import pandas as pd
    from sklearn.ensemble import ExtraTreesRegressor, HistGradientBoostingRegressor
    from sklearn.model_selection import ShuffleSplit

    source_bytes = args.input.read_bytes()
    data = pd.read_csv(args.input) if args.input.suffix.lower() == ".csv" else pd.read_excel(args.input)
    required = ["Zeolites", *FEATURES, "Ds"]
    missing = [name for name in required if name not in data]
    if missing:
        parser.error(f"missing required columns: {missing}")
    if data[required].isna().any().any() or data["Zeolites"].duplicated().any():
        parser.error("gold dataset must contain finite, unique structure rows")
    X = data[FEATURES].to_numpy(dtype=np.float64)
    # The published table stores D_s in units of 1e-8 m^2/s; convert to cm^2/s.
    y = np.log10(data["Ds"].to_numpy(dtype=np.float64)) - 4.0
    splitter = ShuffleSplit(
        n_splits=args.repeats, test_size=args.test_fraction, random_state=args.seed
    )
    repeated = {"training_median": [], "extra_trees": [], "hist_gradient_boosting": []}
    timings = {model: [] for model in repeated}
    assignments = []
    for repeat, (train, test) in enumerate(splitter.split(X)):
        assignments.append(
            {
                "repeat": repeat,
                "test_structure_sha256": hashlib.sha256(
                    "\n".join(sorted(data.iloc[test]["Zeolites"].astype(str))).encode()
                ).hexdigest(),
                "train_count": int(len(train)),
                "test_count": int(len(test)),
            }
        )
        start = time.perf_counter()
        median = statistics.median(y[train])
        repeated["training_median"].append(metrics(y[test], np.full(len(test), median)))
        timings["training_median"].append(time.perf_counter() - start)
        models = {
            "extra_trees": ExtraTreesRegressor(
                n_estimators=500,
                min_samples_leaf=2,
                max_features=0.8,
                n_jobs=min(8, os.cpu_count() or 1),
                random_state=args.seed + repeat,
            ),
            "hist_gradient_boosting": HistGradientBoostingRegressor(
                max_iter=300,
                learning_rate=0.05,
                max_leaf_nodes=31,
                l2_regularization=0.1,
                random_state=args.seed + repeat,
            ),
        }
        for name, model in models.items():
            start = time.perf_counter()
            model.fit(X[train], y[train])
            prediction = model.predict(X[test])
            timings[name].append(time.perf_counter() - start)
            repeated[name].append(metrics(y[test], prediction))
        print(f"[{repeat + 1}/{args.repeats}] external holdout complete", flush=True)
    report = {
        "schema_version": 1,
        "analysis": "independent external MD benchmark; no TuTraSt predictions used",
        "source": {
            "path": str(args.input),
            "sha256": hashlib.sha256(source_bytes).hexdigest(),
            "doi": "10.5281/zenodo.18858951",
            "paper_doi": "10.1038/s41467-026-71698-0",
            "structures": len(data),
            "conditions": "CH4, rigid pure-silica zeolites, infinite dilution, 298 K",
            "target_input_unit": "1e-8 m^2/s",
            "target_evaluation_unit": "log10(cm^2/s)",
        },
        "feature_contract": {
            "features": FEATURES,
            "identifier_is_feature": False,
            "reference_derived_features": False,
        },
        "validation_design": {
            "method": "repeated independent 90/10 structure holdout",
            "repeats": args.repeats,
            "test_fraction": args.test_fraction,
            "seed": args.seed,
            "assignments": assignments,
        },
        "metrics": {name: aggregate(values) for name, values in repeated.items()},
        "timing_seconds": {
            name: {"total": sum(values), "median_per_repeat": statistics.median(values)}
            for name, values in timings.items()
        },
        "interpretation_limits": [
            "This is a separate 298 K one-dimensional zeolite benchmark, not the TuTraSt 500 K benchmark.",
            "The labels are classical MD results and inherit their force-field assumptions.",
            "Random structure holdout is less stringent than a topology-family or prospective split.",
        ],
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print(json.dumps({"output": str(args.output), "models": list(repeated)}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
