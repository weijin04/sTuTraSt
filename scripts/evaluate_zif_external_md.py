#!/usr/bin/env python3
"""Evaluate cheap structure/gas features on the 72-framework flexible-ZIF MD data."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import statistics
import time
from pathlib import Path

from evaluate_zeodiff_external_md import aggregate, metrics


FEATURES = [
    "aperture",
    "apertureAtom_σ",
    "apertureAtom_e",
    "apertureAtom_e.1",
    "ionicRad",
    "linker_length1",
    "linker_length2",
    "linker_length3",
    "linker_mass1",
    "linker_mass2",
    "linker_mass3",
    "func1_length",
    "func2_length",
    "func3_length",
    "func1_mass",
    "func2_mass",
    "func3_mass",
    "diameter",
    "mass",
    "acentricF",
    "kdiameter",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--repeats", type=int, default=20)
    parser.add_argument("--test-fraction", type=float, default=0.2)
    parser.add_argument("--seed", type=int, default=6389957)
    parser.add_argument("--group-by", choices=("framework", "gas"), default="framework")
    args = parser.parse_args()

    import numpy as np
    import pandas as pd
    from sklearn.ensemble import ExtraTreesRegressor, HistGradientBoostingRegressor
    from sklearn.impute import SimpleImputer
    from sklearn.model_selection import GroupShuffleSplit
    from sklearn.pipeline import make_pipeline

    source_bytes = args.input.read_bytes()
    data = pd.read_csv(args.input) if args.input.suffix.lower() == ".csv" else pd.read_excel(args.input)
    missing = [name for name in ["type", "gas", "logD", *FEATURES] if name not in data]
    if missing:
        parser.error(f"missing required columns: {missing}")
    X = data[FEATURES].to_numpy(dtype=np.float64)
    y = data["logD"].to_numpy(dtype=np.float64)
    if args.group_by == "framework":
        groups = data["type"].astype(str).to_numpy()
    else:
        groups = (
            data["gas"].astype(str).str.lower().replace({"isobutane": "iso-butane"}).to_numpy()
        )
    splitter = GroupShuffleSplit(
        n_splits=args.repeats, test_size=args.test_fraction, random_state=args.seed
    )
    repeated = {"training_median": [], "extra_trees": [], "hist_gradient_boosting": []}
    timings = {name: [] for name in repeated}
    assignments = []
    for repeat, (train, test) in enumerate(splitter.split(X, y, groups)):
        test_groups = sorted(set(groups[test]))
        assignments.append(
            {
                "repeat": repeat,
                "train_groups": len(set(groups[train])),
                "test_groups": len(test_groups),
                "test_rows": len(test),
                "test_group_sha256": hashlib.sha256("\n".join(test_groups).encode()).hexdigest(),
            }
        )
        start = time.perf_counter()
        repeated["training_median"].append(
            metrics(y[test], np.full(len(test), statistics.median(y[train])))
        )
        timings["training_median"].append(time.perf_counter() - start)
        models = {
            "extra_trees": make_pipeline(
                SimpleImputer(strategy="median", add_indicator=True),
                ExtraTreesRegressor(
                    n_estimators=500,
                    min_samples_leaf=2,
                    max_features=0.8,
                    n_jobs=min(8, os.cpu_count() or 1),
                    random_state=args.seed + repeat,
                ),
            ),
            "hist_gradient_boosting": make_pipeline(
                SimpleImputer(strategy="median", add_indicator=True),
                HistGradientBoostingRegressor(
                    max_iter=300,
                    learning_rate=0.05,
                    max_leaf_nodes=15,
                    min_samples_leaf=15,
                    l2_regularization=0.5,
                    random_state=args.seed + repeat,
                ),
            ),
        }
        for name, model in models.items():
            start = time.perf_counter()
            model.fit(X[train], y[train])
            repeated[name].append(metrics(y[test], model.predict(X[test])))
            timings[name].append(time.perf_counter() - start)
        print(f"[{repeat + 1}/{args.repeats}] grouped ZIF {args.group_by} holdout complete", flush=True)
    report = {
        "schema_version": 1,
        "analysis": "external flexible-ZIF multi-gas MD benchmark",
        "source": {
            "path": str(args.input),
            "sha256": hashlib.sha256(source_bytes).hexdigest(),
            "doi": "10.5281/zenodo.6389957",
            "paper_doi": "10.1039/D2TA02624D",
            "frameworks": data["type"].nunique(),
            "rows": len(data),
            "gases": sorted(set(data["gas"].astype(str))),
            "target": "published logD",
        },
        "feature_contract": {
            "features": FEATURES,
            "gas_name_is_feature": False,
            "framework_identifier_is_feature": False,
            "excluded_dynamic_feature": "aperture2",
            "imputation": "training-split median plus missingness indicator",
        },
        "validation_design": {
            "method": f"repeated {args.group_by}-group holdout",
            "group_by": args.group_by,
            "repeats": args.repeats,
            "test_fraction_frameworks": args.test_fraction,
            "seed": args.seed,
            "assignments": assignments,
        },
        "metrics": {name: aggregate(values) for name, values in repeated.items()},
        "timing_seconds": {
            name: {"total": sum(values), "median_per_repeat": statistics.median(values)}
            for name, values in timings.items()
        },
        "interpretation_limits": [
            "The benchmark covers flexible SOD-topology ZIF variants, not arbitrary MOFs.",
            "The labels are classical MD results and inherit force-field assumptions.",
            (
                "Framework-group holdout tests new ZIF chemistry while retaining previously seen gas properties."
                if args.group_by == "framework"
                else "Gas-group holdout tests unseen gas properties while allowing previously seen frameworks."
            ),
        ],
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print(json.dumps({"output": str(args.output), "models": list(repeated)}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
