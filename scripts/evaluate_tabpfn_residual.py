#!/usr/bin/env python3
"""Research-only TabPFN residual evaluation with crystal-grouped validation."""

from __future__ import annotations

import argparse
import gc
import hashlib
import importlib.metadata
import json
import math
import os
import random
import statistics
import sys
import time
from pathlib import Path

from evaluate_rate_calibration import aggregate, solve_linear, summarize


FEATURE_NAMES = (
    "log10_D_tutrast",
    "breakthrough_kj_mol",
    "axis",
    "structure_mean_log10_D",
    "structure_min_log10_D",
    "structure_max_log10_D",
    "direction_minus_structure_mean_log10_D",
    "structure_min_breakthrough_kj_mol",
    "structure_max_breakthrough_kj_mol",
    "structure_breakthrough_range_kj_mol",
    "direction_minus_structure_mean_breakthrough_kj_mol",
    "structure_positive_direction_count",
)
AXIS_FEATURE_INDEX = FEATURE_NAMES.index("axis")
LICENSE_NOTICE = (
    "TabPFN-3 License v1.0 permits non-commercial research/internal evaluation "
    "and prohibits production or commercial use of the model and its outputs."
)


def build_rows(source: dict) -> list[dict]:
    """Build reference-positive rows without using reference-derived features."""
    cases = {case["name"]: case for case in source["cases"]}
    rows = []
    for direction in source["directions"]:
        reference = direction["md_reference_cm2_s"]
        if reference is None or not math.isfinite(reference) or reference <= 0.0:
            continue
        prediction = direction["current_median_cm2_s"]
        prediction_log = (
            math.log10(prediction)
            if prediction is not None and math.isfinite(prediction) and prediction > 0.0
            else None
        )
        case = cases[direction["structure"]]
        diffusion_logs = [
            math.log10(value)
            for value in case["predicted_median_cm2_s"]
            if value is not None and math.isfinite(value) and value > 0.0
        ]
        barriers = [
            value
            for value in case["predicted_breakthrough_kj_mol"]
            if value is not None and math.isfinite(value)
        ]
        axis_index = "abc".index(direction["axis"])
        barrier = case["predicted_breakthrough_kj_mol"][axis_index]
        features = None
        if prediction_log is not None and diffusion_logs and barriers and barrier is not None:
            mean_log = statistics.fmean(diffusion_logs)
            mean_barrier = statistics.fmean(barriers)
            features = [
                prediction_log,
                barrier,
                axis_index,
                mean_log,
                min(diffusion_logs),
                max(diffusion_logs),
                prediction_log - mean_log,
                min(barriers),
                max(barriers),
                max(barriers) - min(barriers),
                barrier - mean_barrier,
                len(diffusion_logs),
            ]
        rows.append(
            {
                "structure": direction["structure"],
                "axis": direction["axis"],
                "reference_log10": math.log10(reference),
                "prediction_log10": prediction_log,
                "target_residual_log10": (
                    math.log10(reference) - prediction_log
                    if prediction_log is not None
                    else None
                ),
                "features": features,
            }
        )
    return rows


def grouped_assignments(
    rows: list[dict], folds: int, repeats: int, seed: int
) -> tuple[list[dict[str, int]], int]:
    structures = sorted({row["structure"] for row in rows})
    if folds > len(structures):
        raise ValueError("fold count exceeds the number of positive-reference structures")
    assignments = []
    leakage_violations = 0
    for repeat in range(repeats):
        shuffled = structures.copy()
        random.Random(seed + repeat).shuffle(shuffled)
        assignment = {structure: index % folds for index, structure in enumerate(shuffled)}
        assignments.append(assignment)
        for fold in range(folds):
            train = {structure for structure in structures if assignment[structure] != fold}
            test = {structure for structure in structures if assignment[structure] == fold}
            leakage_violations += len(train.intersection(test))
    return assignments, leakage_violations


def baseline_prediction(
    model: str, rows: list[dict], train: list[int], test: list[int]
) -> list[float | None]:
    eligible = [index for index in train if rows[index]["prediction_log10"] is not None]
    if model == "uncalibrated":
        return [rows[index]["prediction_log10"] for index in test]
    if model == "global_rate_multiplier":
        correction = statistics.fmean(rows[index]["target_residual_log10"] for index in eligible)
        return [
            None
            if rows[index]["prediction_log10"] is None
            else rows[index]["prediction_log10"] + correction
            for index in test
        ]
    if model == "affine_log_diagnostic":
        coefficients = solve_linear(
            [[1.0, rows[index]["prediction_log10"]] for index in eligible],
            [rows[index]["reference_log10"] for index in eligible],
        )
        return [
            None
            if rows[index]["prediction_log10"] is None
            else coefficients[0] + coefficients[1] * rows[index]["prediction_log10"]
            for index in test
        ]
    raise ValueError(f"unknown baseline {model}")


def split_indices(rows: list[dict], assignment: dict[str, int], fold: int) -> tuple[list[int], list[int]]:
    test = [index for index, row in enumerate(rows) if assignment[row["structure"]] == fold]
    train = [index for index, row in enumerate(rows) if assignment[row["structure"]] != fold]
    return train, test


def prepare_feature_matrices(
    rows: list[dict],
    train: list[int],
    test: list[int],
    external_features: dict[str, dict[str, float | None]] | None,
    external_feature_names: list[str],
    max_external_features: int,
):
    """Select and impute external features using training structures only."""
    import numpy as np

    if external_features is None:
        return (
            np.asarray([rows[index]["features"] for index in train], dtype=np.float64),
            np.asarray([rows[index]["features"] for index in test], dtype=np.float64),
            [],
        )
    residuals_by_structure = {}
    for index in train:
        residuals_by_structure.setdefault(rows[index]["structure"], []).append(
            rows[index]["target_residual_log10"]
        )
    structure_targets = {
        structure: statistics.fmean(values)
        for structure, values in residuals_by_structure.items()
    }
    scored = []
    for name in external_feature_names:
        pairs = [
            (features.get(name), structure_targets[structure])
            for structure, features in external_features.items()
            if structure in structure_targets
        ]
        pairs = [
            (float(value), target)
            for value, target in pairs
            if value is not None and math.isfinite(value)
        ]
        if len(pairs) < 10:
            continue
        values = np.asarray([pair[0] for pair in pairs], dtype=np.float64)
        targets = np.asarray([pair[1] for pair in pairs], dtype=np.float64)
        if np.std(values) <= 1e-12 or np.std(targets) <= 1e-12:
            continue
        correlation = float(np.corrcoef(values, targets)[0, 1])
        if math.isfinite(correlation):
            scored.append((abs(correlation), name))
    selected = [name for _, name in sorted(scored, key=lambda item: (-item[0], item[1]))]
    selected = selected[:max_external_features]
    train_structures = {rows[index]["structure"] for index in train}
    medians = {}
    for name in selected:
        values = [
            features.get(name)
            for structure, features in external_features.items()
            if structure in train_structures
        ]
        values = [float(value) for value in values if value is not None and math.isfinite(value)]
        medians[name] = statistics.median(values)

    def vector(index: int) -> list[float]:
        structure_values = external_features.get(rows[index]["structure"], {})
        result = list(rows[index]["features"])
        for name in selected:
            value = structure_values.get(name)
            missing = value is None or not math.isfinite(value)
            result.extend((medians[name] if missing else float(value), float(missing)))
        return result

    return (
        np.asarray([vector(index) for index in train], dtype=np.float64),
        np.asarray([vector(index) for index in test], dtype=np.float64),
        selected,
    )


def evaluate_baselines(
    rows: list[dict], assignments: list[dict[str, int]], folds: int
) -> dict[str, list[dict]]:
    models = ("uncalibrated", "global_rate_multiplier", "affine_log_diagnostic")
    repeated = {model: [] for model in models}
    for assignment in assignments:
        outputs = {model: [None] * len(rows) for model in models}
        for fold in range(folds):
            train, test = split_indices(rows, assignment, fold)
            for model in models:
                predictions = baseline_prediction(model, rows, train, test)
                for index, value in zip(test, predictions):
                    outputs[model][index] = value
        for model in models:
            repeated[model].append(summarize(rows, outputs[model]))
    return repeated


def evaluate_checkpoint(
    *,
    checkpoint: Path,
    rows: list[dict],
    assignments: list[dict[str, int]],
    folds: int,
    seed: int,
    device: str,
    n_estimators: int,
    external_features: dict[str, dict[str, float | None]] | None = None,
    external_feature_names: list[str] | None = None,
    max_external_features: int = 24,
) -> tuple[list[dict], dict, dict]:
    try:
        import numpy as np
        import torch
        from tabpfn import TabPFNRegressor
    except ImportError as error:
        raise RuntimeError(
            "TabPFN evaluation requires an isolated environment containing "
            "tabpfn, torch, numpy and scikit-learn"
        ) from error

    repeat_metrics = []
    fit_seconds = []
    predict_seconds = []
    selection_counts = {}
    for repeat, assignment in enumerate(assignments):
        outputs = [None] * len(rows)
        for fold in range(folds):
            train, test = split_indices(rows, assignment, fold)
            train = [index for index in train if rows[index]["features"] is not None]
            predictable_test = [index for index in test if rows[index]["features"] is not None]
            X_train, X_test, selected = prepare_feature_matrices(
                rows,
                train,
                predictable_test,
                external_features,
                external_feature_names or [],
                max_external_features,
            )
            for name in selected:
                selection_counts[name] = selection_counts.get(name, 0) + 1
            y_train = np.asarray(
                [rows[index]["target_residual_log10"] for index in train], dtype=np.float64
            )
            model = TabPFNRegressor(
                model_path=checkpoint,
                device=device,
                n_estimators=n_estimators,
                categorical_features_indices=[AXIS_FEATURE_INDEX],
                random_state=seed + repeat * folds + fold,
                show_progress_bar=False,
            )
            start = time.perf_counter()
            model.fit(X_train, y_train)
            fit_seconds.append(time.perf_counter() - start)
            start = time.perf_counter()
            residuals = model.predict(X_test)
            predict_seconds.append(time.perf_counter() - start)
            for index, residual in zip(predictable_test, residuals):
                outputs[index] = rows[index]["prediction_log10"] + float(residual)
            del model
            gc.collect()
            if device == "mps" and torch.backends.mps.is_available():
                torch.mps.empty_cache()
        repeat_metrics.append(summarize(rows, outputs))
    timing = {
        "fits": len(fit_seconds),
        "total_fit_seconds": sum(fit_seconds),
        "median_fit_seconds": statistics.median(fit_seconds),
        "total_predict_seconds": sum(predict_seconds),
        "median_predict_seconds": statistics.median(predict_seconds),
    }
    feature_selection = {
        "fit_count": len(fit_seconds),
        "max_external_features_per_fold": max_external_features if external_features else 0,
        "selection_frequencies": dict(
            sorted(selection_counts.items(), key=lambda item: (-item[1], item[0]))
        ),
        "selection_target": "training-structure mean residual only",
        "imputation": "training-structure median plus a missingness indicator",
    }
    return repeat_metrics, timing, feature_selection


def evaluate_classical_geometry(
    *,
    rows: list[dict],
    assignments: list[dict[str, int]],
    folds: int,
    seed: int,
    external_features: dict[str, dict[str, float | None]],
    external_feature_names: list[str],
    max_external_features: int,
) -> tuple[dict[str, list[dict]], dict]:
    from sklearn.ensemble import ExtraTreesRegressor, HistGradientBoostingRegressor

    repeated = {"extra_trees_geometry_residual": [], "hist_gradient_boosting_geometry_residual": []}
    timings = {name: [] for name in repeated}
    selection_counts = {}
    for repeat, assignment in enumerate(assignments):
        outputs = {name: [None] * len(rows) for name in repeated}
        for fold in range(folds):
            train, test = split_indices(rows, assignment, fold)
            train = [index for index in train if rows[index]["features"] is not None]
            predictable_test = [index for index in test if rows[index]["features"] is not None]
            X_train, X_test, selected = prepare_feature_matrices(
                rows,
                train,
                predictable_test,
                external_features,
                external_feature_names,
                max_external_features,
            )
            for name in selected:
                selection_counts[name] = selection_counts.get(name, 0) + 1
            y_train = [rows[index]["target_residual_log10"] for index in train]
            models = {
                "extra_trees_geometry_residual": ExtraTreesRegressor(
                    n_estimators=500,
                    min_samples_leaf=3,
                    max_features=0.7,
                    n_jobs=min(8, os.cpu_count() or 1),
                    random_state=seed + repeat * folds + fold,
                ),
                "hist_gradient_boosting_geometry_residual": HistGradientBoostingRegressor(
                    max_iter=300,
                    learning_rate=0.03,
                    max_leaf_nodes=15,
                    min_samples_leaf=15,
                    l2_regularization=0.5,
                    random_state=seed + repeat * folds + fold,
                ),
            }
            for name, model in models.items():
                start = time.perf_counter()
                model.fit(X_train, y_train)
                residuals = model.predict(X_test)
                timings[name].append(time.perf_counter() - start)
                for index, residual in zip(predictable_test, residuals):
                    outputs[name][index] = rows[index]["prediction_log10"] + float(residual)
        for name in repeated:
            repeated[name].append(summarize(rows, outputs[name]))
    audit = {
        "timing_seconds": {
            name: {"total": sum(values), "median_fit_predict": statistics.median(values)}
            for name, values in timings.items()
        },
        "hyperparameters_predeclared_without_outer_tuning": True,
        "selection_frequencies": dict(
            sorted(selection_counts.items(), key=lambda item: (-item[1], item[0]))
        ),
    }
    return repeated, audit


def parse_checkpoint(value: str) -> tuple[str, Path]:
    if "=" not in value:
        raise argparse.ArgumentTypeError("checkpoint must use LABEL=/path/to/model.ckpt")
    label, path = value.split("=", 1)
    if not label or not path:
        raise argparse.ArgumentTypeError("checkpoint must use LABEL=/path/to/model.ckpt")
    return label, Path(path)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument(
        "--checkpoint",
        action="append",
        required=True,
        type=parse_checkpoint,
        help="Repeatable LABEL=/path/to/model.ckpt; weights remain external",
    )
    parser.add_argument("--folds", type=int, default=5)
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--seed", type=int, default=12039)
    parser.add_argument("--device", choices=("auto", "cpu", "mps", "cuda"), default="auto")
    parser.add_argument("--n-estimators", type=int, default=1)
    parser.add_argument(
        "--structure-features",
        type=Path,
        action="append",
        help="Repeatable structure-level Zeo++/molSimplify/embedding report",
    )
    parser.add_argument("--max-external-features", type=int, default=24)
    args = parser.parse_args()
    if (
        args.folds < 2
        or args.repeats < 1
        or args.n_estimators < 1
        or args.max_external_features < 1
    ):
        parser.error("folds must be >=2 and repeats/n-estimators must be positive")
    labels = [label for label, _ in args.checkpoint]
    if len(labels) != len(set(labels)):
        parser.error("checkpoint labels must be unique")
    for label, checkpoint in args.checkpoint:
        if not checkpoint.is_file():
            parser.error(f"checkpoint not found for {label}: {checkpoint}")

    source_bytes = args.input.read_bytes()
    source = json.loads(source_bytes)
    rows = build_rows(source)
    assignments, leakage_violations = grouped_assignments(
        rows, args.folds, args.repeats, args.seed
    )
    baselines = evaluate_baselines(rows, assignments, args.folds)
    repeated_metrics = dict(baselines)
    metrics = {model: aggregate(values) for model, values in baselines.items()}
    checkpoints = {}
    external_features = None
    external_feature_names = []
    external_sources = []
    classical_geometry = None
    if args.structure_features:
        external_features = {}
        for feature_path in args.structure_features:
            external_bytes = feature_path.read_bytes()
            external_report = json.loads(external_bytes)
            names = external_report["feature_names"]
            overlap = set(external_feature_names).intersection(names)
            if overlap:
                parser.error(f"duplicate external feature names in {feature_path}: {sorted(overlap)[:3]}")
            external_feature_names.extend(names)
            for item in external_report["structures"]:
                external_features.setdefault(item["structure"], {}).update(
                    item.get("features", {})
                )
            external_sources.append(
                {
                    "path": str(feature_path),
                    "sha256": hashlib.sha256(external_bytes).hexdigest(),
                    "candidate_feature_count": len(names),
                }
            )
        classical_values, classical_geometry = evaluate_classical_geometry(
            rows=rows,
            assignments=assignments,
            folds=args.folds,
            seed=args.seed,
            external_features=external_features,
            external_feature_names=external_feature_names,
            max_external_features=args.max_external_features,
        )
        for model_id, values in classical_values.items():
            repeated_metrics[model_id] = values
            metrics[model_id] = aggregate(values)
    for label, checkpoint in args.checkpoint:
        variants = [("", None)]
        if external_features is not None:
            variants.append(("_geometry", external_features))
        checkpoint_results = {}
        for suffix, variant_features in variants:
            model_id = f"tabpfn_{label}{suffix}_residual"
            print(f"evaluating {model_id}: {checkpoint}", flush=True)
            values, timing, feature_selection = evaluate_checkpoint(
                checkpoint=checkpoint,
                rows=rows,
                assignments=assignments,
                folds=args.folds,
                seed=args.seed,
                device=args.device,
                n_estimators=args.n_estimators,
                external_features=variant_features,
                external_feature_names=external_feature_names,
                max_external_features=args.max_external_features,
            )
            repeated_metrics[model_id] = values
            metrics[model_id] = aggregate(values)
            checkpoint_results["geometry" if suffix else "base"] = {
                "timing": timing,
                "feature_selection": feature_selection,
            }
        checkpoints[label] = {
            "path": str(checkpoint),
            "sha256": hashlib.sha256(checkpoint.read_bytes()).hexdigest(),
            "size_bytes": checkpoint.stat().st_size,
            "evaluations": checkpoint_results,
        }

    paired_comparisons = {}
    for model_id in repeated_metrics:
        if model_id in baselines:
            continue
        for baseline in ("global_rate_multiplier", "affine_log_diagnostic"):
            paired_comparisons[f"{model_id}_minus_{baseline}"] = aggregate(
                [
                    {
                        key: model_repeat[key] - baseline_repeat[key]
                        for key in (
                            "within_factor_2_fraction",
                            "within_factor_sqrt10_fraction",
                            "within_factor_10_fraction",
                            "median_factor_error",
                            "mean_absolute_log10_error",
                            "rmse_log10",
                            "mean_signed_log10_bias",
                            "spearman_rank_correlation",
                        )
                    }
                    for model_repeat, baseline_repeat in zip(
                        repeated_metrics[model_id], repeated_metrics[baseline]
                    )
                ]
            )

    report = {
        "schema_version": 1,
        "status": "noncommercial_nonproduction_research_evaluation",
        "analysis": "TabPFN-v3 residual correction over TuTraSt physical predictions",
        "license": {
            "name": "TabPFN-3 License v1.0",
            "notice": LICENSE_NOTICE,
            "production_use_allowed": False,
            "commercial_use_allowed": False,
            "weights_committed": False,
            "raw_predictions_committed": False,
        },
        "source": {
            "path": str(args.input),
            "sha256": hashlib.sha256(source_bytes).hexdigest(),
            "benchmark": source.get("benchmark"),
            "paper_doi": source.get("paper_doi"),
        },
        "external_feature_sources": external_sources,
        "classical_external_feature_models": classical_geometry,
        "runtime": {
            "python": sys.version.split()[0],
            "tabpfn": importlib.metadata.version("tabpfn"),
            "device_requested": args.device,
            "n_estimators": args.n_estimators,
        },
        "feature_contract": {
            "target": "log10(D_MD) - log10(D_TuTraSt)",
            "prediction": "log10(D_TuTraSt) + predicted residual",
            "base_features": list(FEATURE_NAMES),
            "external_candidate_features": external_feature_names,
            "external_feature_selection": (
                "top absolute Pearson correlation with structure-mean residual, "
                "fitted independently inside each training fold"
                if external_features is not None
                else None
            ),
            "max_external_features_per_fold": (
                args.max_external_features if external_features is not None else 0
            ),
            "categorical_feature_indices": [AXIS_FEATURE_INDEX],
            "structure_identifier_is_feature": False,
            "reference_derived_features": False,
            "preprocessing": (
                "base: TabPFN native; external: training-fold median imputation, "
                "missingness indicator, and training-fold feature selection"
            ),
        },
        "validation_design": {
            "group": "IZA crystal; all axes stay together",
            "folds": args.folds,
            "repeats": args.repeats,
            "seed": args.seed,
            "positive_reference_directions": len(rows),
            "finite_model_eligible_directions": sum(
                row["features"] is not None for row in rows
            ),
            "zero_or_failed_predictions": sum(row["features"] is None for row in rows),
            "structures": len({row["structure"] for row in rows}),
            "group_leakage_violations": leakage_violations,
            "split_assignments": assignments,
        },
        "checkpoints": checkpoints,
        "cross_validated_metrics": metrics,
        "paired_outer_repeat_differences": {
            "definition": "TabPFN metric minus baseline metric on the identical outer repeat",
            "higher_is_better": [
                "within_factor_2_fraction",
                "within_factor_sqrt10_fraction",
                "within_factor_10_fraction",
                "spearman_rank_correlation",
            ],
            "lower_is_better": [
                "median_factor_error",
                "mean_absolute_log10_error",
                "rmse_log10",
                "absolute mean_signed_log10_bias",
            ],
            "comparisons": paired_comparisons,
        },
        "interpretation_limits": [
            "This is grouped cross-validation on one public benchmark, not an external blind test.",
            "The MD target shares the force field and is not experimental ground truth.",
            "TabPFN-v3 and its outputs are restricted to non-commercial, non-production use under the supplied license.",
            "Residual regression cannot repair zero TuTraSt predictions; those remain failed directions.",
            "The benchmark validates only CH4 in rigid all-silica zeolites at 500 K.",
        ],
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({"output": str(args.output), "models": list(metrics)}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
