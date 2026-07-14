#!/usr/bin/env python3
"""Evaluate condition-scoped diffusion-rate calibration without structure leakage."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import random
import statistics
from pathlib import Path


HISTORICAL_KAPPA = 0.5


def percentile(values: list[float], probability: float) -> float:
    ordered = sorted(values)
    position = (len(ordered) - 1) * probability
    lower = int(position)
    upper = min(lower + 1, len(ordered) - 1)
    return ordered[lower] + (ordered[upper] - ordered[lower]) * (position - lower)


def ranks(values: list[float]) -> list[float]:
    order = sorted(range(len(values)), key=values.__getitem__)
    result = [0.0] * len(values)
    start = 0
    while start < len(values):
        end = start + 1
        while end < len(values) and values[order[end]] == values[order[start]]:
            end += 1
        tied_rank = 0.5 * (start + end - 1) + 1.0
        for index in range(start, end):
            result[order[index]] = tied_rank
        start = end
    return result


def correlation(left: list[float], right: list[float]) -> float | None:
    if len(left) < 2:
        return None
    left_mean = statistics.fmean(left)
    right_mean = statistics.fmean(right)
    left_delta = [value - left_mean for value in left]
    right_delta = [value - right_mean for value in right]
    denominator = math.sqrt(
        sum(value * value for value in left_delta)
        * sum(value * value for value in right_delta)
    )
    if denominator == 0.0:
        return None
    return sum(a * b for a, b in zip(left_delta, right_delta)) / denominator


def summarize(rows: list[dict], predictions: list[float | None]) -> dict:
    errors = []
    predicted_logs = []
    reference_logs = []
    for row, prediction in zip(rows, predictions):
        if prediction is None:
            continue
        errors.append(prediction - row["reference_log10"])
        predicted_logs.append(prediction)
        reference_logs.append(row["reference_log10"])
    absolute = [abs(value) for value in errors]
    denominator = len(rows)
    return {
        "reference_positive_directions": denominator,
        "finite_prediction_directions": len(errors),
        "zero_or_failed_predictions": denominator - len(errors),
        "within_factor_2_count": sum(value <= math.log10(2.0) for value in absolute),
        "within_factor_2_fraction": (
            sum(value <= math.log10(2.0) for value in absolute) / denominator
        ),
        "within_factor_sqrt10_count": sum(value <= 0.5 for value in absolute),
        "within_factor_sqrt10_fraction": sum(value <= 0.5 for value in absolute) / denominator,
        "within_factor_10_count": sum(value <= 1.0 for value in absolute),
        "within_factor_10_fraction": sum(value <= 1.0 for value in absolute) / denominator,
        "median_absolute_log10_error": statistics.median(absolute),
        "median_factor_error": 10.0 ** statistics.median(absolute),
        "mean_absolute_log10_error": statistics.fmean(absolute),
        "rmse_log10": math.sqrt(statistics.fmean(value * value for value in errors)),
        "mean_signed_log10_bias": statistics.fmean(errors),
        "spearman_rank_correlation": correlation(ranks(predicted_logs), ranks(reference_logs)),
    }


def solve_linear(features: list[list[float]], targets: list[float]) -> list[float]:
    size = len(features[0])
    matrix = [
        [sum(row[i] * row[j] for row in features) for j in range(size)]
        + [sum(row[i] * target for row, target in zip(features, targets))]
        for i in range(size)
    ]
    for column in range(size):
        pivot = max(range(column, size), key=lambda index: abs(matrix[index][column]))
        if abs(matrix[pivot][column]) < 1.0e-14:
            raise ValueError("singular calibration fit")
        matrix[column], matrix[pivot] = matrix[pivot], matrix[column]
        divisor = matrix[column][column]
        matrix[column] = [value / divisor for value in matrix[column]]
        for row_index in range(size):
            if row_index == column:
                continue
            factor = matrix[row_index][column]
            matrix[row_index] = [
                value - factor * pivot_value
                for value, pivot_value in zip(matrix[row_index], matrix[column])
            ]
    return [matrix[index][-1] for index in range(size)]


def predict(model: str, rows: list[dict], train: list[int], test: list[int]) -> list[float | None]:
    eligible = [index for index in train if rows[index]["prediction_log10"] is not None]
    if model == "uncalibrated":
        return [rows[index]["prediction_log10"] for index in test]
    if model == "global_rate_multiplier":
        correction = statistics.fmean(
            rows[index]["reference_log10"] - rows[index]["prediction_log10"]
            for index in eligible
        )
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
    if model == "barrier_rate_diagnostic":
        coefficients = solve_linear(
            [[1.0, rows[index]["barrier_kj_mol"]] for index in eligible],
            [
                rows[index]["reference_log10"] - rows[index]["prediction_log10"]
                for index in eligible
            ],
        )
        return [
            None
            if rows[index]["prediction_log10"] is None
            else (
                rows[index]["prediction_log10"]
                + coefficients[0]
                + coefficients[1] * rows[index]["barrier_kj_mol"]
            )
            for index in test
        ]
    raise ValueError(f"unknown model {model}")


def aggregate(repeat_metrics: list[dict]) -> dict:
    result = {}
    for key in repeat_metrics[0]:
        values = [item[key] for item in repeat_metrics if item[key] is not None]
        result[key] = {
            "median": statistics.median(values),
            "percentile_2_5": percentile(values, 0.025),
            "percentile_97_5": percentile(values, 0.975),
        }
    return result


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--profile-output", required=True, type=Path)
    parser.add_argument("--folds", type=int, default=10)
    parser.add_argument("--repeats", type=int, default=100)
    parser.add_argument("--bootstrap", type=int, default=5000)
    parser.add_argument("--seed", type=int, default=12039)
    args = parser.parse_args()
    if args.folds < 2 or args.repeats < 1 or args.bootstrap < 1:
        parser.error("folds must be >=2 and repeats/bootstrap must be positive")

    input_bytes = args.input.read_bytes()
    source = json.loads(input_bytes)
    cases = {case["name"]: case for case in source["cases"]}
    rows = []
    for direction in source["directions"]:
        reference = direction["md_reference_cm2_s"]
        if reference is None or reference <= 0.0:
            continue
        prediction = direction["current_median_cm2_s"]
        axis_index = "abc".index(direction["axis"])
        barrier = cases[direction["structure"]]["predicted_breakthrough_kj_mol"][axis_index]
        rows.append(
            {
                "structure": direction["structure"],
                "axis": direction["axis"],
                "reference_log10": math.log10(reference),
                "prediction_log10": (
                    math.log10(prediction) if prediction is not None and prediction > 0.0 else None
                ),
                "barrier_kj_mol": barrier,
            }
        )

    structures = sorted({row["structure"] for row in rows})
    if args.folds > len(structures):
        parser.error("fold count exceeds the number of positive-reference structures")
    models = (
        "uncalibrated",
        "global_rate_multiplier",
        "affine_log_diagnostic",
        "barrier_rate_diagnostic",
    )
    repeated = {model: [] for model in models}
    leakage_violations = 0
    all_indices = list(range(len(rows)))
    for repeat in range(args.repeats):
        shuffled = structures.copy()
        random.Random(args.seed + repeat).shuffle(shuffled)
        assignment = {structure: index % args.folds for index, structure in enumerate(shuffled)}
        outputs = {model: [None] * len(rows) for model in models}
        for fold in range(args.folds):
            test = [
                index for index, row in enumerate(rows) if assignment[row["structure"]] == fold
            ]
            test_set = set(test)
            train = [index for index in all_indices if index not in test_set]
            train_structures = {rows[index]["structure"] for index in train}
            test_structures = {rows[index]["structure"] for index in test}
            leakage_violations += len(train_structures.intersection(test_structures))
            for model in models:
                values = predict(model, rows, train, test)
                for index, value in zip(test, values):
                    outputs[model][index] = value
        for model in models:
            repeated[model].append(summarize(rows, outputs[model]))

    eligible = [row for row in rows if row["prediction_log10"] is not None]
    correction = statistics.fmean(
        row["reference_log10"] - row["prediction_log10"] for row in eligible
    )
    multiplier = 10.0**correction
    absolute_kappa = HISTORICAL_KAPPA * multiplier

    by_structure = {
        structure: [row for row in eligible if row["structure"] == structure]
        for structure in sorted({row["structure"] for row in eligible})
    }
    bootstrap_rng = random.Random(args.seed + 1_000_000)
    bootstrap_multiplier = []
    bootstrap_structures = list(by_structure)
    for _ in range(args.bootstrap):
        sampled = [bootstrap_rng.choice(bootstrap_structures) for _ in bootstrap_structures]
        errors = [
            row["reference_log10"] - row["prediction_log10"]
            for structure in sampled
            for row in by_structure[structure]
        ]
        bootstrap_multiplier.append(10.0 ** statistics.fmean(errors))

    deployed_predictions = [
        None
        if row["prediction_log10"] is None
        else row["prediction_log10"] + correction
        for row in rows
    ]
    report = {
        "schema_version": 1,
        "analysis": "structure-grouped diffusion-rate calibration",
        "source": {
            "path": str(args.input),
            "sha256": hashlib.sha256(input_bytes).hexdigest(),
            "benchmark": source.get("benchmark"),
            "paper_doi": source.get("paper_doi"),
        },
        "validation_design": {
            "group": "IZA crystal structure; all available axes stay together",
            "folds": args.folds,
            "repeats": args.repeats,
            "seed": args.seed,
            "positive_reference_directions": len(rows),
            "structures": len(structures),
            "finite_training_eligible_directions": len(eligible),
            "zero_or_failed_predictions": len(rows) - len(eligible),
            "group_leakage_violations": leakage_violations,
        },
        "cross_validated_metrics": {model: aggregate(repeated[model]) for model in models},
        "selected_model": {
            "id": "global_rate_multiplier",
            "reason": (
                "single physically interpretable parameter; higher-capacity diagnostics do not "
                "justify their transfer risk"
            ),
            "full_data_fit_is_not_holdout_evidence": True,
            "full_data_log10_correction": correction,
            "relative_rate_multiplier": multiplier,
            "historical_transmission_coefficient": HISTORICAL_KAPPA,
            "absolute_transmission_coefficient": absolute_kappa,
            "structure_bootstrap_95_interval_relative_multiplier": [
                percentile(bootstrap_multiplier, 0.025),
                percentile(bootstrap_multiplier, 0.975),
            ],
            "structure_bootstrap_samples": args.bootstrap,
            "full_data_resubstitution_diagnostic": summarize(rows, deployed_predictions),
        },
        "interpretation_limits": [
            "Grouped cross-validation predicts withheld crystals but reuses one public benchmark; it is not an external blind benchmark.",
            "The MD target is a same-force-field computational reference, not experimental ground truth.",
            "A global rate multiplier cannot change topology, rank ordering, or zero/nonzero classification.",
            "The fitted profile is validated only for CH4 in rigid all-silica zeolites at 500 K under the source benchmark conditions.",
        ],
    }
    profile = {
        "schema_version": 1,
        "profile_id": "tutrast-2019-ch4-rigid-all-silica-500k-global-kappa-v1",
        "status": "condition_scoped_cross_validated",
        "runtime_option": "--transmission-coefficient",
        "historical_transmission_coefficient": HISTORICAL_KAPPA,
        "relative_rate_multiplier": multiplier,
        "absolute_transmission_coefficient": absolute_kappa,
        "structure_bootstrap_95_interval_absolute_coefficient": [
            HISTORICAL_KAPPA * percentile(bootstrap_multiplier, 0.025),
            HISTORICAL_KAPPA * percentile(bootstrap_multiplier, 0.975),
        ],
        "estimator": "geometric mean of MD/current D on finite MD-positive training directions",
        "validation": report["validation_design"],
        "source": report["source"],
        "applicability": {
            "guest": "CH4",
            "host": "rigid all-silica IZA zeolite",
            "temperature_K": 500,
            "force_field": "UFF framework + united-atom TraPPE CH4, Lorentz-Berthelot mixing",
            "validated_for_mofs": False,
            "validated_for_other_gases": False,
            "validated_for_other_temperatures": False,
            "validated_for_flexible_hosts": False,
            "validated_for_mixtures_or_finite_loading": False,
        },
        "auto_apply": False,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.profile_output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    args.profile_output.write_text(
        json.dumps(profile, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    print(json.dumps({"report": str(args.output), "profile": str(args.profile_output), **report["selected_model"]}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
