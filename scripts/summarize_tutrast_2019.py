#!/usr/bin/env python3
"""Derive strict and paper-style statistics from a TuTraSt 2019 report."""

from __future__ import annotations

import argparse
import json
import math
import random
import statistics
from pathlib import Path


def tied_ranks(values: list[float]) -> list[float]:
    order = sorted(range(len(values)), key=values.__getitem__)
    ranks = [0.0] * len(values)
    start = 0
    while start < len(order):
        stop = start + 1
        while stop < len(order) and values[order[stop]] == values[order[start]]:
            stop += 1
        rank = (start + stop - 1) / 2.0 + 1.0
        for index in range(start, stop):
            ranks[order[index]] = rank
        start = stop
    return ranks


def spearman(first: list[float], second: list[float]) -> float:
    first_ranks = tied_ranks(first)
    second_ranks = tied_ranks(second)
    first_mean = statistics.fmean(first_ranks)
    second_mean = statistics.fmean(second_ranks)
    covariance = sum(
        (left - first_mean) * (right - second_mean)
        for left, right in zip(first_ranks, second_ranks)
    )
    denominator = math.sqrt(
        sum((value - first_mean) ** 2 for value in first_ranks)
        * sum((value - second_mean) ** 2 for value in second_ranks)
    )
    return covariance / denominator


def strict_accuracy(cases: list[dict]) -> float:
    accepted = 0
    total = 0
    for case in cases:
        for prediction, reference in zip(
            case["predicted_median_cm2_s"], case["md_reference_cm2_s"]
        ):
            if reference > 0.0:
                total += 1
                accepted += prediction > 0.0 and abs(math.log10(prediction / reference)) <= 1.0
    return accepted / total


def percentile(sorted_values: list[float], probability: float) -> float:
    index = round(probability * (len(sorted_values) - 1))
    return sorted_values[index]


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("report", type=Path)
    parser.add_argument("--bootstrap-samples", type=int, default=20_000)
    parser.add_argument("--bootstrap-seed", type=int, default=20_260_715)
    args = parser.parse_args()

    report = json.loads(args.report.read_text(encoding="utf-8"))
    valid_cases = [
        case
        for case in report["cases"]
        if all(value is not None and math.isfinite(value) for value in case["md_reference_cm2_s"])
    ]

    predictions = []
    references = []
    accepted_positive = 0
    md_positive = 0
    conservative_accepted = 0
    paper_zero_upper_accepted = 0
    outliers = []
    for case in valid_cases:
        for axis, prediction, reference in zip(
            "abc", case["predicted_median_cm2_s"], case["md_reference_cm2_s"]
        ):
            if reference > 0.0:
                md_positive += 1
                accepted = (
                    prediction > 0.0
                    and abs(math.log10(prediction / reference)) <= 1.0
                )
                accepted_positive += accepted
                conservative_accepted += accepted
                paper_zero_upper_accepted += accepted
                if prediction > 0.0:
                    predictions.append(prediction)
                    references.append(reference)
                if not accepted:
                    outliers.append(
                        {
                            "structure": case["name"],
                            "axis": axis,
                            "prediction_cm2_s": prediction,
                            "md_cm2_s": reference,
                            "log10_ratio": (
                                math.log10(prediction / reference)
                                if prediction > 0.0
                                else None
                            ),
                        }
                    )
            else:
                conservative_accepted += prediction == 0.0
                paper_zero_upper_accepted += 1

    rng = random.Random(args.bootstrap_seed)
    bootstrap = sorted(
        strict_accuracy([rng.choice(valid_cases) for _ in valid_cases])
        for _ in range(args.bootstrap_samples)
    )
    log_errors = [
        math.log10(prediction / reference)
        for prediction, reference in zip(predictions, references)
    ]
    summary = {
        "report": str(args.report),
        "valid_structures": len(valid_cases),
        "valid_directions": len(valid_cases) * 3,
        "md_positive_directions": md_positive,
        "md_positive_within_factor_10": accepted_positive,
        "strict_accuracy": accepted_positive / md_positive,
        "structure_bootstrap": {
            "samples": args.bootstrap_samples,
            "seed": args.bootstrap_seed,
            "confidence_interval_95_percent": [
                percentile(bootstrap, 0.025),
                percentile(bootstrap, 0.975),
            ],
        },
        "finite_prediction_directions": len(predictions),
        "mean_signed_log10_bias": statistics.fmean(log_errors),
        "population_log10_standard_deviation": statistics.pstdev(log_errors),
        "spearman_rank_correlation": spearman(predictions, references),
        "conservative_all_direction_accuracy": conservative_accepted
        / (len(valid_cases) * 3),
        "paper_zero_censoring_upper_bound_accuracy": paper_zero_upper_accepted
        / (len(valid_cases) * 3),
        "outliers_or_zero_misses": outliers,
    }
    print(json.dumps(summary, indent=2) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
