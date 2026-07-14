#!/usr/bin/env python3
"""Focused regression test for structure-grouped rate calibration."""

from __future__ import annotations

import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path


def require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def main() -> int:
    evaluator = Path(sys.argv[1]).resolve()
    structures = ("AAA", "BBB", "CCC", "DDD")
    cases = [
        {
            "name": structure,
            "predicted_breakthrough_kj_mol": [5.0, 6.0, 7.0],
        }
        for structure in structures
    ]
    directions = []
    for index, structure in enumerate(structures):
        for axis_index, axis in enumerate("ab"):
            reference = 1.0e-7 * (index + 1) * (axis_index + 1)
            prediction = 2.0 * reference
            directions.append(
                {
                    "structure": structure,
                    "axis": axis,
                    "md_reference_cm2_s": reference,
                    "current_median_cm2_s": prediction,
                }
            )
    directions[-1]["current_median_cm2_s"] = 0.0
    source = {
        "benchmark": "synthetic exact factor-two bias",
        "paper_doi": None,
        "cases": cases,
        "directions": directions,
    }
    with tempfile.TemporaryDirectory(prefix="stutrast-calibration-test-") as directory:
        root = Path(directory)
        input_path = root / "input.json"
        output_path = root / "output.json"
        profile_path = root / "profile.json"
        input_path.write_text(json.dumps(source), encoding="utf-8")
        subprocess.run(
            [
                sys.executable,
                str(evaluator),
                "--input",
                str(input_path),
                "--output",
                str(output_path),
                "--profile-output",
                str(profile_path),
                "--folds",
                "2",
                "--repeats",
                "4",
                "--bootstrap",
                "100",
                "--seed",
                "17",
            ],
            check=True,
            stdout=subprocess.DEVNULL,
        )
        report = json.loads(output_path.read_text(encoding="utf-8"))
        profile = json.loads(profile_path.read_text(encoding="utf-8"))
        require(report["validation_design"]["group_leakage_violations"] == 0, "leakage")
        require(report["validation_design"]["zero_or_failed_predictions"] == 1, "zero count")
        require(math.isclose(profile["relative_rate_multiplier"], 0.5), "multiplier")
        require(math.isclose(profile["absolute_transmission_coefficient"], 0.25), "kappa")
        calibrated = report["cross_validated_metrics"]["global_rate_multiplier"]
        require(
            math.isclose(
                calibrated["mean_signed_log10_bias"]["median"], 0.0, abs_tol=1.0e-14
            ),
            "held-out bias was not removed",
        )
        require(
            calibrated["zero_or_failed_predictions"]["median"] == 1,
            "calibration repaired a zero prediction",
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
