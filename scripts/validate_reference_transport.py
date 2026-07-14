#!/usr/bin/env python3
"""Validate aggregate transport values against traceable public references."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import subprocess
from datetime import datetime, timezone
from pathlib import Path
from typing import Any


def _finite_number(value: Any, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{name} must be numeric")
    number = float(value)
    if not math.isfinite(number):
        raise ValueError(f"{name} must be finite")
    return number


def validate_dataset(dataset: dict[str, Any]) -> list[dict[str, Any]]:
    if dataset.get("schema_version") != 1:
        raise ValueError("reference dataset schema_version must be 1")
    cases = dataset.get("cases")
    if not isinstance(cases, list) or not cases:
        raise ValueError("reference dataset requires cases")
    seen: set[str] = set()
    results: list[dict[str, Any]] = []
    for case in cases:
        case_id = case.get("case_id")
        if not isinstance(case_id, str) or not case_id or case_id in seen:
            raise ValueError("case_id values must be nonempty and unique")
        seen.add(case_id)
        if case.get("framework_mode") not in {"rigid", "restrained_flexible"}:
            raise ValueError(f"{case_id}: invalid framework_mode")
        source = case.get("source", {})
        if not all(isinstance(source.get(key), str) and source[key]
                   for key in ("citation", "doi", "url", "extraction")):
            raise ValueError(f"{case_id}: incomplete source provenance")
        checks = case.get("checks")
        if not isinstance(checks, list) or not checks:
            raise ValueError(f"{case_id}: checks are required")
        check_results = []
        for check in checks:
            candidate = _finite_number(check.get("candidate"), "candidate")
            reference = _finite_number(check.get("reference"), "reference")
            absolute_tolerance = _finite_number(
                check.get("absolute_tolerance", 0.0), "absolute_tolerance")
            relative_tolerance = _finite_number(
                check.get("relative_tolerance", 0.0), "relative_tolerance")
            if absolute_tolerance < 0.0 or relative_tolerance < 0.0:
                raise ValueError(f"{case_id}: tolerances cannot be negative")
            if absolute_tolerance == 0.0 and relative_tolerance == 0.0:
                raise ValueError(f"{case_id}: at least one tolerance is required")
            error = abs(candidate - reference)
            allowed = max(absolute_tolerance, relative_tolerance * abs(reference))
            check_results.append({
                "quantity": check.get("quantity"),
                "condition": check.get("condition"),
                "units": check.get("units"),
                "candidate": candidate,
                "reference": reference,
                "absolute_error": error,
                "allowed_absolute_error": allowed,
                "status": "passed" if error <= allowed else "failed",
            })
        results.append({
            "case_id": case_id,
            "material": case.get("material"),
            "framework_mode": case.get("framework_mode"),
            "mixture": case.get("mixture"),
            "temperature_K": case.get("temperature_K"),
            "comparison_kind": case.get("comparison_kind"),
            "source": source,
            "checks": check_results,
            "status": "passed" if all(
                item["status"] == "passed" for item in check_results) else "failed",
        })
    return results


def _git_commit(root: Path) -> str:
    return subprocess.check_output(
        ["git", "-C", str(root), "rev-parse", "HEAD"], text=True
    ).strip()


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("dataset", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    raw = args.dataset.read_bytes()
    dataset = json.loads(raw)
    cases = validate_dataset(dataset)
    root = Path(__file__).resolve().parents[1]
    report = {
        "schema_version": 1,
        "scope": "public_aggregate_transport_reference_validation",
        "git_commit": _git_commit(root),
        "generated_at_utc": datetime.now(timezone.utc).replace(
            microsecond=0).isoformat().replace("+00:00", "Z"),
        "dataset_sha256": hashlib.sha256(raw).hexdigest(),
        "cases": cases,
        "limitations": [
            "Aggregate published values do not replace engine-native trajectories.",
            "Digitized figure values carry the tolerance recorded in the dataset.",
            "Imported reference force fields are not relabeled as UFF+Greathouse.",
        ],
        "status": "passed" if all(case["status"] == "passed" for case in cases)
        else "failed",
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2) + "\n")
    return 0 if report["status"] == "passed" else 1


if __name__ == "__main__":
    raise SystemExit(main())
