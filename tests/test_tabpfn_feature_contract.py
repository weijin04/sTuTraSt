#!/usr/bin/env python3
"""Test TabPFN feature construction and grouped splitting without ML dependencies."""

from __future__ import annotations

import importlib.util
import math
import sys
from pathlib import Path


def require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def main() -> int:
    script = Path(sys.argv[1]).resolve()
    sys.path.insert(0, str(script.parent))
    spec = importlib.util.spec_from_file_location("evaluate_tabpfn_residual", script)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    cases = []
    directions = []
    for index, structure in enumerate(("AAA", "BBB", "CCC", "DDD")):
        predicted = [1.0e-7 * (index + 1), 2.0e-7 * (index + 1), 0.0]
        cases.append(
            {
                "name": structure,
                "predicted_median_cm2_s": predicted,
                "predicted_breakthrough_kj_mol": [5.0 + index, 6.0 + index, 30.0],
            }
        )
        for axis, prediction in zip("abc", predicted):
            directions.append(
                {
                    "structure": structure,
                    "axis": axis,
                    "md_reference_cm2_s": 0.5e-7 * (index + 1),
                    "current_median_cm2_s": prediction,
                }
            )
    rows = module.build_rows({"cases": cases, "directions": directions})
    require(len(rows) == 12, "positive-reference rows were dropped")
    require(sum(row["features"] is None for row in rows) == 4, "zero handling")
    require(len(rows[0]["features"]) == len(module.FEATURE_NAMES), "feature length")
    require("structure" not in module.FEATURE_NAMES, "structure identifier leaked")
    require("reference" not in " ".join(module.FEATURE_NAMES).lower(), "reference leaked")
    require(
        math.isclose(rows[0]["target_residual_log10"], math.log10(0.5)),
        "residual target",
    )
    assignments, violations = module.grouped_assignments(rows, folds=2, repeats=3, seed=17)
    require(violations == 0, "group leakage")
    for assignment in assignments:
        for structure in ("AAA", "BBB", "CCC", "DDD"):
            folds = {assignment[row["structure"]] for row in rows if row["structure"] == structure}
            require(len(folds) == 1, "axes split across folds")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
