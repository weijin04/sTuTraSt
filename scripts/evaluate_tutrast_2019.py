#!/usr/bin/env python3
"""Evaluate legacy sTuTraSt against the published 2019 methane/zeolite data."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import statistics
import subprocess
import tempfile
import time
from pathlib import Path


AXES = ("a", "b", "c")
DATASET_ARCHIVE_MD5 = "d63ad75faf11376781bcdc3468b924b9"
DATASET_RECORD = "https://archive.materialscloud.org/records/bj9ac-bn156"
PAPER_DOI = "10.1021/acs.jctc.8b01255"


def read_rows(path: Path) -> list[list[float]]:
    rows = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.strip():
            row = [float(value) for value in line.split()]
            if len(row) != 3:
                raise ValueError(f"expected three columns in {path}: {line!r}")
            rows.append(row)
    return rows


def input_text(temperature: int, steps: int, runs: int) -> str:
    return "\n".join(
        (
            "2           % Energy unit: kcal/mol",
            "1           % Number of temperatures",
            f"{temperature:<12d}% Temperature [K]",
            "1           % Run kMC",
            "0           % Plot MSD",
            f"{steps:<12d}% Number of kMC steps",
            "100         % Print trajectory every n steps",
            f"{runs:<12d}% Number of kMC simulations for averaging",
            "1           % Number of particles",
            "1           % Particles given per tunnel",
            "1.6043e-2   % Methane mass [kg/mol]",
            "0.1         % Energy step [kJ/mol]",
            "60          % Energy cutoff [kJ/mol]",
            "",
        )
    )


def read_prediction(path: Path) -> tuple[list[float], list[float]]:
    values = [float(value) for value in path.read_text(encoding="utf-8").split()]
    if len(values) < 6:
        raise ValueError(f"expected six values in {path}, got {len(values)}")
    return [values[0], values[2], values[4]], [values[1], values[3], values[5]]


def run_case(
    binary: Path,
    grid: Path,
    temperature: int,
    steps: int,
    runs: int,
    seed: int,
    timeout: float,
    transmission_coefficient: float | None,
) -> dict:
    with tempfile.TemporaryDirectory(prefix="stutrast-2019-") as directory:
        workdir = Path(directory)
        (workdir / "grid.cube").symlink_to(grid.resolve())
        (workdir / "input.param").write_text(
            input_text(temperature, steps, runs), encoding="utf-8"
        )
        environment = os.environ.copy()
        environment["TUTRAST_KMC_SEED"] = str(seed)
        start = time.perf_counter()
        try:
            command = [str(binary)]
            if transmission_coefficient is not None:
                command.extend(
                    ["analyze", "--transmission-coefficient", str(transmission_coefficient)]
                )
            process = subprocess.run(
                command,
                cwd=workdir,
                env=environment,
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                timeout=timeout,
                check=False,
            )
        except subprocess.TimeoutExpired as error:
            return {
                "status": "timeout",
                "seed": seed,
                "wall_time_s": time.perf_counter() - start,
                "stdout_tail": (error.stdout or "")[-1000:],
                "stderr_tail": (error.stderr or "")[-1000:],
            }
        elapsed = time.perf_counter() - start
        diffusion_path = workdir / f"D_ave_{temperature}.dat"
        breakthrough_path = workdir / "BT.dat"
        if process.returncode != 0 or not diffusion_path.exists() or not breakthrough_path.exists():
            return {
                "status": "failed",
                "seed": seed,
                "returncode": process.returncode,
                "wall_time_s": elapsed,
                "stdout_tail": process.stdout[-1000:],
                "stderr_tail": process.stderr[-1000:],
            }
        diffusion, within_run_error = read_prediction(diffusion_path)
        breakthrough = [
            float(value) for value in breakthrough_path.read_text(encoding="utf-8").split()
        ]
        if len(breakthrough) != 3:
            raise ValueError(f"expected three breakthrough values in {breakthrough_path}")
        return {
            "status": "ok",
            "seed": seed,
            "wall_time_s": elapsed,
            "diffusion_cm2_s": diffusion,
            "within_run_error_cm2_s": within_run_error,
            "breakthrough_kj_mol": breakthrough,
        }


def finite_median(values: list[float]) -> float | None:
    finite = [value for value in values if math.isfinite(value)]
    return statistics.median(finite) if finite else None


def json_safe(value):
    if isinstance(value, float) and not math.isfinite(value):
        return None
    if isinstance(value, dict):
        return {key: json_safe(item) for key, item in value.items()}
    if isinstance(value, list):
        return [json_safe(item) for item in value]
    return value


def summarize_log_accuracy(pairs: list[tuple[float, float]]) -> dict:
    errors = []
    misses = 0
    for prediction, reference in pairs:
        if not math.isfinite(reference) or reference <= 0.0:
            continue
        if not math.isfinite(prediction) or prediction <= 0.0:
            misses += 1
            continue
        errors.append(math.log10(prediction / reference))
    denominator = len(errors) + misses
    return {
        "reference_positive_directions": denominator,
        "finite_prediction_directions": len(errors),
        "zero_or_failed_predictions": misses,
        "within_factor_10_count": sum(abs(error) <= 1.0 for error in errors),
        "within_factor_10_fraction": (
            sum(abs(error) <= 1.0 for error in errors) / denominator if denominator else None
        ),
        "within_factor_sqrt10_count": sum(abs(error) <= 0.5 for error in errors),
        "within_factor_sqrt10_fraction": (
            sum(abs(error) <= 0.5 for error in errors) / denominator if denominator else None
        ),
        "median_absolute_log10_error": finite_median([abs(error) for error in errors]),
        "median_factor_error": (
            10.0 ** finite_median([abs(error) for error in errors]) if errors else None
        ),
        "mean_signed_log10_bias": statistics.fmean(errors) if errors else None,
        "rmse_log10": (
            math.sqrt(statistics.fmean(error * error for error in errors)) if errors else None
        ),
    }


def summarize_classification(pairs: list[tuple[float, float]]) -> dict:
    counts = {
        "both_positive": 0,
        "both_zero": 0,
        "prediction_positive_reference_zero": 0,
        "prediction_zero_reference_positive": 0,
        "reference_unavailable": 0,
    }
    for prediction, reference in pairs:
        if not math.isfinite(reference):
            counts["reference_unavailable"] += 1
        elif prediction > 0.0 and reference > 0.0:
            counts["both_positive"] += 1
        elif prediction <= 0.0 and reference <= 0.0:
            counts["both_zero"] += 1
        elif prediction > 0.0:
            counts["prediction_positive_reference_zero"] += 1
        else:
            counts["prediction_zero_reference_positive"] += 1
    return counts


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Run the complete public TuTraSt 2019 CH4/all-silica-zeolite benchmark"
    )
    parser.add_argument("--dataset", required=True, type=Path)
    parser.add_argument("--binary", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--temperature", type=int, default=500)
    parser.add_argument("--kmc-steps", type=int, default=100_000)
    parser.add_argument("--kmc-runs", type=int, default=3)
    parser.add_argument("--seeds", default="42,1042,2042")
    parser.add_argument("--timeout", type=float, default=120.0)
    parser.add_argument(
        "--transmission-coefficient",
        type=float,
        help="Explicit legacy kappa in (0,1]; default preserves historical 0.5",
    )
    parser.add_argument(
        "--structures",
        help="Optional comma-separated IZA codes; default is every dataset directory",
    )
    parser.add_argument(
        "--resume",
        action="store_true",
        help="Resume cases stored in OUTPUT.partial",
    )
    args = parser.parse_args()
    if args.transmission_coefficient is not None and not (
        math.isfinite(args.transmission_coefficient)
        and 0.0 < args.transmission_coefficient <= 1.0
    ):
        parser.error("--transmission-coefficient must be finite and in (0,1]")

    dataset = args.dataset.resolve()
    binary = args.binary.resolve()
    if not binary.is_file():
        parser.error(f"binary not found: {binary}")
    names = sorted(path.name for path in dataset.iterdir() if path.is_dir())
    md_rows = read_rows(dataset / "D_MD.dat")
    original_rows = read_rows(dataset / "D_kmc.dat")
    breakthrough_rows = read_rows(dataset / "BT.dat")
    if not (len(names) == len(md_rows) == len(original_rows) == len(breakthrough_rows)):
        parser.error(
            "sorted dataset directories do not align with D_MD.dat, D_kmc.dat, and BT.dat"
        )
    selected = set(args.structures.split(",")) if args.structures else set(names)
    unknown = selected.difference(names)
    if unknown:
        parser.error(f"unknown structures: {', '.join(sorted(unknown))}")
    seeds = [int(value) for value in args.seeds.split(",") if value]
    if not seeds:
        parser.error("at least one seed is required")

    partial_path = args.output.with_suffix(args.output.suffix + ".partial")
    cases = []
    if args.resume and partial_path.is_file():
        cases = json.loads(partial_path.read_text(encoding="utf-8"))["cases"]
    completed_names = {case["name"] for case in cases}
    all_start = time.perf_counter()
    for index, name in enumerate(names):
        if name not in selected or name in completed_names:
            continue
        print(f"[{len(cases) + 1}/{len(selected)}] {name}", flush=True)
        grid = dataset / name / f"{name}.cube"
        if not grid.is_file():
            cases.append({"name": name, "status": "missing_grid"})
            continue
        seed_runs = []
        for seed in seeds:
            result = run_case(
                binary,
                grid,
                args.temperature,
                args.kmc_steps,
                args.kmc_runs,
                seed,
                args.timeout,
                args.transmission_coefficient,
            )
            seed_runs.append(result)
            # Topology and transition-state construction happen before the RNG
            # is used. Repeating a failed or timed-out topology with more seeds
            # provides no stochastic information.
            if result["status"] != "ok":
                break
        successful = [run for run in seed_runs if run["status"] == "ok"]
        predicted = []
        predicted_min = []
        predicted_max = []
        if successful:
            for axis in range(3):
                axis_values = [run["diffusion_cm2_s"][axis] for run in successful]
                predicted.append(statistics.median(axis_values))
                predicted_min.append(min(axis_values))
                predicted_max.append(max(axis_values))
        else:
            predicted = [0.0, 0.0, 0.0]
            predicted_min = [0.0, 0.0, 0.0]
            predicted_max = [0.0, 0.0, 0.0]
        bt_actual = successful[0]["breakthrough_kj_mol"] if successful else [None] * 3
        cases.append(
            {
                "name": name,
                "row": index + 1,
                "status": "ok" if len(successful) == len(seeds) else "incomplete",
                "md_reference_cm2_s": md_rows[index],
                "original_tutrast_cm2_s": original_rows[index],
                "predicted_median_cm2_s": predicted,
                "predicted_seed_min_cm2_s": predicted_min,
                "predicted_seed_max_cm2_s": predicted_max,
                "published_breakthrough_kj_mol": breakthrough_rows[index],
                "predicted_breakthrough_kj_mol": bt_actual,
                "seed_runs": seed_runs,
            }
        )
        partial_path.parent.mkdir(parents=True, exist_ok=True)
        partial_path.write_text(
            json.dumps({"cases": cases}, indent=2, allow_nan=True) + "\n",
            encoding="utf-8",
        )

    current_md_pairs = []
    current_original_pairs = []
    original_md_pairs = []
    breakthrough_errors = []
    direction_records = []
    for case in cases:
        if "predicted_median_cm2_s" not in case:
            continue
        for axis, prediction, md, original, bt_prediction, bt_reference in zip(
            AXES,
            case["predicted_median_cm2_s"],
            case["md_reference_cm2_s"],
            case["original_tutrast_cm2_s"],
            case["predicted_breakthrough_kj_mol"],
            case["published_breakthrough_kj_mol"],
        ):
            current_md_pairs.append((prediction, md))
            current_original_pairs.append((prediction, original))
            original_md_pairs.append((original, md))
            if bt_prediction is not None:
                breakthrough_errors.append(abs(bt_prediction - bt_reference))
            direction_records.append(
                {
                    "structure": case["name"],
                    "axis": axis,
                    "md_reference_cm2_s": md,
                    "original_tutrast_cm2_s": original,
                    "current_median_cm2_s": prediction,
                    "current_vs_md_log10": (
                        math.log10(prediction / md)
                        if prediction > 0.0 and math.isfinite(md) and md > 0.0
                        else None
                    ),
                }
            )

    successful_cases = sum(case.get("status") == "ok" for case in cases)
    report = {
        "schema_version": 1,
        "benchmark": "TuTraSt 2019 methane diffusion in all-silica IZA zeolites",
        "paper_doi": PAPER_DOI,
        "dataset": {
            "record_url": DATASET_RECORD,
            "archive_md5": DATASET_ARCHIVE_MD5,
            "path": str(dataset),
            "row_mapping": "case-sensitive alphabetical IZA directory name",
            "selected_structures": len(cases),
        },
        "conditions": {
            "temperature_k": args.temperature,
            "guest": "CH4",
            "host": "rigid all-silica zeolite",
            "loading": "one CH4 per unit cell for MD; infinite-dilution scalar PES model for TuTraSt",
            "force_field": "UFF framework + united-atom TraPPE CH4, Lorentz-Berthelot mixing",
            "grid_resolution_angstrom": 0.2,
            "energy_step_kj_mol": 0.1,
            "energy_cutoff_kj_mol": 60.0,
            "kmc_steps": args.kmc_steps,
            "kmc_runs_per_seed": args.kmc_runs,
            "seeds": seeds,
            "timeout_s_per_structure_seed": args.timeout,
            "transmission_coefficient": (
                args.transmission_coefficient
                if args.transmission_coefficient is not None
                else 0.5
            ),
            "transmission_coefficient_source": (
                "explicit CLI" if args.transmission_coefficient is not None else "historical default"
            ),
        },
        "implementation": {
            "binary": str(binary),
            "binary_sha256": hashlib.sha256(binary.read_bytes()).hexdigest(),
        },
        "execution": {
            "successful_cases": successful_cases,
            "selected_cases": len(cases),
            "wall_time_s": time.perf_counter() - all_start,
        },
        "metrics": {
            "current_vs_md": summarize_log_accuracy(current_md_pairs),
            "current_vs_md_direction_classification": summarize_classification(current_md_pairs),
            "current_vs_original_tutrast": summarize_log_accuracy(current_original_pairs),
            "current_vs_original_direction_classification": summarize_classification(
                current_original_pairs
            ),
            "published_tutrast_vs_md_from_archive": summarize_log_accuracy(original_md_pairs),
            "published_tutrast_vs_md_direction_classification": summarize_classification(
                original_md_pairs
            ),
            "breakthrough": {
                "directions_compared": len(breakthrough_errors),
                "max_absolute_error_kj_mol": max(breakthrough_errors)
                if breakthrough_errors
                else None,
                "mean_absolute_error_kj_mol": statistics.fmean(breakthrough_errors)
                if breakthrough_errors
                else None,
            },
        },
        "interpretation_limits": [
            "MD is the primary computational reference, not an experimental gold standard.",
            "MD-zero directions are right-censored by the 100 ns trajectory and are not proof of zero physical diffusion.",
            "The shared force field and published PES isolate transport-algorithm error but do not validate force-field realism or PES generation.",
            "The benchmark supports CH4 in rigid all-silica zeolites at 500 K; it does not establish transferability to MOFs, flexible hosts, charged or orientable guests, mixtures, or finite loading.",
        ],
        "directions": direction_records,
        "cases": cases,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps(json_safe(report), indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    partial_path.unlink(missing_ok=True)
    print(json.dumps({"output": str(args.output), **report["execution"], **report["metrics"]}, indent=2))
    return 0 if successful_cases == len(cases) else 1


if __name__ == "__main__":
    raise SystemExit(main())
