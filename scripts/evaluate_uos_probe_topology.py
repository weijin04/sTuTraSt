#!/usr/bin/env python3
"""Reproduce real-crystal Kr/Xe topology and periodic-path validation on UOS."""

import os

for _name in (
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ.setdefault(_name, "8")

import argparse
import datetime as dt
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import time


SPACINGS = (0.50, 0.40, 0.30, 0.25, 0.20, 0.15)
PROBES = ("Kr", "Xe")
TOPOLOGY_THRESHOLD_KJMOL = 10.0
FORCE_FIELD_ID = "RASPA2-TraPPE-zeo+project-KrXe-LJ-v1"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def run(command: list[str], cwd: Path, log: Path) -> float:
    started = time.monotonic()
    with log.open("w", encoding="utf-8") as stream:
        subprocess.run(command, cwd=cwd, stdout=stream, stderr=subprocess.STDOUT, check=True)
    return time.monotonic() - started


def process_rows(path: Path) -> list[list[str]]:
    return [line.split() for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]


def select_reversible_positive_a_edge(rows: list[list[str]]) -> tuple[list[str], list[str]]:
    candidates = [
        row for row in rows
        if tuple(map(int, row[3:6])) == (1, 0, 0)
    ]
    if not candidates:
        raise RuntimeError("no positive-a periodic process edge was found")
    forward = max(candidates, key=lambda row: float(row[2]))
    reverse = [
        row for row in rows
        if row[0] == forward[1]
        and row[1] == forward[0]
        and tuple(map(int, row[3:6])) == (-1, 0, 0)
        and row[10] == forward[10]
        and row[11] == forward[12]
        and row[12] == forward[11]
    ]
    if len(reverse) != 1:
        raise RuntimeError(f"expected one reverse edge, found {len(reverse)}")
    return forward, reverse[0]


def path_command(
    executable: Path,
    case: Path,
    process_file: Path,
    row: list[str],
    prefix: Path,
    probe: str,
    framework: bool,
) -> list[str]:
    command = [
        str(executable), "path",
        "--grid", str(case / "grid.cube"),
        "--basis", str(case / "analysis" / "basis.dat"),
        "--ts", str(case / "analysis" / "TS_data.out"),
        "--processes", str(process_file),
        "--basin-labels", str(case / "analysis" / "basin_labels.csv"),
        "--ts-group", row[10],
        "--from-basin", row[11],
        "--to-basin", row[12],
        "--energy-unit", "K",
        "--neighbors", "26",
        "--metric", "minimax",
        "--energy-cutoff", "100",
        "--hard-mask-energy", "800",
        "--edge-sampling-spacing", "0.07",
        "--smooth", "energy-aware-spline" if framework else "none",
        "--smooth-tolerance", "0.10",
        "--frames", "64",
        "--probe", probe,
        "--force-field-id", FORCE_FIELD_ID,
        "--charge-version", "not-applicable-neutral-noble-gas",
        "--electrostatics-method", "LJ-only-Lorentz-Berthelot",
        "--output-prefix", str(prefix),
    ]
    if framework:
        command.extend(("--framework", str(case / "UOS.cif")))
    return command


def main() -> int:
    root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tutrast", type=Path, required=True)
    parser.add_argument(
        "--output-dir", type=Path,
        default=root / ".validation-build" / "real-probe-uos",
    )
    parser.add_argument(
        "--report", type=Path,
        default=root / "validation_reports" / "real_probe_uos_topology.json",
    )
    args = parser.parse_args()
    executable = args.tutrast.resolve()
    if not executable.is_file():
        parser.error(f"binary does not exist: {executable}")

    inputs = root / "validation_inputs" / "uos_kr_xe"
    output = args.output_dir.resolve()
    if output.exists():
        shutil.rmtree(output)
    output.mkdir(parents=True)

    samples: list[dict] = []
    total_started = time.monotonic()
    case_by_probe_spacing: dict[tuple[str, float], Path] = {}
    for spacing in SPACINGS:
        tag = f"{spacing:.2f}".replace(".", "p")
        for probe in PROBES:
            case = output / f"{probe}_{tag}"
            analysis = case / "analysis"
            analysis.mkdir(parents=True)
            for name in ("UOS.cif", "pseudo_atoms.def", "force_field_mixing_rules.def"):
                shutil.copy2(inputs / name, case / name)
            shutil.copy2(inputs / "input_kelvin.param", analysis / "input.param")
            grid = case / "grid.cube"
            pes_seconds = run(
                [
                    str(executable), "pes-grid", str(case / "UOS.cif"), str(grid),
                    "--probe", probe, "--spacing", str(spacing),
                    "--cutoff", "12.8", "--n_jobs", "8",
                    "--force-field-id", FORCE_FIELD_ID,
                    "--base-model", "TraPPE-zeo",
                ],
                case,
                case / "pes.log",
            )
            (analysis / "grid.cube").symlink_to(grid)
            analyze_seconds = run(
                [str(executable), "analyze", "--export-basin-labels", "basin_labels.csv"],
                analysis,
                analysis / "analyze.log",
            )
            breakthrough = [float(value) for value in (analysis / "BT.dat").read_text().split()]
            metadata = json.loads((case / "grid.cube.json").read_text(encoding="utf-8"))
            if metadata["force_field"]["id"] != FORCE_FIELD_ID:
                raise RuntimeError("pes-grid relabeled the external force-field id")
            if metadata["force_field"]["base_model"] != "TraPPE-zeo":
                raise RuntimeError("pes-grid relabeled the external base model")
            processes = process_rows(analysis / "processes_300.dat")
            rank = sum(0.0 < value <= TOPOLOGY_THRESHOLD_KJMOL for value in breakthrough)
            samples.append({
                "probe": probe,
                "spacing_angstrom": spacing,
                "grid_dimensions": metadata["grid_stats"]["dimensions"],
                "blocked_fraction": metadata["grid_stats"]["blocked_fraction"],
                "force_field_id": metadata["force_field"]["id"],
                "base_model": metadata["force_field"]["base_model"],
                "breakthrough_kjmol_abc": breakthrough,
                "topological_rank_at_10_kjmol": rank,
                "directed_process_edges": len(processes),
                "grid_sha256": sha256(grid),
                "basin_labels_sha256": sha256(analysis / "basin_labels.csv"),
                "pes_seconds": pes_seconds,
                "analyze_seconds": analyze_seconds,
            })
            case_by_probe_spacing[(probe, spacing)] = case

    path_results: dict[str, dict] = {}
    for probe in PROBES:
        case = case_by_probe_spacing[(probe, min(SPACINGS))]
        paths = case / "selected_a_edge"
        paths.mkdir()
        rows = process_rows(case / "analysis" / "processes_300.dat")
        forward, reverse = select_reversible_positive_a_edge(rows)
        forward_process = paths / "process_forward.dat"
        reverse_process = paths / "process_reverse.dat"
        forward_process.write_text(" ".join(forward) + "\n", encoding="utf-8")
        reverse_process.write_text(" ".join(reverse) + "\n", encoding="utf-8")
        forward_prefix = paths / f"{probe}_UOS_a_forward"
        reverse_prefix = paths / f"{probe}_UOS_a_reverse"
        forward_seconds = run(
            path_command(executable, case, forward_process, forward, forward_prefix, probe, True),
            paths,
            paths / "path_forward.log",
        )
        reverse_seconds = run(
            path_command(executable, case, reverse_process, reverse, reverse_prefix, probe, False),
            paths,
            paths / "path_reverse.log",
        )
        forward_meta_path = Path(str(forward_prefix) + "_path_meta.json")
        reverse_meta_path = Path(str(reverse_prefix) + "_path_meta.json")
        forward_meta = json.loads(forward_meta_path.read_text(encoding="utf-8"))
        reverse_meta = json.loads(reverse_meta_path.read_text(encoding="utf-8"))
        barrier_delta = abs(
            float(forward_meta["raw_maximum_energy_kjmol"])
            - float(reverse_meta["raw_maximum_energy_kjmol"])
        )
        if barrier_delta > 1.0e-9:
            raise RuntimeError(f"{probe} forward/reverse barrier mismatch: {barrier_delta}")
        if not forward_meta["validation"]["valid"] or not reverse_meta["validation"]["valid"]:
            raise RuntimeError(f"{probe} path validation failed")
        if forward_meta["periodic_crossing"] != [
            -value for value in reverse_meta["periodic_crossing"]
        ]:
            raise RuntimeError(f"{probe} forward/reverse crossings are not inverse")
        plumed = Path(str(forward_prefix) + "_plumed_path.dat")
        reference_pdb = Path(str(forward_prefix) + "_path_multimodel.pdb")
        path_results[probe] = {
            "selection": "highest-rate directed process edge with crossing (+1,0,0)",
            "forward_process": {
                "from_basis": int(forward[0]), "to_basis": int(forward[1]),
                "rate_per_s": float(forward[2]), "crossing": list(map(int, forward[3:6])),
                "ts_group": int(forward[10]),
                "from_basin": int(forward[11]), "to_basin": int(forward[12]),
            },
            "reverse_process": {
                "from_basis": int(reverse[0]), "to_basis": int(reverse[1]),
                "rate_per_s": float(reverse[2]), "crossing": list(map(int, reverse[3:6])),
                "ts_group": int(reverse[10]),
                "from_basin": int(reverse[11]), "to_basin": int(reverse[12]),
            },
            "forward_raw_barrier_kjmol": forward_meta["raw_maximum_energy_kjmol"],
            "reverse_raw_barrier_kjmol": reverse_meta["raw_maximum_energy_kjmol"],
            "forward_reverse_absolute_delta_kjmol": barrier_delta,
            "raw_path_points": forward_meta["raw_path_points"],
            "export_frames": forward_meta["export_path_points"],
            "path_length_angstrom": forward_meta["raw_path_length_angstrom"],
            "hard_mask_minimum_clearance_angstrom": forward_meta["hard_mask_minimum_clearance_angstrom"],
            "validation": forward_meta["validation"],
            "plumed_export_status": forward_meta["plumed_export"]["status"],
            "plumed_sha256": sha256(plumed),
            "reference_pdb_sha256": sha256(reference_pdb),
            "forward_path_meta_sha256": sha256(forward_meta_path),
            "reverse_path_meta_sha256": sha256(reverse_meta_path),
            "forward_seconds": forward_seconds,
            "reverse_seconds": reverse_seconds,
        }

    by_probe = {
        probe: [sample for sample in samples if sample["probe"] == probe]
        for probe in PROBES
    }
    for probe, probe_samples in by_probe.items():
        expected = 3 if probe == "Kr" else 2
        ranks = [sample["topological_rank_at_10_kjmol"] for sample in probe_samples]
        if ranks != [expected] * len(SPACINGS):
            raise RuntimeError(f"{probe} 10 kJ/mol topology rank was not stable: {ranks}")

    finest = {
        probe: next(
            sample for sample in by_probe[probe]
            if sample["spacing_angstrom"] == min(SPACINGS)
        )
        for probe in PROBES
    }
    fine_three = {
        probe: [
            sample for sample in by_probe[probe]
            if sample["spacing_angstrom"] in (0.25, 0.20, 0.15)
        ]
        for probe in PROBES
    }
    report = {
        "schema_version": 1,
        "evaluation_date": dt.date.today().isoformat(),
        "code_commit": subprocess.run(
            ["git", "rev-parse", "HEAD"], cwd=root, check=True,
            capture_output=True, text=True,
        ).stdout.strip(),
        "binary_sha256": sha256(executable),
        "scope": "rigid all-silica UOS; neutral single-site Kr/Xe; 300 K; LJ-only",
        "input_provenance": {
            "structure": "IZA UOS CIF from the TuTraSt 2019 Materials Cloud archive",
            "materials_cloud_record": "https://archive.materialscloud.org/records/bj9ac-bn156",
            "cif_sha256": sha256(inputs / "UOS.cif"),
            "force_field_id": FORCE_FIELD_ID,
            "framework_parameters": "RASPA2 ExampleZeolitesForceField (TraPPE-zeo)",
            "probe_parameters_kelvin_angstrom": {
                "Kr": [115.0, 3.47], "Xe": [221.0, 4.10],
            },
            "mixing_rule": "Lorentz-Berthelot",
            "electrostatics": "not included",
            "cube_energy_unit": "K",
            "analysis_internal_energy_unit": "kJ/mol",
        },
        "settings": {
            "spacings_angstrom": list(SPACINGS),
            "lj_cutoff_angstrom": 12.8,
            "temperature_kelvin": 300,
            "energy_step_kjmol": 0.25,
            "analysis_cutoff_kjmol": 100.0,
            "topology_threshold_kjmol": TOPOLOGY_THRESHOLD_KJMOL,
        },
        "samples": samples,
        "finest_grid_result": {
            "Kr": finest["Kr"], "Xe": finest["Xe"],
            "interpretation": "At 10 kJ/mol Kr percolates in all three lattice directions; Xe percolates in only two.",
        },
        "fine_grid_0p25_to_0p15_envelopes_kjmol": {
            probe: {
                axis: [
                    min(sample["breakthrough_kjmol_abc"][index] for sample in fine_three[probe]),
                    max(sample["breakthrough_kjmol_abc"][index] for sample in fine_three[probe]),
                ]
                for index, axis in enumerate("abc")
            }
            for probe in PROBES
        },
        "selected_periodic_a_boundary_edges": path_results,
        "claims": {
            "proved": [
                "The real UOS PES is converted into basin/TS/process topology and validated periodic boundary-crossing paths.",
                "The forward and reverse path searches reproduce identical barriers and inverse winding vectors.",
                "Framework-aware exports generate PLUMED PATHMSD references for both probes.",
                "Probe choice changes accessible topology at a fixed 10 kJ/mol threshold: Kr rank 3 versus Xe rank 2 at every tested grid spacing.",
            ],
            "not_proved": [
                "experimental UOS selectivity or diffusion coefficients",
                "MIP-203 behavior",
                "flexible-framework, mixture, or finite-loading transport",
                "a new physical theory beyond applying probe-specific PES topology",
            ],
        },
        "wall_time_seconds": time.monotonic() - total_started,
        "runner": "scripts/evaluate_uos_probe_topology.py",
    }
    args.report.parent.mkdir(parents=True, exist_ok=True)
    args.report.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "report": str(args.report),
        "Kr_finest_BT": finest["Kr"]["breakthrough_kjmol_abc"],
        "Xe_finest_BT": finest["Xe"]["breakthrough_kjmol_abc"],
        "Kr_rank_at_10": finest["Kr"]["topological_rank_at_10_kjmol"],
        "Xe_rank_at_10": finest["Xe"]["topological_rank_at_10_kjmol"],
        "path_barriers_kjmol": {
            probe: path_results[probe]["forward_raw_barrier_kjmol"] for probe in PROBES
        },
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
