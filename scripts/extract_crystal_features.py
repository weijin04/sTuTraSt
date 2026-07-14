#!/usr/bin/env python3
"""Extract parallel Zeo++ and framework RAC features from benchmark CIF files."""

from __future__ import annotations

import argparse
import concurrent.futures
import hashlib
import importlib.metadata
import json
import math
import os
import re
import statistics
import subprocess
import sys
import tempfile
import time
import traceback
from pathlib import Path


NUMBER = r"(?:[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?|nan|inf|-inf)"


def parse_zeopp_text(text: bytes | str) -> dict[str, float]:
    if isinstance(text, bytes):
        text = text.decode("utf-8", errors="replace")
    result = {}
    for key, raw in re.findall(rf"([A-Za-z][A-Za-z0-9_^/]*)\s*:\s*({NUMBER})", text):
        value = float(raw)
        result[key] = value if math.isfinite(value) else None
    return result


def extract_zeopp(cif: Path, samples: int, methane_probe_radius: float) -> dict[str, float]:
    from pyzeo import AtomNetwork, surface_area, volume

    network = AtomNetwork.read_from_CIF(str(cif), rad_flag=True, mass_flag=True)
    with tempfile.TemporaryDirectory(prefix="stutrast-zeopp-") as directory:
        sphere_path = Path(directory) / "free_sphere.res"
        network.calculate_free_sphere_parameters(str(sphere_path))
        sphere = [float(value) for value in sphere_path.read_text().split()[-3:]]
    features = {
        "zeopp_largest_included_sphere_A": sphere[0],
        "zeopp_pore_limiting_diameter_A": sphere[1],
        "zeopp_largest_included_sphere_free_path_A": sphere[2],
        "zeopp_atom_count": float(network.no_atoms),
    }
    for label, probe_radius in (("zero", 0.0), ("ch4", methane_probe_radius)):
        area = parse_zeopp_text(
            surface_area(
                network,
                probe_radius,
                probe_radius,
                samples,
                high_accuracy=False,
                exclude_pockets=True,
                extended_output=False,
            )
        )
        pore_volume = parse_zeopp_text(
            volume(
                network,
                probe_radius,
                probe_radius,
                samples,
                high_accuracy=False,
                exclude_pockets=True,
            )
        )
        for key in (
            "Unitcell_volume",
            "Density",
            "ASA_A^2",
            "ASA_m^2/cm^3",
            "ASA_m^2/g",
            "NASA_A^2",
            "Number_of_channels",
            "Number_of_pockets",
        ):
            if key in area:
                features[f"zeopp_{label}_area_{key}"] = area[key]
        for key in (
            "AV_A^3",
            "AV_Volume_fraction",
            "AV_cm^3/g",
            "NAV_A^3",
            "NAV_Volume_fraction",
            "Number_of_channels",
            "Number_of_pockets",
        ):
            if key in pore_volume:
                features[f"zeopp_{label}_volume_{key}"] = pore_volume[key]
    return features


def extract_molsimplify(cif: Path, depth: int) -> dict[str, float]:
    import numpy as np
    from molSimplify.Informatics.MOF.MOF_descriptors import (
        compute_adj_matrix,
        compute_distance_matrix,
        generate_full_complex_autocorrelations,
        import_from_cif,
    )

    molecule, cell, alpha, beta, gamma = import_from_cif(str(cif), True)
    coordinates = np.asarray([atom.coords() for atom in molecule.atoms], dtype=float)
    atom_types = [atom.sym for atom in molecule.atoms]
    distances = compute_distance_matrix(np.asarray(cell, dtype=float), coordinates)
    adjacency, _ = compute_adj_matrix(distances, atom_types)
    molecule.graph = adjacency.todense()
    cell_matrix = np.asarray(cell, dtype=float)
    features = {
        "molsimplify_atom_count": float(molecule.natoms),
        "molsimplify_graph_edge_count": float(adjacency.nnz // 2),
        "molsimplify_cell_volume_A3": float(abs(np.linalg.det(cell_matrix))),
        "molsimplify_cell_a_A": float(np.linalg.norm(cell_matrix[0])),
        "molsimplify_cell_b_A": float(np.linalg.norm(cell_matrix[1])),
        "molsimplify_cell_c_A": float(np.linalg.norm(cell_matrix[2])),
        "molsimplify_cell_alpha_deg": float(alpha),
        "molsimplify_cell_beta_deg": float(beta),
        "molsimplify_cell_gamma_deg": float(gamma),
        "molsimplify_Si_fraction": atom_types.count("Si") / len(atom_types),
        "molsimplify_O_fraction": atom_types.count("O") / len(atom_types),
    }
    for label, use_distance in (("graph", False), ("distance", True)):
        result = generate_full_complex_autocorrelations(
            molecule,
            depth=depth,
            oct=False,
            flag_name=True,
            use_dist=use_distance,
            size_normalize=True,
            Gval=True,
            NumB=True,
            polarizability=True,
            transition_metals_only=False,
            flatten=True,
        )
        names = result["colnames"]
        values = result["results_f_all"]
        for name, value in zip(names, values):
            value = float(value)
            features[f"molsimplify_rac_{label}_{name}"] = value if math.isfinite(value) else None
    return features


def extract_one(task: tuple[str, str, int, float, int, str]) -> dict:
    structure, cif_text, samples, methane_probe_radius, rac_depth, component = task
    cif = Path(cif_text)
    started = time.perf_counter()
    try:
        with open(os.devnull, "w") as devnull:
            saved_stdout = os.dup(1)
            saved_stderr = os.dup(2)
            os.dup2(devnull.fileno(), 1)
            os.dup2(devnull.fileno(), 2)
            try:
                if component == "zeopp":
                    features = extract_zeopp(cif, samples, methane_probe_radius)
                elif component == "molsimplify":
                    features = extract_molsimplify(cif, rac_depth)
                else:
                    raise ValueError(f"unknown feature component: {component}")
            finally:
                os.dup2(saved_stdout, 1)
                os.dup2(saved_stderr, 2)
                os.close(saved_stdout)
                os.close(saved_stderr)
        return {
            "structure": structure,
            "component": component,
            "status": "ok",
            "cif_sha256": hashlib.sha256(cif.read_bytes()).hexdigest(),
            "feature_count": len(features),
            "features": features,
            "wall_time_s": time.perf_counter() - started,
        }
    except BaseException as error:
        return {
            "structure": structure,
            "component": component,
            "status": "failed",
            "error": f"{type(error).__name__}: {error}",
            "traceback": traceback.format_exc(limit=8),
            "wall_time_s": time.perf_counter() - started,
        }


def run_isolated(task: tuple[str, str, int, float, int, str]) -> dict:
    process = subprocess.run(
        [sys.executable, str(Path(__file__).resolve()), "--worker", json.dumps(task)],
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        check=False,
    )
    if process.returncode != 0:
        return {
            "structure": task[0],
            "component": task[5],
            "status": "failed",
            "error": f"isolated worker exited with status {process.returncode}",
            "stdout_tail": process.stdout[-2000:],
            "stderr_tail": process.stderr[-4000:],
            "wall_time_s": 0.0,
        }
    try:
        return json.loads(process.stdout.splitlines()[-1])
    except json.JSONDecodeError as error:
        return {
            "structure": task[0],
            "component": task[5],
            "status": "failed",
            "error": f"isolated worker returned invalid JSON: {error}",
            "stdout_tail": process.stdout[-4000:],
            "stderr_tail": process.stderr[-4000:],
            "wall_time_s": 0.0,
        }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dataset", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1))
    parser.add_argument("--monte-carlo-samples", type=int, default=10_000)
    parser.add_argument("--methane-probe-radius", type=float, default=1.86)
    parser.add_argument("--rac-depth", type=int, default=6)
    args = parser.parse_args()
    if args.workers < 1 or args.monte_carlo_samples < 100 or args.rac_depth < 1:
        parser.error("workers/depth must be positive and samples must be >=100")
    cifs = sorted(args.dataset.glob("*/*.cif"))
    if not cifs:
        parser.error(f"no structure CIF files found below {args.dataset}")
    tasks = [
        (
            cif.stem,
            str(cif),
            args.monte_carlo_samples,
            args.methane_probe_radius,
            args.rac_depth,
            component,
        )
        for cif in cifs
        for component in ("zeopp", "molsimplify")
    ]
    started = time.perf_counter()
    component_results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = {pool.submit(run_isolated, task): task[0] for task in tasks}
        for completed, future in enumerate(concurrent.futures.as_completed(futures), start=1):
            result = future.result()
            component_results.append(result)
            print(
                f"[{completed}/{len(tasks)}] {result['structure']}:{result['component']} "
                f"{result['status']} "
                f"{result['wall_time_s']:.2f}s",
                flush=True,
            )
    by_structure = {cif.stem: [] for cif in cifs}
    for result in component_results:
        by_structure[result["structure"]].append(result)
    results = []
    for structure, components in sorted(by_structure.items()):
        good = [item for item in components if item["status"] == "ok"]
        features = {
            name: value
            for item in good
            for name, value in item.get("features", {}).items()
        }
        cif = next(cif for cif in cifs if cif.stem == structure)
        results.append(
            {
                "structure": structure,
                "status": "ok" if len(good) == 2 else "partial" if good else "failed",
                "component_status": {
                    item["component"]: {
                        key: value
                        for key, value in item.items()
                        if key not in {"structure", "component", "features", "cif_sha256"}
                    }
                    for item in components
                },
                "cif_sha256": hashlib.sha256(cif.read_bytes()).hexdigest(),
                "feature_count": len(features),
                "features": features,
                "wall_time_s": sum(item["wall_time_s"] for item in components),
            }
        )
    results.sort(key=lambda item: item["structure"])
    usable = [item for item in results if item["status"] in {"ok", "partial"}]
    feature_names = sorted(
        {name for item in usable for name in item["features"]}
    )
    finite_counts = {
        name: sum(
            item["features"].get(name) is not None
            and math.isfinite(item["features"].get(name))
            for item in usable
        )
        for name in feature_names
    }
    report = {
        "schema_version": 1,
        "dataset": str(args.dataset),
        "methods": {
            "zeopp": {
                "package": "pyzeo",
                "version": importlib.metadata.version("pyzeo"),
                "radii": "pyzeo/Zeo++ internal element radii",
                "monte_carlo_samples": args.monte_carlo_samples,
                "methane_probe_radius_A": args.methane_probe_radius,
                "high_accuracy": False,
                "random_seed": "pyzeo 0.2.0 API does not expose the Monte Carlo seed",
            },
            "molsimplify": {
                "version": importlib.metadata.version("molsimplify"),
                "descriptor": "size-normalized full-framework RAC; graph and distance weighted",
                "depth": args.rac_depth,
                "note": "MOF metal/linker RAC is inapplicable to metal-free all-silica zeolites",
            },
        },
        "parallel_execution": {
            "workers": args.workers,
            "structures": len(cifs),
            "component_jobs": len(tasks),
            "complete": sum(item["status"] == "ok" for item in results),
            "partial": sum(item["status"] == "partial" for item in results),
            "failed": sum(item["status"] == "failed" for item in results),
            "component_success": {
                component: sum(
                    item["status"] == "ok"
                    for item in component_results
                    if item["component"] == component
                )
                for component in ("zeopp", "molsimplify")
            },
            "wall_time_s": time.perf_counter() - started,
            "serial_worker_time_s": sum(item["wall_time_s"] for item in component_results),
        },
        "feature_names": feature_names,
        "finite_structure_counts": finite_counts,
        "structures": results,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps(report["parallel_execution"], indent=2))
    return 0 if all(item["status"] != "failed" for item in results) else 1


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--worker":
        worker_task = tuple(json.loads(sys.argv[2]))
        print(json.dumps(extract_one(worker_task), allow_nan=False))
        raise SystemExit(0)
    raise SystemExit(main())
