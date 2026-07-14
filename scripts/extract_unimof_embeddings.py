#!/usr/bin/env python3
"""Extract deterministic Uni-MOF pretrained CLS embeddings from benchmark CIFs."""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
import re
import sys
import time
import warnings
from pathlib import Path


def load_unimat_package(repo: Path) -> None:
    """Load the upstream `unimof` source under its expected `unimat` package name."""
    package = repo / "unimof"
    spec = importlib.util.spec_from_file_location(
        "unimat",
        package / "__init__.py",
        submodule_search_locations=[str(package)],
    )
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load Uni-MOF package from {package}")
    module = importlib.util.module_from_spec(spec)
    sys.modules["unimat"] = module
    spec.loader.exec_module(module)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dataset", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--unimof-repo", required=True, type=Path)
    parser.add_argument("--checkpoint", required=True, type=Path)
    parser.add_argument("--max-atoms", type=int, default=512)
    parser.add_argument("--seed", type=int, default=1)
    args = parser.parse_args()
    if args.max_atoms < 1:
        parser.error("max-atoms must be positive")
    dictionary_path = args.unimof_repo / "examples" / "mof" / "dict.txt"
    for path in (args.checkpoint, dictionary_path):
        if not path.is_file():
            parser.error(f"required Uni-MOF asset not found: {path}")

    import numpy as np
    import torch
    from pymatgen.core import Structure
    from unicore.data import Dictionary

    sys.path.insert(0, str(args.unimof_repo))
    load_unimat_package(args.unimof_repo)
    from unimat.models.unimat import UniMatModel

    checkpoint = torch.load(args.checkpoint, map_location="cpu", weights_only=False)
    dictionary = Dictionary.load(str(dictionary_path))
    dictionary.add_symbol("[MASK]", is_special=True)
    model = UniMatModel(checkpoint["args"], dictionary)
    model.load_state_dict(checkpoint["model"], strict=True)
    model.eval()
    captured = {}

    def capture_encoder(_module, _inputs, output):
        captured["representation"] = output[0].detach()

    hook = model.encoder.register_forward_hook(capture_encoder)
    results = []
    started = time.perf_counter()
    cifs = sorted(args.dataset.glob("*/*.cif"))
    for position, cif in enumerate(cifs, start=1):
        item_started = time.perf_counter()
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                structure = Structure.from_file(cif, primitive=True)
            atoms = [re.sub(r"\d+", "", str(site.specie)) for site in structure]
            coordinates = np.asarray(structure.cart_coords, dtype=np.float32)
            if len(atoms) > args.max_atoms:
                stable_seed = int.from_bytes(
                    hashlib.sha256(f"{args.seed}:{cif.stem}".encode()).digest()[:8],
                    "big",
                )
                indices = np.random.default_rng(stable_seed).choice(
                    len(atoms), args.max_atoms, replace=False
                )
                atoms = [atoms[index] for index in indices]
                coordinates = coordinates[indices]
            coordinates -= coordinates.mean(axis=0)
            tokens = [dictionary.bos(), *(dictionary.index(atom) for atom in atoms), dictionary.eos()]
            unknown_atoms = sum(dictionary.index(atom) == dictionary.unk() for atom in atoms)
            src_tokens = torch.tensor([tokens], dtype=torch.long)
            src_coord = torch.tensor(
                np.pad(coordinates, ((1, 1), (0, 0))), dtype=torch.float32
            ).unsqueeze(0)
            src_distance = torch.cdist(src_coord, src_coord, p=2)
            src_edge_type = (
                src_tokens.unsqueeze(2) * len(dictionary) + src_tokens.unsqueeze(1)
            )
            with torch.no_grad():
                model(src_tokens, src_distance, src_coord, src_edge_type)
            embedding = captured.pop("representation")[0, 0].cpu().numpy()
            if not np.isfinite(embedding).all():
                raise ValueError("non-finite Uni-MOF embedding")
            features = {
                f"unimof_cls_{index:03d}": float(value)
                for index, value in enumerate(embedding)
            }
            results.append(
                {
                    "structure": cif.stem,
                    "status": "ok",
                    "primitive_atom_count": len(atoms),
                    "unknown_atom_count": unknown_atoms,
                    "feature_count": len(features),
                    "features": features,
                    "wall_time_s": time.perf_counter() - item_started,
                }
            )
            print(f"[{position}/{len(cifs)}] {cif.stem} ok", flush=True)
        except Exception as error:
            results.append(
                {
                    "structure": cif.stem,
                    "status": "failed",
                    "error": f"{type(error).__name__}: {error}",
                    "feature_count": 0,
                    "features": {},
                    "wall_time_s": time.perf_counter() - item_started,
                }
            )
            print(f"[{position}/{len(cifs)}] {cif.stem} failed: {error}", flush=True)
    hook.remove()
    feature_names = [f"unimof_cls_{index:03d}" for index in range(512)]
    report = {
        "schema_version": 1,
        "status": "transfer_embedding_research_evaluation",
        "dataset": str(args.dataset),
        "method": {
            "model": "Uni-MOF nanoporous material pretrained encoder",
            "checkpoint_path": str(args.checkpoint),
            "checkpoint_sha256": hashlib.sha256(args.checkpoint.read_bytes()).hexdigest(),
            "upstream_repo": "https://github.com/dptech-corp/Uni-MOF",
            "embedding": "final encoder CLS token",
            "dimension": 512,
            "primitive_cell": True,
            "coordinate_centering": True,
            "max_atoms": args.max_atoms,
            "seed": args.seed,
            "transfer_limit": "pretrained for MOF/COF adsorption; zeolite diffusion is out of domain",
        },
        "runtime": {
            "torch": torch.__version__,
            "device": "cpu",
            "structures": len(cifs),
            "successful": sum(item["status"] == "ok" for item in results),
            "failed": sum(item["status"] != "ok" for item in results),
            "wall_time_s": time.perf_counter() - started,
        },
        "feature_names": feature_names,
        "finite_structure_counts": {
            name: sum(
                item["features"].get(name) is not None
                and math.isfinite(item["features"].get(name))
                for item in results
            )
            for name in feature_names
        },
        "structures": results,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print(json.dumps(report["runtime"], indent=2))
    return 0 if report["runtime"]["failed"] == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
