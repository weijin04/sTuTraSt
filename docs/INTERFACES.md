# Program interfaces

sTuTraSt keeps one C++17 implementation of the scientific methods and exposes
it through four non-overlapping interfaces. No interface renames an infinite-
dilution self-diffusion result as transport diffusion.

## Command line

Run `tutrast --help` for the command list and `tutrast <command> --help` for
stage-specific options. The original no-subcommand invocation remains the
legacy-compatible analysis mode. New work should use the explicit commands:

```text
analyze, pes-grid, path, diffusion, ensemble, adsorption, mixture,
direct-transport, convergence, compare-probes, workflow
```

Each scientific stage writes its versioned JSON result plus stage-specific CSV,
PDB, or trajectory files. The corresponding contracts are in `schemas/`.

## Configuration and batch manifests

Configuration is file based and versioned. `workflow` consumes the ordered CSV
manifest documented in `MULTIFIDELITY_WORKFLOW.md`; each task refers to a plain
arguments file containing one exact CLI token per line. Adsorption, conformer,
convergence, direct-transport, and mixture stages also accept their documented
CSV manifests. This keeps configuration auditable and avoids a second set of
scientific defaults hidden in a scripting layer.

The unified workflow supports restart counts, parent dependencies, failure
isolation, typed `not_computed` values, immutable content-addressed caching, and
machine- and human-readable summaries. Ready tasks run concurrently up to
`--jobs N` while result ordering remains the manifest order.

## Python

`python/tutrast_client.py` is an optional dependency-free subprocess interface.
It passes exact argument tokens without a shell and returns command, exit status,
stdout, and stderr. See `python/README.md`. Python is not required to build or
run the C++ core.

## Shell scripts and one-command examples

The scripts below are executable entry points rather than pseudocode:

```bash
examples/run_multifidelity_workflow.sh example_output/workflow
examples/run_kr_xe_pair.sh example_output/kr_xe
examples/run_reference_transport_validation.sh
examples/run_mip203_kr_xe.sh canonical_asset_dir example_output/mip203
examples/grid_to_plumed.sh example_output/plumed
examples/grid_to_diffusion.sh case_dir example_output/diffusion
```

The first demonstrates a cached multi-stage workflow. The Kr/Xe inputs are
explicitly synthetic regression fixtures, not MIP-203 predictions. The public
reference script checks rigid FAU and restrained-flexible MEFMEQ aggregate
transport evidence. The MIP-203 runner requires external canonical CIF/grid/
process assets and refuses the bundled synthetic pair. The PLUMED script
exercises the complete grid-to-reference export path. See `examples/README.md`
for the evidence level of every runnable example.

## External literature evaluation

`scripts/evaluate_tutrast_2019.py` runs the public CH4/all-silica-zeolite
benchmark against its independent MD reference. The 1.1 GB extracted grids are
intentionally external to Git; pass the extracted Materials Cloud dataset with
`--dataset`, the built executable with `--binary`, and a report path with
`--output`. The runner uses the paper-matched 500 K DS5 parameters by default,
records every seed and timeout, and supports checkpoint restart with `--resume`.
See `TUTRAST_2019_ACCURACY.md` for the exact claim boundary.

`scripts/evaluate_uos_probe_topology.py` is a self-contained real-crystal
Kr/Xe production-path check. It generates six grid resolutions per probe,
verifies the 10 kJ/mol topology rank, extracts independently reversible
periodic edges, and creates framework-aware PLUMED references. Its bundled
UOS/force-field inputs are under `validation_inputs/uos_kr_xe`; see
`PRODUCTION_AND_IONIC_EVIDENCE.md` for the scientific claim boundary.

## Exit status and failure behavior

An individual command returns zero only when its requested computation and
required validation complete. Some scientifically unconverged computations use
a distinct nonzero status while retaining their diagnostic JSON. `workflow`
records task failures, continues independent branches by default, and marks
dependent tasks `dependency_failed`; `--fail-fast` changes only scheduling, not
the scientific result semantics.
