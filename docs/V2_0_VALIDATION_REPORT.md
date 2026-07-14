# V2.0 core validation report

## Verdict

The V2.0 core gates pass on commit
`fba16834d7afdcce13c31b48f67803081cd9ab62`. This is not the final V2.0
acceptance result: the canonical MIP-203 Kr/Xe potential grids and matching
process assets are not present in this repository, so the MIP-203 acceptance
gate remains pending. Synthetic Kr/Xe examples are workflow tests and are not
reported as physical MIP-203 results.

## Reproduction

Run the complete gate from the repository root:

```bash
scripts/run_v2_core_gates.sh
jsonschema -i validation_reports/v2_core_validation.json \
  schemas/v2_core_validation.schema.json
```

The script creates fresh Release builds with OpenMP both disabled and enabled,
runs all tests, runs the independent Kr/Xe path-comparison example, validates
path, deterministic diffusion, kMC, uncertainty, conformer, adsorption,
mixture, direct-transport, workflow, comparison, and convergence outputs when
the `jsonschema` CLI is available, and records hashes, wall time, and peak
resident memory. Generated build trees are intentionally ignored by Git.

## Environment and results

- Compiler: GCC 15.2.0.
- CPU: AMD Ryzen 9 9950X3D 16-Core Processor.
- GPU present: NVIDIA GeForce RTX 5090, driver 610.62. The V2.0 core gate is a
  CPU test and does not claim GPU acceleration.
- Release, OpenMP disabled: 39/39 tests passed.
- Release, OpenMP enabled: 40/40 tests passed. The extra test is the OpenMP
  conformer-parallel determinism check.
- Schema validation: passed for all outputs enumerated in the reproduction
  section, including computed and explicit unavailable result semantics.
- Fixed grid force field: UFF + Greathouse, Lorentz-Berthelot mixing;
  `O_carb = (70.5 K, 3.11 angstrom)` and
  `C = (47.0 K, 3.74 angstrom)`. Neutral noble-gas grids explicitly record that
  electrostatics are not included.

The complete machine-readable record, including input SHA-256 hashes, is
`validation_reports/v2_core_validation.json`.

## Gate cost

| Gate | Wall time | Peak RSS |
|---|---:|---:|
| Configure, OpenMP off | 2.12 s | 30.8 MiB |
| Build, OpenMP off (`-j2`) | 14.90 s | 200.7 MiB |
| Test, OpenMP off | 1.47 s | 20.5 MiB |
| Configure, OpenMP on | 2.35 s | 31.0 MiB |
| Build, OpenMP on (`-j2`) | 15.58 s | 199.8 MiB |
| Test, OpenMP on | 1.45 s | 20.4 MiB |
| Synthetic Kr/Xe paired workflow | 0.01 s | 7.7 MiB |

These figures describe the gate commands, not maximum aggregate memory across
all concurrently running compiler children. Algorithm-scale measurements are
reported separately in `docs/PERFORMANCE.md`: the deterministic periodic
Markov solver takes 221.92 ms and 102,672 KiB for 100,000 states and 200,000
edges; the recorded 102,412,305-event kMC validation improves from 1.93 s at
one thread to 0.28 s at eight threads (6.9x); and the 36^3, 30-path end-to-end
path/QC case takes 16.96 s and 71.7 MiB.

## Remaining acceptance boundaries

- MIP-203: not run because canonical Kr/Xe inputs are absent. Supplying those
  inputs is required before checking the MIP-203 acceptance task.
- PLUMED: reference ordering, PDB weights, and generated configuration syntax
  pass internal smoke tests. A PLUMED executable is not installed, so no
  external PLUMED runtime test is claimed.
- V2.1--V2.3 have separate validation reports. The external rigid/flexible
  mixture transport comparison remains pending; synthetic direct-transport
  equation recovery is not substituted for that physical validation.
