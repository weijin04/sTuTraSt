# V2.0 core validation report

## Verdict

The V2.0 core gates pass on commit
`72737a98f60cbc19f4693fc9591aada0b90183be`. This is not the final MIP-203
acceptance result: the canonical MIP-203 Kr/Xe potential grids and matching
process assets are not present in this repository, so the MIP-203 acceptance
gate remains pending. Synthetic Kr/Xe examples are workflow tests and are not
reported as physical MIP-203 results.

## Reproduction

Run the complete gate from the repository root:

```bash
scripts/run_v2_core_gates.sh
scripts/validate_json_schema.sh validation_reports/v2_core_validation.json \
  schemas/v2_core_validation.schema.json
```

The script creates fresh Release builds with OpenMP both disabled and enabled,
runs all tests, public aggregate transport checks, workflow parallel benchmark,
and the independent Kr/Xe path-comparison example. It validates path,
deterministic diffusion, kMC, uncertainty, conformer, adsorption, mixture,
direct-transport, workflow, comparison, and convergence outputs through
`jsonschema`, Python `jsonschema`, or pinned AJV, and records hashes, wall time,
and peak resident memory. Generated build trees are intentionally ignored by
Git.

## Environment and results

- Compiler: Apple Clang 21.0.0.
- CPU/GPU: Apple M4 Pro. The V2.0 core gate is a CPU test and does not claim
  GPU acceleration.
- Release, OpenMP disabled: 43/43 tests passed.
- Release, OpenMP enabled via Homebrew `libomp`: 44/44 tests passed. The extra
  test is the OpenMP conformer-parallel determinism check.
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
| Configure, OpenMP off | 1.09 s | 44.0 MiB |
| Build, OpenMP off (`-j2`) | 30.63 s | 243.2 MiB |
| Test, OpenMP off | 2.94 s | 21.3 MiB |
| Configure, OpenMP on | 1.48 s | 44.0 MiB |
| Build, OpenMP on (`-j2`) | 32.99 s | 248.1 MiB |
| Test, OpenMP on | 2.98 s | 20.8 MiB |
| 64-task workflow parallel benchmark | 1.46 s | 14.6 MiB |
| Synthetic Kr/Xe paired workflow | 0.01 s | 6.8 MiB |
| Public aggregate transport reference gate | 0.03 s | 23.7 MiB |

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
- V2.1--V2.3 have separate validation reports. The rigid FAU and restrained-
  flexible MEFMEQ comparisons pass as aggregate public-reference checks; they
  do not replace engine-native trajectories or independent reproduction runs.
