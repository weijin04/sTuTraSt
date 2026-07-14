# Continue — sTuTraSt multi-fidelity delivery closure

## Last action

Committed `72737a9` (`Complete portable validation and parallel workflow gates`).
The macOS release gate then rebuilt OpenMP OFF/ON from that commit: 43/43 and
44/44 tests passed, all generated schemas and SVGs passed, and the traceable
reports were refreshed under `validation_reports/`. Ready workflow tasks now
run with `--jobs`; the 64-task Apple M4 Pro check measured 1.97x at four jobs.
Rigid FAU and restrained-flexible MEFMEQ aggregate transport reference checks
also pass with explicit provenance and limitations.

## Next action

Obtain the approved canonical MIP-203 asset set and run
`examples/run_mip203_kr_xe.sh ASSET_DIR OUTPUT_DIR`, then review its hashes and
provenance before closing the two MIP-specific OpenSpec acceptance items.

## Why

All repository-owned delivery tasks are complete. MIP-203 physical acceptance
cannot be reproduced from a CIF or published barrier alone; it requires the
project's matching Kr/Xe potential grids, basis/TS records, processes and
convergence manifest.

## Open threads

- `add-multifidelity-separation-platform` is 35/35 complete.
- `add-periodic-path-diffusion-suite` remains 58/60: 9.6 MIP-203 acceptance
  and the MIP-inclusive part of 9.7 require external canonical assets.
- The public 2026 MIP-203-Suc paper reports Kr/Xe barriers, but those published
  aggregates are not the suite's required cube/basis/TS/process fixture.
- PLUMED syntax/reference smoke passes; external PLUMED runtime acceptance is
  still environment-dependent because no PLUMED executable is installed.

## Do not

- Do not modify or relabel default legacy outputs; V2 sidecars remain explicit opt-in only.
- Do not report synthetic Kr/Xe fixtures as MIP-203 predictions or adapter timings as MD speed.
- Do not average conformer barriers or rename self diffusion as transport diffusion.
- Keep the fixed simulation force field UFF + Greathouse, Lorentz--Berthelot, with `O_carb` 70.5 K/3.11 A and `C` 47 K/3.74 A; preserve charge/electrostatics provenance.
