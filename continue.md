# Continue — sTuTraSt independent accuracy evaluation

## Last action

Ran the complete public 2019 CH4/all-silica-zeolite benchmark at the
paper-matched 500 K DS5 conditions. Long kMC sampling gives strict 184/200 =
92.0% factor-of-ten accuracy against independently simulated MD directions,
with a structure-bootstrap 95% interval of 87.3--96.1%. The current C++ output
also reproduces 202/205 archived positive TuTraSt directions within a factor of
ten and 341/342 breakthrough energies within 0.1 kJ/mol. Reports and the claim
boundary are in `validation_reports/tutrast_2019_accuracy_summary.json` and
`docs/TUTRAST_2019_ACCURACY.md`.

The evaluation exposed and fixed integer overflow on real finite repulsive
grid spikes, avoided full-grid scans at every energy level, and made detailed
legacy logs opt-in through `TUTRAST_VERBOSE=1`.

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
