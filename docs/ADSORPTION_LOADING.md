# Single-component adsorption and loading

The `adsorption` command is the first V2.1 adapter. It imports an isotherm from
an external GCMC/CBMC calculation or a fitted/experimental source, computes a
single-component thermodynamic factor, and optionally applies an explicit
finite-loading diffusion model. It does not run an internal GCMC engine.

## Input contract

The adapter ID is `tutrast.single_component_isotherm_csv/v1`. CSV fields are:

```text
pressure_Pa,fugacity_Pa,loading_mol_per_kg,loading_standard_error,heat_kJ_per_mol,occupancy_fraction
```

Rows must have strictly increasing pressure and nondecreasing fugacity.
Loading may decrease for a surface-excess isotherm and is then flagged rather
than rejected. Optional quantities use an empty field, `not_computed`, or
`not_applicable`; they must not use zero to mean missing. Occupancy, when
present, lies in `[0,1]`. This v1 adapter accepts one monotonic adsorption
branch; hysteresis branches must be imported separately. `--loading-basis` is
mandatory. Thermodynamic factors are computed only from `absolute` loading;
surface-excess or net loading requires an explicit conversion first.

Example:

```bash
tutrast adsorption \
  --isotherm isotherm.csv \
  --structure-id material-001 \
  --gas Kr/UFF \
  --source-program external-gcmc \
  --source-version 1.2.3 \
  --source-kind simulation \
  --charge-version framework-q-v1 \
  --electrostatics-method ewald \
  --loading-basis absolute \
  --temperature 300 \
  --loading-model available-site \
  --D-self-infinite 1e-9 \
  --D-self-infinite-se 1e-11 \
  --D-collective 2e-9 \
  --D-collective-se 2e-11 \
  --output-prefix results/Kr_300K
```

Outputs are `Kr_300K_adsorption_result.json` and
`Kr_300K_loading_scan.csv`. The JSON contract is
`schemas/adsorption_result.schema.json`.

## Temperature, pressure, and loading batches

`adsorption-batch` consumes a versioned job manifest. Each row names one
temperature-specific isotherm and its diffusion inputs; the isotherm rows are
the pressure/loading scan. Required columns are:

```text
job_id,isotherm,structure_id,gas_model_id,temperature_K,source_program,source_version,source_kind,charge_version,electrostatics_method,loading_basis,loading_model,D_self_infinite_m2_per_s,D_self_infinite_standard_error,D_collective_m2_per_s,D_collective_standard_error,barrier_coefficient_kJ_per_mol
```

Run it with:

```bash
tutrast adsorption-batch \
  --manifest adsorption_jobs.csv \
  --output-prefix results/Kr_scan
```

The command writes each job independently, a batch JSON/CSV summary, and one
combined scan CSV keyed by `job_id`, temperature, pressure, and loading. A bad
job is recorded as `failed` while valid jobs are retained; partial failure
returns status 1. Manifest/format errors that prevent identifying jobs return
status 2. The batch schema is `schemas/adsorption_batch.schema.json`.

## Definitions and assumptions

The reported single-component thermodynamic factor is

```text
Gamma = d(ln fugacity) / d(ln loading)
```

estimated with local log secants. Endpoint values use one-sided secants and
interior values use the surrounding two rows. Loading standard errors are
propagated through this derivative by first-order error propagation. Henry's
coefficient is a screening estimate from the lowest positive-fugacity point;
it is not a zero-pressure fit unless the input point is already in the Henry
regime.

Finite-loading self diffusion is a named model, never an implicit relabeling:

- `none`: `D_self_loading` remains `not_computed`.
- `available-site`: `D_self_loading = D_self_infinite (1 - occupancy)`.
- `exponential-barrier`: an occupancy-linear barrier increment gives
  `D_self_loading = D_self_infinite exp[-a occupancy/(RT)]`.
- `lattice-gas-mean-field`: combines vacancy exclusion and the interaction
  barrier as `D_self_loading = D_self_infinite (1-occupancy)
  exp[-a occupancy/(RT)]`. It is a deterministic mean-field interface, not an
  interacting-particle kMC trajectory.

These are low-cost correction interfaces, not universal microscopic laws.
Crowding, shared bottlenecks, single-file motion, strong guest interactions,
or loading-sensitive pathways require lattice-gas kMC, EMD, or a higher layer.

`D_self_loading` is never used as `D_transport`. Transport diffusion is emitted
only when the user supplies a distinct collective diffusion input, using the
explicit conversion `D_transport = Gamma D_collective`. Without collective
information its status is `not_computed` and the reason is recorded.

## Force field and provenance

The result records the project-wide UFF + Greathouse contract with
Lorentz-Berthelot mixing: `O_carb = 70.5 K / 3.11 angstrom` and
`C = 47.0 K / 3.74 angstrom`. Imported adsorption data retain their source path
and SHA-256 hash. `source_kind=experiment` and
`force_field.source_application=not_applicable_experimental_source` make clear
that the force-field contract was not used to generate an experimental
reference isotherm. The
external program, electrostatics, charge model, sampling
length, and force-field details of the GCMC run must be preserved alongside the
input CSV; this adapter does not infer missing provenance.

## Public benchmark

`examples/run_nist_zeolite_y_benchmark.sh` imports the NIST interlaboratory
reference equation for surface-excess methane adsorption on RM 8850 zeolite Y
at 298.15 K (Nguyen et al., *Adsorption* 26, 1253--1266, 2020,
DOI `10.1007/s10450-020-00253-0`). Eleven fixture points reproduce the published
equation to a maximum absolute residual below `2e-15 mol/kg`.

This benchmark also exercises a physical guardrail: the reference loading is
surface excess and becomes weakly non-monotonic at high pressure. It is accepted
and flagged, while Henry, thermodynamic-factor, and transport-diffusion
calculation is refused until an absolute-loading conversion and defensible
methane fugacity are supplied. The fixture derivation and uncertainty
interpretation are recorded in
`tests/fixtures/adsorption/NIST_RM8850_BENCHMARK.md`.

## Current boundary

The included Langmuir dataset remains the deterministic analytical derivative
test; the NIST fixture is the public experimental import benchmark. Backend
launch/restart support, pressure-dependent collective inputs, and
interacting-particle lattice-gas kMC remain V2.1 work.
