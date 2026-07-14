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

Rows must have strictly increasing pressure and nondecreasing fugacity and
loading. Optional quantities use an empty field, `not_computed`, or
`not_applicable`; they must not use zero to mean missing. Occupancy, when
present, lies in `[0,1]`. This v1 adapter accepts one monotonic adsorption
branch; hysteresis branches must be imported separately.

Example:

```bash
tutrast adsorption \
  --isotherm isotherm.csv \
  --structure-id material-001 \
  --gas Kr/UFF \
  --source-program external-gcmc \
  --source-version 1.2.3 \
  --charge-version framework-q-v1 \
  --electrostatics-method ewald \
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
and SHA-256 hash. The external program, electrostatics, charge model, sampling
length, and force-field details of the GCMC run must be preserved alongside the
input CSV; this adapter does not infer missing provenance.

## Current boundary

The included Langmuir dataset is a deterministic synthetic analytical test. It
validates the import, derivative, uncertainty, loading-model, and type-separation
logic, but is not a public material benchmark. Backend launch/restart support,
pressure-dependent collective inputs, lattice-gas kMC, and a public
single-component benchmark remain V2.1 work.
