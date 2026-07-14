# Direct NEMD transport adapter

The V2.3 `direct-transport` command imports repeated external NEMD time series,
tests stationarity and conservation, aggregates independent seeds, checks
driving-force linearity and finite-size sensitivity, and derives a direct
transport matrix when enough independent concentration-gradient directions are
available. It never converts a V2.2 model flux into a direct flux.

## Command

```bash
tutrast direct-transport \
  --manifest nemd_runs.csv \
  --series nemd_timeseries.csv \
  --components Kr:0.5,Xe:0.5 \
  --selectivity Kr/Xe \
  --temperature 300 \
  --feed-pressure 100000 \
  --permeate-pressure 10000 \
  --direction x \
  --source-program external-nemd-engine \
  --source-version 1.0 \
  --source-kind simulation \
  --charge-version framework-q-v1 \
  --electrostatics-method ewald \
  --output-prefix results/Kr_Xe
```

All simulation-source data are required to use the project force-field
contract: UFF + Greathouse, Lorentz--Berthelot mixing, `O_carb` 70.5 K/3.11
angstrom, and `C` 47 K/3.74 angstrom. Charge and electrostatics identifiers are
mandatory. Synthetic validation data explicitly record that the force-field
contract is not applicable.

## Input adapter

The run manifest is:

```text
run_id,drive_id,drive_scale,system_length_angstrom,membrane_thickness_angstrom,report_condition,framework_mode,seed
```

Rows with the same drive, scale, and system length are independent repeats.
Exactly one condition group must have `report_condition=1`; the bit is normally
set on every repeat in that group. `drive_id` labels an independent gradient
direction and `drive_scale` labels proportional driving strengths. At least two
scales per direction are needed for the linear-response check, and at least two
system lengths per direction/scale are needed for the finite-size check.

The long-form time series is:

```text
run_id,time_ps,component_id,flux_feed_mol_per_m2_s,flux_permeate_mol_per_m2_s,concentration_feed_mol_per_m3,concentration_permeate_mol_per_m3,control_mass_mol
```

Every run/component requires at least four strictly increasing samples. Flux is
positive in the declared transport direction. The concentration gradient is
computed as `(c_permeate-c_feed)/membrane_thickness` in mol/m4. Ambiguous units
are rejected rather than inferred.

## Validation and statistics

The final tail fraction is analyzed per component. The adapter reports:

- relative flux drift over the fitted tail;
- relative control-volume mass drift;
- feed/permeate flux conservation residual;
- time-series mean and diagnostic standard error;
- repeat mean, between-seed standard error, and Student-t 95% interval;
- through-origin flux-versus-drive `R2`;
- relative flux change between the two largest system sizes.

Default thresholds are 5% flux drift, 1% mass drift, 5% conservation residual,
`R2 >= 0.98`, 10% finite-size difference, and two independent repeats. All are
configurable from the CLI. If the report condition is nonstationary,
nonconservative, under-repeated, nonlinear, or finite-size-sensitive, status is
`unconverged` and `alpha_flux` is `not_computed`.

For a validated report condition, direct flux selectivity is exactly
`(J_i/J_j)/(x_i_feed/x_j_feed)`. Its standard error uses independent repeat-flux
errors. Given at least one full-rank set of independent gradient directions at
the report scale and size, the adapter solves `J = -D_transport grad(c)` and
emits the full matrix, including cross terms.

## Outputs and limits

```text
<out>_direct_transport.json
<out>_direct_runs.csv
<out>_direct_conditions.csv
<out>_direct_matrix.csv
<out>_direct_transport_visualization.svg
```

The JSON validates against `schemas/direct_transport.schema.json` and hashes
both raw inputs. This adapter validates standardized external output; it does
not yet generate engine-specific input decks, launch a named MD engine, correct
for time autocorrelation within one trajectory, or replace independent seeds
with pseudoreplicates. Decision-grade use therefore requires genuinely
independent runs and retained engine-native raw artifacts.
