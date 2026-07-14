# V2.3 direct-transport adapter validation report

## Verdict

The generic external NEMD time-series adapter, repeated-run statistics, direct
transport result pipeline, and public aggregate reference gate pass on commit
`72737a98f60cbc19f4693fc9591aada0b90183be`. The machine-readable snapshot is
`validation_reports/v2_3_validation.json` and validates against
`schemas/v2_3_validation.schema.json`.

## Covered behavior

- Explicit feed/permeate pressure, composition, temperature, membrane direction,
  membrane thickness, system length, framework mode, source program/version,
  and independent random seed provenance.
- Per-component tail stationarity, control-mass drift, and feed/permeate flux
  conservation diagnostics.
- Independent-repeat mean, standard error, and Student-t 95% interval.
- Through-origin linear-response tests over multiple drive strengths.
- Finite-size comparison over multiple system lengths.
- Full concentration-gradient transport matrix with cross terms when the drive
  set is full rank.
- Direct feed-normalized flux selectivity without overwriting adsorption,
  diffusion, or V2.2 estimated-permeability selectivities.
- Fixed UFF + Greathouse simulation-source contract and explicit charge and
  electrostatics provenance.

## Verification

A fresh Release build-tree run on the recorded commit produced:

- OpenMP disabled: 43/43 tests passed.
- OpenMP enabled: 44/44 tests passed.
- Direct-transport JSON schema: passed.
- Public aggregate transport schema: passed.
- Legacy output regression: passed in both configurations.
- OpenSpec strict validation: passed.

The deterministic binary fixture comprises 16 runs, two independent seeds,
two drive directions, two drive strengths, two system lengths, 20 time samples,
and two components. It recovered

```text
D_transport = [[1.000000003e-10, 2.000000005e-11],
               [1.000000003e-11, 8.000000020e-11]] m2/s
```

from the injected `[[1e-10,2e-11],[1e-11,8e-11]] m2/s` matrix. The direct flux
selectivity was 5.66667 with standard error 0.08014 and Student-t 95% interval
[4.64842, 6.68491]. Linear-response R2 was 1 and the finite-size difference was
zero by construction.

Negative tests independently make the report condition nonstationary,
nonconservative, nonlinear in driving strength, and finite-size-sensitive. Each
case becomes `unconverged`; no final `alpha_flux` is emitted for nonstationary
or nonconservative report data.

On Apple M4 Pro with Apple Clang 21 Release/OpenMP enabled, the 16-run/640-sample
end-to-end adapter took 3.569 ms per invocation over 100 separate CLI executions
and 3,024 KiB peak RSS in a separate single execution. This excludes NEMD
trajectory generation and measures adapter analysis plus I/O.

## Public reference gate

The rigid case checks digitized published model lines against NEMD Onsager
points for n-butane/ethane in siliceous FAU at 300 K. Twelve `L11`, `L22`, and
cross-`L12` checks pass the documented 0.20 plot-unit digitization tolerance.
The restrained-flexible case imports the published equimolar H2/CH4 MEFMEQ
NEMD permeabilities of 3000 and 220 barrer and verifies the direct ratio
13.6364. Full provenance and per-check errors are in
`validation_reports/reference_transport_validation.json`.

## Remaining boundary

The adapter is engine-neutral and validates standardized external time series;
it does not yet create or launch engine-specific input decks. The current
within-trajectory error is a diagnostic naive standard error, while final
intervals use independent-run variation. Engine-native trajectories must be
retained for autocorrelation-aware reanalysis. The public cases are aggregate
checks, not independent reruns of either paper, and the MEFMEQ framework was
tethered rather than fully flexible.
