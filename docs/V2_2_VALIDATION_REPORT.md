# V2.2 mixture-transport validation report

## Verdict

The V2.2 mixture scope passes on commit
`c545310fa920d24e7b072ac20f2fff8e02d988db`. The machine-readable snapshot is
`validation_reports/v2_2_validation.json` and validates against
`schemas/v2_2_validation.schema.json`.

## Covered behavior

- Complete mixture loading, pore/feed composition, competition, thermodynamic
  factor, framework-friction, and pair-exchange-friction import.
- Maxwell--Stefan flux with every component-exchange term retained.
- Independent Onsager symmetry, positive-semidefinite, eigenvalue, and
  cross-correlation validation; invalid matrices do not emit flux.
- Separate adsorption, framework-mobility, estimated-permeability,
  Maxwell--Stefan-flux, and Onsager-flux selectivities.
- First-order propagation of loading, factor-matrix, friction, and Onsager
  standard errors into flux and flux selectivity.
- L4-to-L5/L6 decisions for strong competition, pore/feed mismatch, significant
  exchange/cross correlation, single-file motion, and unstable selectivity.
- Fixed UFF + Greathouse simulation contract with Lorentz--Berthelot mixing,
  `O_carb` 70.5 K/3.11 angstrom, `C` 47 K/3.74 angstrom, and explicit charge and
  electrostatics provenance. Synthetic inputs are marked force-field-not-applicable.

## Verification

A fresh Release build-tree run on the recorded commit produced:

- OpenMP disabled: 33/33 tests passed.
- OpenMP enabled: 34/34 tests passed.
- Mixture result schema: passed for weak and strong synthetic cases.
- OpenSpec strict validation: passed.
- Legacy output regression: passed in both Release configurations.

The weak two-component fixture retained L4. It produced an exchange-friction
flux-change fraction of 0.123066, Maxwell--Stefan flux selectivity 2.125 +/-
0.04731 standard error, and Onsager flux selectivity 2.54386 +/- 0.05399. The
strong-competition/single-file fixture upgraded to L6 and produced a
Maxwell--Stefan flux selectivity of 0.542208 +/- 0.01558. Tests also reject a
nonsymmetric Onsager matrix, reject a symmetric indefinite Onsager matrix, and
reject incomplete/asymmetric component-exchange coefficients.

The dense synthetic benchmark reports 0.000410 ms per two-component solve and
0.292553 ms per 128-component solve, with 4,104--5,384 KiB process peak RSS.
These timings exclude GCMC/EMD generation and file I/O; they measure the
deterministic mixture analysis only. The Release build used a fresh build tree
but a warm compiler cache, so build times are recorded for audit and are not
claimed as uncached compilation performance.

## Remaining boundary

V2.2 imports mixture GCMC/linear-response results; it does not yet launch a
mixture GCMC engine or generate decision-grade membrane flux. Maxwell--Stefan
and Onsager outputs are model fluxes under the supplied homogeneous driving
gradient. Direct feed/permeate steady flux, mass conservation, finite-size,
linear-response, and repeated-run diagnostics remain V2.3 scope. The synthetic
fixtures validate equations and guardrails, not Kr/Xe or material performance.
