# Known limits

These limits are part of the result contract. They must not be hidden by a
confidence grade or replaced with a zero-valued result.

## Physical validation

- The independent 2019 CH4/all-silica-zeolite benchmark establishes 92.0%
  factor-of-ten accuracy for MD-diffusive directions only at 500 K with a
  rigid host and the shared UFF+TraPPE model. It is computational MD evidence,
  not experimental validation, and does not establish accuracy for MOFs,
  flexible hosts, finite loading, mixtures, or orientable/charged guests. See
  `TUTRAST_2019_ACCURACY.md`.
- The real-UOS Kr/Xe validation establishes reproducible probe-dependent
  topology and PLUMED-ready periodic path generation, including a stable
  10 kJ/mol topology-rank change from Kr 3D to Xe 2D over six grid spacings.
  It is a rigid LJ calculation, not experimental UOS selectivity or a new
  accuracy percentage. See `PRODUCTION_AND_IONIC_EVIDENCE.md`.
- The complete multiparticle Metropolis Monte Carlo correction from published
  Ionic TuTraSt is not implemented. Current loading adapters must not be
  relabeled as Ionic TuTraSt.
- Canonical MIP-203 Kr/Xe potential grids, basin/TS files, and process crossing
  data are absent. The bundled Kr/Xe pair is a synthetic workflow regression,
  not a MIP-203 prediction.
- The [2026 MIP-203-Suc publication](https://doi.org/10.1038/s41467-025-67537-3)
  reports experimental separation and CI-NEB barriers, but article aggregates
  are not interchangeable with the matching cube/basis/TS/process fixture
  required by this path-regression gate.
- Public aggregate mixture-transport checks cover rigid siliceous FAU and a
  restrained-flexible MEFMEQ membrane. They validate digitized model/NEMD
  agreement and lossless import of reported permeabilities, respectively; no
  engine-native trajectories or independent reproduction inputs are bundled.
- The fixed simulation force-field contract is UFF + Greathouse with
  Lorentz--Berthelot mixing, `O_carb` 70.5 K/3.11 angstrom and `C` 47 K/3.74
  angstrom. Imported external results retain their own provenance and are not
  relabeled as this force field.

## Simulation backends

- Adsorption, mixture, and direct-transport adapters import standardized
  external results; they do not launch a GCMC, EMD, or NEMD engine.
- Direct-transport final intervals use independent-run variation. The current
  within-trajectory standard error is diagnostic and is not an
  autocorrelation-corrected production error bar.
- PLUMED reference ordering, weights, and generated syntax have an internal
  smoke test. No PLUMED executable is installed in the validation environment,
  so runtime acceptance is not claimed.

## Workflow and scale

- Workflow CSV has no quoted-field parser; fields and paths cannot contain
  commas. Arguments files avoid shell parsing and contain one token per line.
- Workflow-ready DAG tasks can run concurrently with `--jobs`; the default is
  one task. Nested OpenMP/thread settings remain the user's responsibility, so
  oversubscription can erase parallel gains.
- The immutable cache restores all regular files sharing a task output prefix;
  files written elsewhere by an external adapter are not discovered automatically.
- The mixture solver is dense and cubic in component count. This is suitable
  for ordinary gas mixtures, not hundreds of components.
- Large cube input is streamed during parsing, but the final scalar grid is
  resident in memory. General memory-mapped or out-of-core path search is not
  implemented.
- Coarse/fine path acceleration is validated for correctness on small fixtures;
  large-grid acceleration depends on corridor selectivity and has not been
  generalized into a guaranteed speedup claim.

## Reporting

- Path, diffusion, kMC uncertainty, mixture separation, direct transport, and
  upgrade-decision SVGs are generated automatically. The HTML workflow report
  remains a task/cache/provenance summary and does not yet aggregate pore-network,
  conformer-distribution, pressure-scan, and loading-scan plots into one dashboard.
- Physical outputs absent at a stage are `not_computed` or `not_applicable`;
  failed work is `failed`. These states are distinct from numerical zero.
