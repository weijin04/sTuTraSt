# V2.1 single-component validation report

## Verdict

The V2.1 single-component adsorption and finite-loading scope passes on commit
`2b13d8eab8abe08d040ac4c2dad3cc7e3686d11b`. The machine-readable snapshot is
`validation_reports/v2_1_validation.json` and validates against
`schemas/v2_1_validation.schema.json`.

## Covered behavior

- Versioned single-component isotherm import with pressure, fugacity, loading,
  heat, occupancy, uncertainty, source kind, loading basis, and provenance.
- Henry and thermodynamic-factor calculation only for absolute loading.
- Available-site, occupancy-barrier, and mean-field lattice-gas corrections.
- Distinct `D_self_loading`, `D_collective`, and `D_transport` outputs.
- Temperature/pressure/loading manifest scans with combined output, stable job
  order, failure isolation, and stale-output removal.
- UFF + Greathouse simulation contract with Lorentz--Berthelot mixing and the
  fixed `O_carb` and `C` parameters.

## Verification

Fresh Release gates on the recorded commit produced:

- OpenMP disabled: 31/31 tests passed.
- OpenMP enabled: 32/32 tests passed.
- Adsorption result and batch summary schemas passed.
- Two-temperature synthetic batch: 300 K and 350 K, four pressure/loading
  points per temperature; partial-failure isolation passed.

The public benchmark samples the NIST RM 8850 zeolite-Y methane reference
equation at 298.15 K from Nguyen et al., DOI
`10.1007/s10450-020-00253-0`. All 11 fixture points reproduce the published
equation within the asserted `2e-15 mol/kg` absolute residual bound.

The NIST quantity is surface-excess loading, not absolute adsorption. The test
therefore also proves that sTuTraSt accepts and flags its high-pressure decline
but does not report Henry, a thermodynamic factor, or transport diffusion from
that dataset. Pressure is copied into the fixture's fugacity column only to
exercise the importer; it is explicitly not claimed as an accurate 7.5 MPa
methane fugacity.

## Remaining boundary

V2.1 does not yet launch an external GCMC executable, perform an
interacting-particle lattice-gas kMC simulation, or accept pressure-dependent
collective diffusion within one isotherm file. The validated external adapter
imports GCMC/CBMC, experimental, fitted, or synthetic results with explicit
source provenance. V2.2 mixture transport is a separate next-stage scope.
