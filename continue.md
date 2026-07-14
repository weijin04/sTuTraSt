# Continue — sTuTraSt production and scientific validation

## Latest accuracy work (2026-07-15)

The original-paper 500 K CH4/zeolite MD benchmark is now evaluated with
crystal-grouped residual ML and optional Zeo++/molSimplify/Uni-MOF features.
Geometry/RAC plus TabPFN-OOD reaches log-RMSE `0.372`, log-MAE `0.293`, and
Spearman `0.697`; the stable improvement over the affine baseline is ranking,
not yet every absolute-error metric. Uni-MOF alone degrades accuracy and is not
a candidate. TabPFN-v3 remains research-only because its license prohibits
production/commercial use. Open classical models do not yet beat the affine
baseline reliably on the small 197-direction set.

Two independent MD datasets were added as separate evidence rather than mixed
with the 500 K labels: 4194 pure-silica zeolites at 298 K and 72 flexible SOD
ZIFs with 13 gases. The former gives open gradient boosting log-RMSE `0.361`
and log-R2 `0.904`; the latter shows that unseen-gas absolute errors remain much
worse than unseen-framework errors. See `docs/TABPFN_RESEARCH_EVALUATION.md`,
`docs/EXTERNAL_MD_BENCHMARKS.md`, and the corresponding machine reports.

## Last action

Completed the two requested production proofs on a real public UOS crystal.
From CIF and independent Kr/Xe LJ grids, the 0.15 A breakthrough energies are
Kr `6.25/3.00/2.50` and Xe `28.00/3.75/4.75 kJ/mol`; at 10 kJ/mol the
accessible topology changes from rank 3 to rank 2 at all six tested grid
spacings. Selected `(+1,0,0)` process edges were independently solved forward
and reverse with identical barriers, inverse winding, full path QC, and
framework-aware PLUMED export.

The reproducible runner, inputs, machine report, and interpretation are in
`scripts/evaluate_uos_probe_topology.py`, `validation_inputs/uos_kr_xe/`,
`validation_reports/real_probe_uos_topology.json`, and
`docs/PRODUCTION_AND_IONIC_EVIDENCE.md`.

## Next action

For gas/MOF acceptance, obtain the approved canonical MIP-203 asset set and run
`examples/run_mip203_kr_xe.sh ASSET_DIR OUTPUT_DIR`, then review its hashes and
provenance before closing the two MIP-specific OpenSpec acceptance items. For
the next substantive theory increment, implement the published Ionic TuTraSt
stoichiometric multiparticle MMC correction and reproduce its same-model MD
benchmark; the current loading adapters are not that method.

## Why

The real-UOS result closes the generic real-crystal path and probe-topology
evidence gap. It deliberately does not convert a rigid LJ calculation into an
experimental accuracy claim. MIP-203 physical acceptance still requires the
matching Kr/Xe potential grids, basis/TS records, processes and convergence
manifest; Ionic TuTraSt requires a new scientific implementation rather than a
renaming of existing adapters.

## Open threads

- `add-multifidelity-separation-platform` is 35/35 complete.
- `add-periodic-path-diffusion-suite` remains 58/60: 9.6 MIP-203 acceptance
  and the MIP-inclusive part of 9.7 require external canonical assets.
- The public 2026 MIP-203-Suc paper reports Kr/Xe barriers, but those published
  aggregates are not the suite's required cube/basis/TS/process fixture.
- PLUMED syntax/reference smoke passes; external PLUMED runtime acceptance is
  still environment-dependent because no PLUMED executable is installed.
- Published Ionic TuTraSt reports overall same-model MD agreement increasing
  from 82% to 98% and nonzero-direction agreement from 17/42 to 41/42 after
  the MMC loading correction. This is literature evidence, not a current
  repository capability.

## Do not

- Do not modify or relabel default legacy outputs; V2 sidecars remain explicit opt-in only.
- Do not report synthetic Kr/Xe fixtures as MIP-203 predictions or adapter timings as MD speed.
- Do not average conformer barriers or rename self diffusion as transport diffusion.
- Keep the fixed simulation force field UFF + Greathouse, Lorentz--Berthelot, with `O_carb` 70.5 K/3.11 A and `C` 47 K/3.74 A; preserve charge/electrostatics provenance.
- Do not call the UOS TraPPE-zeo validation UFF+Greathouse; it is an imported,
  explicitly labeled validation model.
