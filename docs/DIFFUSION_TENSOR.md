# Deterministic diffusion tensor and kMC validation

`tutrast diffusion` reads a reusable periodic continuous-time Markov network.
The default result is the deterministic cell-problem solution; kMC is an
explicit statistical cross-check and never replaces the analytical tensor.

## Input

`network_states.csv` contains `state_id`, wrapped fractional coordinates,
free energy in kJ/mol, and equilibrium probability. `network_edges.csv`
contains directed rates in s^-1, an integer periodic crossing vector, and an
optional transmission coefficient `kappa`. `cell.dat` contains the full 3 by 3
row-major cell matrix in angstrom. Fractional lattice vectors are its columns.

The project force-field preset is `UFF+Greathouse/uff-greathouse-v1` with
Lorentz--Berthelot mixing: framework carboxylate O uses 70.5 K and 3.11 A,
and framework type `C` uses 47 K and 3.74 A. Network files remain responsible
for provenance linking rates to that preset, charge version, and electrostatic
method.

## Commands

Compatibility analysis can now export a normalized network explicitly without
changing any default legacy output:

```sh
tutrast analyze --export-basin-labels basin_labels.csv \
  --export-network-prefix normalized
tutrast diffusion \
  --states normalized_T300_network_states.csv \
  --edges normalized_T300_network_edges.csv \
  --cell normalized_T300_cell.dat --temperature 300 \
  --output-prefix Kr_300
```

The export writes one set per temperature. Legacy rates already contain the
historical transmission coefficient 0.5, so the exporter records the
pre-transmission rate and `kappa=0.5`; `diffusion` reconstructs the exact used
rate once. Equilibrium probabilities are the unique stationary distribution
of that continuous-time rate matrix, and relative free energies are
`-RT ln(pi/pi_max)`. This choice is recorded in `*_network_meta.json`, together
with input hashes and units. It does not invent basin free energies absent from
the historical file format. Detailed-balance residuals remain an independent
audit rather than being forced to zero.

For a case directory already containing `input.param` and `grid.cube`, the
complete compatibility-grid to deterministic self-diffusion flow is:

```sh
examples/grid_to_diffusion.sh case_dir results/grid_diffusion
```

```sh
tutrast diffusion --states network_states.csv --edges network_edges.csv \
  --cell cell.dat --temperature 298 --output-prefix Kr_298

tutrast diffusion --states network_states.csv --edges network_edges.csv \
  --cell cell.dat --validate-with-kmc --kmc-runs 128 \
  --kmc-events 20000 --kmc-seed 5489 --kmc-threads 8 \
  --output-prefix Kr_298_checked
```

The kMC validator uses exact waiting times `-log(u)/sum(k)`, unwrapped
Cartesian jumps, full diagonal and cross MSD terms, logarithmic observation
times, automatic diffusive-window selection, contiguous run blocks, and a
run-level bootstrap. High-degree states use an alias table; low-degree states
use cumulative rates. Independent random streams are derived from the master
seed and run index, so numerical output is invariant to OpenMP thread count.
Full event histories are omitted by default; `--kmc-full-trajectories` enables
them explicitly. The estimated working memory is printed before simulation.

## Output and interpretation

- `diffusion_tensor.json`: deterministic `D_self_infinite` in m^2/s, principal
  values/directions, dimensionality, winding and solver diagnostics.
- `diffusion_eigenvectors.csv`: principal axes.
- `detailed_balance_report.csv`: per-edge logarithmic residuals.
- `kmc_validation.json`: kMC tensor, 95% intervals, block standard errors,
  relative differences, fit quality, convergence and warnings.
- `kmc_msd.csv`: MSD_x/y/z, cross terms, apparent tensor versus time, and fit
  residuals.
- `uncertainty_report.json`: statistical method and convergence summary.
- `kmc_trajectories.csv`: optional event history only when requested.
- `diffusion_visualization.svg`: principal-direction tensor glyph and normalized
  principal diffusivities.
- `uncertainty_visualization.svg`: analytical/kMC comparison with run-bootstrap
  95% intervals when kMC validation is requested.

The tensor describes infinite-dilution single-particle self diffusion. It is
not a finite-loading, Maxwell--Stefan, collective, Fick, or transport
coefficient. Zero eigenvalues are retained as physical nondiffusive
directions. Disconnected closed pore networks are reported separately rather
than silently averaged.

Warnings identify nonleaving states/event caps, anomalously long dwell times,
insufficient transitions, poor linear MSD fits, and missing displacement along
an analytically diffusive direction. Increase run count and horizon when the
confidence interval or diffusive-fit gate fails; changing only the random seed
is not evidence of convergence.

`stationary_residual` is a dimensionless rate-scale-normalized norm of
`pi Q`; this keeps the convergence test invariant when every rate is expressed
on a uniformly faster or slower time scale.
