# Flexible conformer ensembles

`tutrast ensemble` keeps every framework conformer independent. It never
averages cube grids point by point. The current V2.0 execution path imports the
independently generated basin/rate networks, solves each periodic network, and
then evaluates slow- and fast-switching limits.

## Manifest

Required columns are:

```csv
conformer_id,structure_file,grid_file,weight,temperature
conf_001,conf_001.cif,Kr_conf_001.cube,0.12,298
conf_002,conf_002.cif,Kr_conf_002.cube,0.08,298
```

For diffusion aggregation, add `network_states_file`, `network_edges_file`, and
`cell_file`. For `--all-processes`, also add `basis_file`, `ts_file`,
`processes_file`, and `basin_labels_file`. Relative paths are resolved against
the manifest directory, every referenced file is checked before outputs are
written, and rows are executed deterministically by temperature then
`conformer_id`.

Weights are partitioned by temperature. Zero-weight rows are recorded and
filtered. A non-unit sum produces a warning; `--normalize-weights` preserves
the original weight and supplies a normalized effective weight. A weighted
summary or fast-switching tensor is not emitted from non-unit weights.

```sh
tutrast ensemble --manifest manifest.csv --probe Kr \
  --normalize-weights --output-prefix results/Kr
```

With an OpenMP-enabled build, `--threads N` runs independent conformer path
tasks concurrently when `--all-processes` is selected. Each task writes a
unique prefix; captured summaries and failures are emitted in manifest order,
so scheduling does not change output ordering. All tasks finish before a
combined failure is returned, preserving successful conformer artifacts for
diagnosis. The default is one thread, and non-OpenMP builds reject `N > 1`
explicitly.

## Switching limits

The slow limit reports every independent conformer tensor and, when weights
sum to one, its weighted summary. This summary is not presented as a single
ergodic trajectory. The fast limit first computes each corresponding edge rate
as `k_eff = sum(w_i k_i)` and then solves the effective periodic network; it
never averages barriers. Fast averaging requires identical mapped state IDs,
edge IDs, crossing vectors, and cells. Otherwise the fast result is explicitly
`not_computed` with a mapping warning.

`*_conformer_diffusion.csv` contains the independent `D_self_infinite`
tensors, conditions, weights, units, and method. `*_ensemble_diffusion.json`
contains temperature partitions and the two switching-limit summaries.
`*_conformer_provenance.csv` records SHA-256 hashes plus the
UFF+Greathouse/Lorentz--Berthelot, charge, and electrostatics provenance. These
are infinite-dilution self-diffusion results, not finite-loading, transport,
Maxwell--Stefan, or flux coefficients.

With `--all-processes --topology-cluster`, exported paths are grouped using
basin connection, periodic crossing, TS position relative to the source,
unwrapped-shape Hausdorff distance, overlap, length, and barrier position.
`*_topology_assignments.csv` records every decision feature;
`*_topology_clusters.csv` reports conformer fraction, weighted/open
probability, barrier distribution, mean rate, and weighted 95% rate interval.
When conformer kinetics are known, add `--switching-rates` and
`--basin-mapping`. The first CSV contains `edge_id`, `from_conformer`,
`to_conformer`, `temperature`, and `rate_per_s`; the second maps every source
state with `from_conformer,to_conformer,from_state,to_state`. The resulting
`*_joint_conformer_diffusion.json` reports the full `(conformer, basin)` CTMC,
detailed-balance residual, and diffusion tensor. Missing/ambiguous mappings,
non-unit weights, inconsistent cells, or a nonstationary supplied switching
model fail explicitly.
