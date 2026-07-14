# Periodic path extraction

`tutrast path` extracts a hard-mask-safe periodic minimax path from a cube
potential and the compatibility artifacts produced by `tutrast analyze`.
It does not use endpoint line interpolation as the final path.

For full basin-region enforcement, first request the V2 sidecar explicitly:

```sh
tutrast analyze --export-basin-labels basin_labels.csv
```

This runs the same compatibility analysis and adds only the requested sidecar;
the default no-argument run still writes no new file.

The sidecar uses zero-based grid indices. Its first three comment lines contain
the format version, grid dimensions, and source-cube SHA-256; every grid point
then has `basin_id`, `ts_group_id`, sticky `is_ts`, and `energy_kjmol` columns.
The machine-readable contract is `schemas/basin_labels.schema.json`.

## Current command

```sh
tutrast path \
  --grid grid.cube \
  --basis basis.dat \
  --ts TS_data.out \
  --processes processes_300.dat \
  --basin-labels basin_labels.csv \
  --ts-group 1 --from-basin 1 --to-basin 2 \
  --neighbors 26 --metric minimax \
  --hard-mask-energy 100 --probe Kr \
  --output-prefix results/kr_edge_1
```

The basin selectors match either the directed basis IDs (process columns 1 and
2) or the original basin IDs (columns 12 and 13). If a selector matches more
than one directed process row, the command stops and reports the matching rows.
`--all-processes` analyzes every directed row and appends `_process_<row>` to
the prefix.

The default is `--metric minimax`. `--metric lexicographic` first solves the
minimum bottleneck exactly and then, on the bottleneck-limited graph, minimizes
energy line integral, length, and direction-aware curvature. It is more
expensive than pure minimax.

## Legacy coordinate origin

Current C++ compatibility outputs use zero-based integer coordinates, selected
with the default `--index-origin 0`. Original MATLAB/Octave artifacts commonly
use one-based coordinates; use `--index-origin 1`. The selected origin is
applied consistently to basis minima and half-grid TS coordinates. Coordinates
outside the cube after conversion are rejected rather than wrapped silently.

Cube energies default to kJ/mol. Other declared input units require
`--energy-unit`; all path outputs are converted to kJ/mol and angstrom.
The default force-field provenance is
`UFF+Greathouse/uff-greathouse-v1` with Lorentz--Berthelot mixing and a
`structure-provided` charge version. Imported grids produced differently must
override `--force-field-id` and `--charge-version`; this changes provenance,
not the already supplied grid values.

## Periodic and TS constraints

The search state contains the wrapped grid node, integer periodic image, and
whether the requested full TS region has been visited. The final image must
equal process columns 4--6. Nodes belonging only to other exported TS groups
are forbidden. Every diagonal edge is sampled by trilinear interpolation at no
more than half the shortest voxel-vector length; a nonfinite or hard-masked
sample deletes the edge.

The V2 basin-label sidecar records every grid point's compacted basin, TS group,
sticky TS flag, and energy. When supplied, path search permits only basin A
before first entering the selected TS region and only basin B after it, while
still allowing movement inside the selected TS region. The sidecar TS mask must
exactly match `TS_data.out`, and its dimensions and endpoint basin IDs must
match the cube and process; inconsistencies stop before output.

Endpoint selection also uses the sidecar: it finds all accessible non-TS points
at the basin minimum, then selects the degenerate candidate with the shortest
periodic Cartesian distance to the requested TS region. Both the selected
endpoint and every degenerate candidate are retained in metadata.

Without `--basin-labels`, the command remains compatible with standalone legacy
artifacts but can audit only endpoints, exported TS regions, and crossing. This
reduced guarantee is written as a warning rather than silently presented as a
full basin-region validation.

## Outputs

For each directed process the command writes:

- `<prefix>_path.csv`: wrapped/unwrapped fractional coordinates, Cartesian
  coordinates, image vector, arc length, energy, curvature, region and IDs.
- `<prefix>_path.xyz`: unwrapped probe centerline.
- `<prefix>_energy_profile.csv`: arc-length energy profile.
- `<prefix>_path_multimodel.pdb`: guest-only visualization frames with the
  complete triclinic unit cell.
- `<prefix>_path_meta.json`: hashes, build identity, grid/cell matrices,
  algorithm settings, cost, timing, peak RSS, QC flags, and warnings.

Guest-only PDB frames cannot safely define PLUMED alignment weights. Therefore
the command records PLUMED as `not_computed_without_framework_alignment` and
does not emit a misleading PATHMSD file.

## Deliberately rejected options

Until their validation gates are implemented, the command rejects `--k-paths`
above one, smoothing/resampling, coarse/fine refinement, framework alignment,
and PLUMED export before writing outputs. There is no silent straight-line or
unvalidated-spline fallback.
