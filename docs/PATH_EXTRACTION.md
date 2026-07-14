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
  --hard-mask-energy 100 --frames 32 --probe Kr \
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
The default force-field provenance is `UFF+Greathouse/uff-greathouse-v1` with
fixed `O_carb` (70.5 K, 3.11 A) and `C` (47 K, 3.74 A) parameters and
Lorentz--Berthelot mixing. The bundled neutral Kr/Xe generator is
Lennard-Jones-only, so charge is not applicable and electrostatics is recorded
as not included. Imported grids produced differently must override
`--force-field-id`, `--charge-version`, and `--electrostatics-method`; this
changes provenance, not the already supplied grid values.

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

## Energy-aware simplification

Before frame generation, consecutive duplicate/zero-length points are removed.
An interior point is removed only when the adjacent Cartesian segments are
forward-collinear, its basin/TS label is unchanged, it is not a local energy
extremum, and a dense trilinear check of the replacement segment stays outside
the hard mask. Endpoints, the path maximum, a TS representative, region
boundaries, periodic crossings, and direction changes are retained.

`--smooth-tolerance` controls the maximum allowed barrier increase for both
simplification and smoothing. Its default is zero. Raw and simplified point
counts and the maximum checked energy are recorded in metadata.

## Energy-aware smoothing and rollback

`--smooth energy-aware-spline` enables constrained Cartesian fairing, an
equivalent energy-constrained smoothing method. It operates only on continuous
unwrapped Cartesian coordinates. Basin endpoints, the path maximum, the
selected TS representative, region boundaries, and both sides of every
periodic crossing remain fixed. Other controls are moved toward their neighbor
average with trial strengths 0.5, 0.25, 0.125, and 0.0625.

Each trial is densely sampled at no more than half the shortest voxel-vector
length. It is accepted only if it remains outside the hard mask, preserves the
ordered basin--TS--basin labels, keeps the maximum energy within
`--smooth-tolerance`, and does not increase path length or the curvature
proxy. Integrated-energy increase is bounded by the tolerance times the
original path length. Displacement from the unsmoothed centerline is bounded by the
trial strength. Failed trials automatically reduce strength; if every trial
fails, the validated unsmoothed path is exported. Metadata records every
attempt, failure reason, before/after length, curvature, energy integral,
maximum energy, deviation, accepted strength, and fallback status.

Search and export metrics are reported separately: `raw_*` fields describe the
discrete minimax path, while `export_*` fields describe the validated smoothed
polyline used for frame generation. The unsuffixed cost fields retain the
discrete search semantics for schema-version-1 compatibility.

The exporter rejects both repeated unwrapped grid nodes and continuous
non-adjacent segment intersections. It also reports a periodic 26-neighbor
voxel-interface distance transform as hard-mask clearance. This clearance is a
grid-derived centerline diagnostic; it is not a framework van der Waals
clearance and is `not_applicable` when the cell contains no hard-masked nodes.

## Equal-arc reference frames

`--frames N` requests 20--200 output frames along the continuous unwrapped
Cartesian polyline. Endpoints, direction changes, periodic crossings, the path
maximum, and a requested-TS representative are mandatory anchors. Frames are
distributed by Cartesian arc length among the straight anchor intervals; the
first and last positions remain exactly equal to the selected basin endpoints.
Energies are recomputed by periodic trilinear interpolation, and export stops
if any frame enters the hard mask. `energy_raw` is the nearest centerline
grid-node energy, whereas `energy_interpolated` is the frame energy.

The default request is 32 frames. If sharp corners would make Cartesian chord
spacing vary by 5% or more, the exporter increases the frame count up to 200.
All output segments are then densely checked against the hard mask and the
discrete minimax barrier. It errors instead of emitting a reference path that
cuts a corner or raises the barrier. Requested and actual counts are both
recorded.

Metadata records the raw and exported point counts, Cartesian chord-distance
coefficient of variation, and the frame nearest the requested TS region. The
CSV labels that frame `TS_nearby` when it is not itself nearest to a TS grid
node.

## Outputs

For each directed process the command writes:

- `<prefix>_path.csv`: wrapped/unwrapped fractional coordinates, Cartesian
  coordinates, image vector, arc length, raw/interpolated energy, curvature,
  region and IDs.
- `<prefix>_path.xyz`: unwrapped probe centerline.
- `<prefix>_energy_profile.csv`: arc-length energy profile.
- `<prefix>_path_multimodel.pdb`: guest-only visualization frames by default,
  or complete invariant framework+guest PATHMSD references with `--framework`.
- `<prefix>_path_visualization.svg`: continuously unwrapped XY/XZ projections,
  the energy profile, and selected-TS markers.
- `<prefix>_path_meta.json`: hashes, build identity, grid/cell matrices,
  algorithm settings, cost, timing, peak RSS, QC flags, and warnings.

Path mode streams cube values directly into the final x-fastest potential
array. It does not retain the legacy raw, transposed, and six-column row copies
simultaneously. Metadata records `cube_io_mode=streaming_transpose` and the
exact final potential-array byte count. Compatibility `analyze` deliberately
retains its original parser and output semantics.

Guest-only PDB frames cannot safely define PLUMED alignment weights, so PLUMED
is `not_computed_without_framework_alignment` unless `--framework` is given.
Framework mode validates the CIF cell, atom selections and non-collinear
alignment before writing `plumed_path.dat`; see `docs/PLUMED_EXPORT.md`.

With `--k-paths N`, the primary path keeps the normal prefix. Additional
topology-distinct paths use `<prefix>_candidate_2`, `_candidate_3`, and so on.
Candidates are generated by predecessor-based deviation searches on the same
implicit graph, ranked by maximum energy, integrated energy, length and
curvature, then deduplicated using unwrapped Cartesian Hausdorff distance and
path overlap. Every retained candidate receives the same TS, crossing, mask,
diagonal-edge and dense export validation as the primary path. The metadata
records the requested and returned counts, candidate rank, shape separation,
overlap, search count and search-budget status. Returning fewer than requested
is valid when no further distinct topology exists and is reported as a warning.

`--coarse-factor F` enables a two-level search. A conservative block-reduced
grid supplies only a candidate centerline; the command then builds a Cartesian
corridor of radius `--refine-radius` and repeats the complete constrained
search on the original grid. If the radius is omitted, it defaults to twice
the factor times the shortest original voxel length. A failed coarse or
corridor search falls back to the original full grid. Metadata records both
the coarse guidance barrier and `final_barrier_source=original_grid`; only the
latter is reported as the physical path barrier. Coarse refinement currently
cannot be combined with `--k-paths` above one and is rejected explicitly.

`--bidirectional` is an optional exact TS-region joining strategy. It searches
from each basin minimum toward every accessible node and periodic image of the
selected TS region, joins both predecessor paths at the same TS voxel, ranks
valid joins lexicographically, and then runs the normal crossing, ordered-region,
hard-mask and export checks. The default remains the forward search, preserving
legacy/new-default behavior. Bidirectional joining is currently mutually
exclusive with multi-path and coarse/fine modes; unsupported combinations fail
explicitly instead of changing search semantics.

`--edge-cache all` memoizes validated implicit neighbor lists for repeated
searches on the same grid, including multi-path deviations and bypass audits.
The default is `none`, preserving the bounded-memory implicit graph. Metadata
records cached node/edge counts, edge-payload bytes, hits and misses so the
time-memory tradeoff is auditable; no dense adjacency matrix is constructed.

There is no straight-line or unchecked-spline fallback.
