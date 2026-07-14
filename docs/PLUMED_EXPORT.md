# PLUMED PATHMSD export

For the complete legacy-grid-to-reference workflow, run
`examples/grid_to_plumed.sh --help`. The script executes compatible analysis,
exports the basin-label sidecar, extracts the selected validated curved path,
and writes `plumed_path.dat` in one command while fixing the force-field
provenance to UFF + Greathouse.

## Command

```sh
tutrast path \
  --grid grid.cube --basis basis.dat --ts TS_data.out \
  --processes processes_300.dat --basin-labels basin_labels.csv \
  --ts-group 4 --from-basin 2 --to-basin 7 \
  --framework framework.cif --probe Kr \
  --align-selection 1-120 --displace-selection gate_atoms.txt \
  --path-lambda 500 --z-upper 0.25 --output-prefix kr_edge
```

The CIF reader requires cell lengths/angles and one fractional atom-site loop.
Partial occupancy and multiline atom records are rejected. The CIF and cube
cell metrics must agree; the framework fractional coordinates are transformed
with the cube cell matrix so rotated but metrically identical cells remain
consistent with the path.

Selections are one-based MD/PLUMED atom indices. They may be comma/whitespace
lists, inclusive ranges such as `1,4-12`, or files containing that syntax and
`#` comments. The default alignment selection is every non-hydrogen framework
atom, a conservative rigid-backbone proxy when no stability annotation exists. The
default displacement selection contains no framework atoms; the guest is
always included. Alignment is rejected unless at least three selected
framework atoms are non-collinear. A single guest is never used to define its
own optimal alignment.

## PDB weights and ordering

Every model contains the complete framework in CIF order followed by one guest
atom. Atom serials are the one-based MD indices and must match the MD topology.
All models have identical atom count, order, labels, cell and weights.

PLUMED uses the PDB `OCCUPANCY` column as the alignment weight and the `BETA`
column as the displacement weight. Selected framework alignment atoms receive
occupancy 1; all other atoms and the guest receive 0. Selected local gate atoms
and the guest receive beta 1. This convention follows the PLUMED 2.10 RMSD and
PATHMSD documentation:

- https://www.plumed.org/doc-v2.10/user-doc/html/_r_m_s_d.html
- https://www.plumed.org/doc-v2.10/user-doc/html/_p_a_t_h_m_s_d.html

The reference guest is wrapped into the primary cell. `NOPBC` is intentionally
absent, so PATHMSD uses its automatic PBC reconstruction. The generic CSV/XYZ
remain continuously unwrapped and are the authoritative centerline geometry.

## Generated files

- `<prefix>_path_multimodel.pdb`: full PATHMSD reference.
- `<prefix>_path_frames/frame_NNNN.pdb`: individual full reference frames.
- `<prefix>_plumed_path.dat`: editable PATHMSD, upper-`z` wall, umbrella
  template and `s`/`z`/bias output.
- `<prefix>_path_meta.json`: selections, guest index, weights, lambda, `z`
  limit, PBC mode, hashes and QC.

`pathcv.sss` is path progress and `pathcv.zzz` is transverse displacement in
the PATHMSD metric. The generated `UPPER_WALLS` force constant is a template;
confirm the MD engine energy units before production. `--z-upper` is in the
squared-distance units used by this PATHMSD setup. If omitted, it is derived
from hard-mask clearance when available, otherwise 0.25 angstrom squared.

If the framework, cell or alignment is unsafe, PLUMED/PDB generation stops
with an explicit error. The already validated generic path CSV, XYZ and energy
profile remain available; no misleading `plumed_path.dat` is written.

## Current smoke-test boundary

CTest validates CIF parsing, cell matching, selection safety, invariant PDB
ordering/weights and generated PLUMED syntax. A PLUMED executable is not
present in the reference build environment, so `plumed driver` execution is a
release-environment gate rather than a claim of the current unit test.
