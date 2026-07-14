# Potential-grid generation

`tutrast pes-grid` exposes the existing C++17 grid generator through the unified
CLI. It reads a CIF, evaluates a single-atom Lennard--Jones probe on the full
periodic cell, and writes a Gaussian cube plus a JSON provenance sidecar.

```bash
tutrast pes-grid framework.cif Kr.cube \
  --probe Kr --spacing 0.15 --cutoff 12.8 --n_jobs 8
```

`pseudo_atoms.def` and `force_field_mixing_rules.def` are resolved beside the
CIF first and from the working directory second. The project contract always
overrides framework `O_carb` with 70.5 K/3.11 angstrom and framework `C` with
47 K/3.74 angstrom, using UFF for other mapped framework types and
Lorentz--Berthelot mixing. Probe parameters must be present in the input force
field. The current generator is Lennard--Jones-only; its sidecar records neutral
probe/charge and absence of electrostatics rather than implying an electrostatic
calculation.

The grid retains the complete cell geometry, grid vectors, dimensions, actual
spacing, calculator/minimum-image semantics, cutoff, force-field paths, fixed
overrides, probe parameters, blocked fraction, and source structure. Orthogonal
and triclinic cells use separate periodic image calculators.

The legacy `generate_pes_grid_v10_cpp` executable remains available. A
regression test proves that it and `tutrast pes-grid` produce byte-identical cube
data for identical arguments. The workflow accepts `pes-grid` argument files
with the CIF and cube as the first two tokens, resolves both relative to the
arguments file, hashes the implicit force-field inputs, and restores the cube
and sidecar together from its immutable cache.
