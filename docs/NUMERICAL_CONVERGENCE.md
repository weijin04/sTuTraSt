# Numerical convergence and uncertainty

`tutrast convergence` audits a set of already completed path and diffusion
calculations. It does not rerun, average, or reinterpret potential grids. Each
row remains tied to its own resolution and numerical settings, and all rows
must use the project-wide UFF + Greathouse force field identity.

## Input

The command consumes a strict CSV manifest:

```text
setting_id,probe,grid_spacing_angstrom,energy_step_kjmol,energy_cutoff_kjmol,neighbors,smooth_tolerance_kjmol,interpolation_method,potential_model_version,BT_kjmol,barrier_kjmol,rate_per_s,D_xx,D_xy,D_xz,D_yx,D_yy,D_yz,D_zx,D_zy,D_zz,path_topology_id,force_field_id,charge_version
coarse,Kr,0.20,0.01,50,26,0.10,trilinear,pes-v1,4.5,5.0,100,2e-12,0,0,0,2e-12,0,0,0,2e-12,channel-a,UFF+Greathouse/uff-greathouse-v1,q-v1
fine,Kr,0.10,0.01,50,26,0.10,trilinear,pes-v1,4.6,5.1,102,2.05e-12,0,0,0,2.05e-12,0,0,0,2.05e-12,channel-a,UFF+Greathouse/uff-greathouse-v1,q-v1
```

Units are fixed: length in angstrom, energy in kJ/mol, rate in 1/s and tensor
components in m2/s. `setting_id` identifies the same numerical setting across
Kr and Xe. A `(setting_id, probe)` pair must be unique. Diffusion tensors must
be finite, symmetric, and have nonnegative diagonal terms. `path_topology_id`
must come from the path-topology comparison, not from a filename alone.

The accepted force-field identifiers are `UFF+Greathouse` and the versioned
`UFF+Greathouse/uff-greathouse-v1`. The Greathouse framework overrides are
`O_carb: epsilon/kB=70.5 K, sigma=3.11 angstrom` and
`C_carb: epsilon/kB=47 K, sigma=3.74 angstrom`, with Lorentz-Berthelot mixing.
Charge versions remain explicit and are preserved in the report.

## Command

```bash
tutrast convergence \
  --manifest convergence.csv \
  --BT-abs-tol 0.5 \
  --barrier-abs-tol 0.5 \
  --rate-relative-tol 0.10 \
  --diffusion-relative-tol 0.10 \
  --output-prefix results/mip203
```

All thresholds are nonnegative. Energy tolerances are absolute; rate and
tensor tolerances are fractional. A probe is converged only when at least two
settings are present and all five checks pass:

- breakthrough-energy range;
- barrier range;
- relative rate spread;
- relative Frobenius spread of the full diffusion tensor;
- exact stability of the supplied path-topology identifier.

The tensor check retains off-diagonal terms. It is not a comparison of only
the isotropic trace.

## Outputs

`<prefix>_convergence_report.json` contains:

- manifest path and SHA-256, code version, git commit and compiler;
- units, thresholds, force-field identity and charge versions;
- `BT_convergence`, `barrier_convergence`, `rate_convergence`;
- `diffusion_tensor_convergence` and `path_topology_stability`;
- barrier/rate means and observed sensitivity intervals;
- mean/minimum/maximum full diffusion tensors;
- warnings and confidence level for each probe;
- paired Kr/Xe diffusion-sign stability.

`<prefix>_convergence_samples.csv` is a normalized, deterministically ordered
copy of the validated input. The reported intervals are observed numerical
sensitivity envelopes, not probabilistic confidence intervals. Statistical
KMC uncertainty remains in `uncertainty_report.json` from `tutrast diffusion`.

Converged single-force-field numerical series receive confidence B, because
they do not constitute independent potential-model validation. A failed check
receives D; fewer than two settings receives E. Confidence A requires an
external or higher-fidelity cross-check and is never inferred here.

## Kr/Xe sign stability

For settings containing both probes, the sign of
`trace(D_Kr)/3 - trace(D_Xe)/3` is compared:

- `stable`: every nonzero paired sign agrees;
- `mostly_stable`: at least 75% agree;
- `parameter_sensitive`: both signs occur without a 75% majority;
- `model_dependent`: internally consistent charge versions give opposite signs;
- `undetermined`: there are no nonzero paired comparisons.

This is a diffusion-sign audit only. It does not assert adsorption or flux
selectivity, and it does not hard-code an expected Kr/Xe ordering.

## PBC and topology

The convergence layer does not reconstruct coordinates. PBC, non-orthogonal
cells and crossing vectors must already have passed path QC. Topology IDs
should distinguish basin connection, TS group, periodic crossing and the
unwrapped Hausdorff/overlap shape class.

## Common failures

- Mixed force fields are rejected rather than pooled.
- Duplicate setting/probe rows are rejected.
- Asymmetric or negative-diagonal diffusion tensors are rejected.
- One setting is reported as insufficient, never as converged.
- A stable scalar barrier with a changed path topology is not converged.
- Missing values must be represented upstream as `not_computed`, not zero;
  such rows must not be placed in this numeric manifest.

## MIP-203 workflow

Run Kr and Xe independently at each grid resolution, energy quantization,
cutoff, neighborhood and smoothing tolerance. Use the validated curved-path
topology cluster as `path_topology_id`, then combine only the resulting scalar
and tensor summaries in this manifest. MIP-203 acceptance requires canonical
Kr/Xe grids and process files; a CIF or geometric PLD result alone is not a
numerical diffusion-convergence dataset.
