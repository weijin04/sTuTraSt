# Mixture Maxwell--Stefan and Onsager transport

The V2.2 `mixture` command imports a mixture adsorption state, a thermodynamic
factor matrix, component--framework and component--component Maxwell--Stefan
coefficients, and an explicit driving gradient. An optional Onsager matrix is
validated and evaluated independently. No single-component diffusion ratio is
silently promoted to a mixture transport result.

## Command

```bash
tutrast mixture \
  --state mixture_state.csv \
  --thermodynamic-factor gamma.csv \
  --friction maxwell_stefan.csv \
  --driving driving.csv \
  --onsager onsager.csv \
  --temperature 300 \
  --pressure 100000 \
  --adsorbent-density 1000 \
  --source-program external-gcmc-emd \
  --source-version 1.0 \
  --source-kind simulation \
  --charge-version framework-q-v1 \
  --electrostatics-method ewald \
  --selectivity Kr/Xe \
  --output-prefix results/Kr_Xe_300K
```

`--single-file` records a known single-file/shared-bottleneck condition and
forces a correlated-transport upgrade recommendation. All upgrade thresholds
are configurable; see `tutrast mixture --help`.

## Input formats

The state file has one row per component:

```text
component_id,feed_mole_fraction,adsorbed_mole_fraction,loading_mol_per_kg,loading_standard_error,pure_loading_mol_per_kg
```

Feed and adsorbed fractions must each sum to one. Adsorbed fractions must agree
with normalized component loadings. The optional pure-component loading is at
the same thermodynamic condition and is used only to diagnose competitive
suppression; missing values use `not_computed`, not zero.

Thermodynamic-factor and Onsager matrices use complete long form:

```text
row_component,column_component,value,standard_error
```

The component order is taken from the state file. Every matrix element,
including cross terms, is required. The thermodynamic factor is defined by

```text
Gamma_ij = d ln(f_i) / d ln(c_j)
grad(mu_i) = R T sum_j Gamma_ij grad(ln c_j)
```

The friction file is:

```text
kind,component_i,component_j,D_m2_per_s,standard_error
framework,Kr,framework,...,...
framework,Xe,framework,...,...
exchange,Kr,Xe,...,...
```

Every component needs a framework coefficient and every unordered component
pair needs an exchange coefficient. Omitting exchange friction is an error, not
an instruction to assume infinity.

The driving file contains both possible columns but exactly one is populated
for every component:

```text
component_id,grad_mu_J_per_mol_m,grad_ln_loading_per_m
```

All rows must use the same driving mode. A bulk adsorbent density is mandatory
because loadings in mol/kg cannot otherwise be converted into molar flux per
area.

## Maxwell--Stefan calculation

For adsorbed mole fractions `x_i` and velocities `v_i`, the implemented linear
friction system is

```text
d_i = x_i grad(mu_i)/(R T)
A_ii = x_i/D_iF + sum_(j != i) x_i x_j/D_ij
A_ij = -x_i x_j/D_ij
A v = -d
J_i = rho_bulk q_total x_i v_i
```

`D_iF` is component--framework mobility and `D_ij` is component-exchange
mobility. The symmetric matrix is solved with pivoted elimination. A second
framework-only calculation quantifies how much the exchange terms change the
flux; it is a diagnostic and is never substituted for the full result.

Independent input standard errors are propagated by deterministic first-order
finite differences through the friction solve. Contributions currently include
framework and exchange coefficients, thermodynamic-factor entries, and loading
uncertainty. Covariances are not inferred.

## Onsager calculation

An imported Onsager matrix uses units consistent with

```text
J_i = -sum_j L_ij grad(mu_j)
```

The command reports the maximum symmetry residual, eigenvalues, minimum
eigenvalue, and normalized cross-correlation magnitude. Flux is emitted only if
the matrix is symmetric and positive semidefinite within the configured
tolerance. Standard errors in `L_ij` and in the thermodynamic-factor-derived
driving gradient are propagated to the Onsager flux.

## Selectivities

The result keeps separate fields for:

- `alpha_adsorption`: pore composition relative to feed composition.
- `alpha_diffusion_framework`: explicitly labeled framework-mobility ratio.
- `alpha_perm_estimated`: product of the preceding screening approximations.
- `alpha_flux_MS`: feed-normalized Maxwell--Stefan model flux ratio.
- `alpha_flux_Onsager`: feed-normalized Onsager model flux ratio.

Flux selectivity follows `(J_i/J_j)/(y_i_feed/y_j_feed)`. It is not reported for
zero or oppositely directed component fluxes. Disagreement over which component
is preferred marks the sign as `model_dependent`; a result close to unity is
`parameter_sensitive`. Flux-selectivity standard errors use first-order
propagation with independent component-flux errors. A 95% interval crossing
unity also marks the preference as `parameter_sensitive`.

## Upgrade rules and limitations

The L4 result recommends L5 or L6 when exchange/cross correlations are large,
competition strongly suppresses a component, pore and feed compositions differ,
single-file motion is declared, or model selectivity is unstable. These rules
do not turn the approximate flux into a direct membrane result. L6 NEMD remains
required for a decision-grade steady flux under explicit feed/permeate boundary
conditions.

Outputs are:

```text
<out>_mixture_transport.json
<out>_mixture_components.csv
<out>_mixture_flux.csv
<out>_mixture_matrices.csv
<out>_upgrade_decision.json
<out>_separation_visualization.svg
<out>_upgrade_visualization.svg
```

The main JSON validates against `schemas/mixture_transport.schema.json` and all
input files are recorded by SHA-256. Simulation-source provenance requires the
fixed UFF + Greathouse baseline (O_carb 70.5 K/3.11 angstrom and C 47 K/3.74
angstrom), Lorentz--Berthelot mixing, plus explicit charge and electrostatics
identifiers. Experimental and synthetic imports explicitly mark that force-field
application is not applicable. The synthetic weak/strong-competition tests
exercise cross friction, invalid Onsager matrices, uncertainty propagation,
sign diagnostics, and L4-to-L6 upgrading; they are numerical tests, not material
predictions.
