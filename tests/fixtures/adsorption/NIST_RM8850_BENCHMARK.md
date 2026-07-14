# NIST RM 8850 methane reference-isotherm fixture

This fixture samples the empirical reference equation reported by Nguyen et
al., *Adsorption* 26 (2020) 1253--1266,
DOI `10.1007/s10450-020-00253-0`, for surface-excess methane adsorption on NIST
RM 8850 zeolite Y at 298.15 K. The NIST publication page is
`https://www.nist.gov/publications/reference-high-pressure-ch4-adsorption-isotherm-zeolite-y-results-interlaboratory-study`.

For pressure `P` in MPa, the paper's Eq. 1 and Table 2 give

```text
n_ex(P) = (a P + b P^2 + c P^3) / (e + P^d)^(1/d)
a = 4.2040, b = 0.0818, c = -0.0132, d = 1.4400, e = 1.0700
```

`n_ex` is in mmol/g, numerically identical to mol/kg. The tabulated loading
standard error is `0.045 mmol/g`, obtained from the paper's approximate expanded
95% uncertainty of `0.09 mmol/g` with coverage factor `k=2`.

The paper's reference function is pressure based. The CSV repeats pressure in
the fugacity column solely to exercise the importer; it must not be interpreted
as a validated high-pressure methane fugacity. Consequently, the benchmark is
run with `--loading-basis surface-excess`, and sTuTraSt must refuse to calculate
Henry's coefficient or a thermodynamic factor until surface excess is converted
to absolute loading and a defensible fugacity model is supplied.
