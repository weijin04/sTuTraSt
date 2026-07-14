# Public mixture-transport reference validation

The release gate includes two traceable public aggregate cases rather than
claiming that bundled synthetic trajectories establish physical accuracy.

The rigid case is n-butane/ethane in siliceous faujasite at 300 K and 2.5 total
molecules per supercage. Figure 2 of Zhao, Chempath and Snurr, *Diffusion
Fundamentals* 2 (2005) 41.1-41.2 compares published Maxwell--Stefan model lines
with NEMD Onsager points. The fixture records digitized `L11`, `L22`, and cross
`L12` values at four compositions. All comparisons pass a 0.20 plot-unit
tolerance, chosen to cover symbol, curve, and digitization width. The underlying
NEMD study is DOI `10.1021/jp048863s`.

The flexibility-sensitive case is the equimolar H2/CH4 MEFMEQ membrane at
298 K from Velioglu and Keskin, *J. Mater. Chem. A* 7 (2019) 2301-2314,
DOI `10.1039/C8TA10167A`. The article reports direction-averaged binary NEMD
permeabilities of 3000 barrer for H2 and 220 barrer for CH4. The fixture verifies
lossless aggregate import and the resulting equimolar direct permeability
selectivity of 13.6364. The framework was tethered with a harmonic restraint;
the case is therefore labeled `restrained_flexible`, never fully flexible.

Run:

```bash
examples/run_reference_transport_validation.sh
```

The output validates against
`schemas/reference_transport_validation.schema.json`. This is an aggregate
reference gate, not a reproduction of engine-native trajectories. It does not
reconstruct statistical repeats, reassign either paper's force field to the
project UFF+Greathouse contract, or turn published permeability into a
Maxwell--Stefan or self-diffusion coefficient.
