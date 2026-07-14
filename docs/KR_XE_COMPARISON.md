# Independent Kr/Xe path comparison

`tutrast compare-probes` compares already validated Kr and Xe path CSV files.
Each path must be produced independently from its probe-specific potential
grid. The command verifies the basin connection, TS group and periodic
crossing, then reports symmetric Hausdorff distance, overlap, TS displacement,
relative length change, barrier-position change and the two barriers.

```sh
tutrast compare-probes \
  --kr-path Kr_path.csv --kr-processes Kr_processes_300.dat \
  --xe-path Xe_path.csv --xe-processes Xe_processes_300.dat \
  --process-row 1 --temperature 300 --output-prefix results/Kr_Xe
```

The output is `*_probe_comparison.json`, validated by
`schemas/probe_comparison.schema.json`. Input paths and process files carry
SHA-256 hashes. A single pair cannot establish grid convergence, so its
`grid_sensitivity` is explicitly `not_computed_requires_multiple_resolutions`.
Use `tutrast convergence` on paired settings for that claim.

`examples/run_kr_xe_pair.sh` is a one-command synthetic example. Its two cube
files deliberately select different routes. This proves probe-specific path
isolation and topology detection; it is not MIP-203, a measured selectivity, or
a physical prediction. Barrier order is never hard-coded as an acceptance
condition, and the report cannot be interpreted as transport diffusion or
mixture flux.
