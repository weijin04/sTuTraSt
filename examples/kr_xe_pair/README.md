# Synthetic independent Kr/Xe example

Run `../run_kr_xe_pair.sh [output-directory]` after building `tutrast` or set
`TUTRAST_EXE` to the executable. Kr and Xe are solved from distinct cube files.
The fixture intentionally makes the preferred spatial route change, exercising
the topology comparator without imposing a physical Kr/Xe ordering.

This is a deterministic workflow regression, not MIP-203, experimental data,
or a force-field prediction. The direct path report leaves grid sensitivity as
`not_computed` because each exported centerline has one resolution. The script
also runs `tutrast convergence` on explicitly synthetic paired coarse/fine
records to exercise barrier, rate, tensor, topology and Kr/Xe sign-stability
reporting; those numbers are test values, not predicted observables.
