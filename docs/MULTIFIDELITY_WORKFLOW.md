# Unified multi-fidelity workflow

`tutrast workflow` runs existing sTuTraSt subcommands from an ordered task
manifest. It provides one entry point for mixed stages without hiding the typed
result files produced by `path`, `diffusion`, `ensemble`, `adsorption`,
`mixture`, or `direct-transport`.

```bash
tutrast workflow \
  --manifest workflow_tasks.csv \
  --cache-dir .tutrast-cache \
  --jobs 4 \
  --output-prefix results/campaign
```

The version-1 manifest header is:

```text
schema_version,task_id,parent_task_ids,command,arguments_file,result_file,structure_id,gas_or_mixture,temperature_K,pressure_Pa,composition,framework_model,flexibility_level,restart_count
```

`parent_task_ids` is a semicolon-separated list and every parent must precede
its child. Each arguments file contains exactly one command-line token per line;
blank lines and lines beginning with `#` are ignored. Relative input files and
`--output-prefix` values resolve against the arguments-file directory. The
workflow command itself cannot be nested.

For each task, the workflow hashes all existing file arguments, normalizes the
output prefix, includes non-file options, the code commit, stage, and sorted
parent cache keys, then checks the immutable content cache. A hit restores the
declared primary `result_file` and every output-prefix-bound artifact; a miss
executes the existing command in-process and publishes an immutable,
content-hashed artifact bundle. For `pes-grid`, both the cube and its provenance
sidecar are bundled. Implicit `pseudo_atoms.def` and
`force_field_mixing_rules.def` inputs are hashed into the PES cache identity.

Ready tasks whose dependencies have completed run concurrently up to `--jobs`
(default 1). Result ordering remains the manifest order, and a child is never
started before every parent has completed. Tasks must use distinct output
prefixes; nested OpenMP thread counts should be chosen to avoid oversubscription.

Failures are isolated by default. Independent later tasks still run, while a
child of a failed task is marked `dependency_failed`. `--fail-fast` stops at the
first failure. Failed and skipped tasks are never cached as successful results.

Outputs are:

```text
<out>_workflow.json
<out>_screening.csv
<out>_report.html
```

The JSON validates against `schemas/workflow_summary.schema.json`. The CSV uses
the unified high-throughput columns and writes `not_computed`, never zero, for
quantities not available at that stage. It preserves direct `alpha_flux`, links
matrix/vector results to their typed JSON, and deliberately labels V2.2 model
flux as model-only rather than direct flux. The HTML is a dependency/cache/run
summary; scientific detail remains in each typed result.

Current limits are intentional and explicit: CSV fields cannot contain commas,
and result-value extraction is conservative. `--fail-fast` stops new scheduling
after the current concurrent batch completes; already-running tasks are not
cancelled.
