# Versioned output schemas

All JSON contracts use JSON Schema draft 2020-12 and `schema_version: 1`.
Scientific quantities have separate schemas and names; there is no generic
unqualified diffusion field.

| Schema | Result scope |
|---|---|
| `platform_result.schema.json` | Typed result envelope and availability states |
| `path_meta.schema.json` | Periodic path, force field, QC, smoothing and PLUMED metadata |
| `diffusion_tensor.schema.json` | Deterministic `D_self_infinite` tensor |
| `kmc_validation.schema.json` | Continuous-time kMC tensor and confidence interval |
| `uncertainty_report.schema.json` | kMC bootstrap/block uncertainty summary |
| `ensemble_diffusion.schema.json` | Slow/fast conformer-switching limits |
| `joint_conformer_diffusion.schema.json` | Coupled conformer-basin CTMC result |
| `adsorption_result.schema.json` | Single-component adsorption/loading result |
| `adsorption_batch.schema.json` | Pressure/temperature/loading scan summary |
| `mixture_transport.schema.json` | Maxwell--Stefan and Onsager model transport |
| `direct_transport.schema.json` | Direct repeated-run NEMD transport result |
| `workflow_summary.schema.json` | Ordered task DAG, cache and screening summary |
| `reference_transport_validation.schema.json` | Traceable rigid/restrained-flexible public aggregate checks |
| `convergence_report.schema.json` | Grid/model convergence and sign stability |
| `probe_comparison.schema.json` | Probe path/barrier topology comparison |
| `v2_*_validation.schema.json` | Machine-readable release gate snapshots |

The Release gate validates generated success outputs. Unit tests additionally
round-trip `computed`, `not_computed`, `not_applicable`, and `failed` typed
platform results. Conformer schemas conditionally require tensors only when the
status is `computed`, so a failed or unavailable result remains valid without a
fabricated zero tensor.

Run the full schema gate with:

```bash
scripts/run_v2_core_gates.sh
scripts/validate_json_schema.sh validation_reports/v2_core_validation.json \
  schemas/v2_core_validation.schema.json
```

The wrapper uses the `jsonschema` CLI, Python `jsonschema`, or pinned AJV
packages through `npx`, in that order. This keeps the same gate runnable on
Linux and macOS without making one package manager mandatory.
