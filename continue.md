# Continue — sTuTraSt multi-fidelity delivery closure

## Last action

Committed `8565de1` (`Export legacy analysis as deterministic diffusion network`): explicit `analyze --export-network-prefix` now writes temperature-specific states, edges, full cell, provenance metadata and feeds `diffusion` without hand-built CSV. Release/OpenMP-ON local build passed 43/43 tests; the one-command `examples/grid_to_diffusion.sh` smoke produced a converged one-dimensional `D_self_infinite`, its metadata passed `schemas/legacy_network_metadata.schema.json`, and default legacy file hashes remained unchanged. Worktree was clean before this handoff file.

## Next action

Run `rtk proxy bash scripts/run_v2_core_gates.sh .validation-build validation_reports`. If both Release builds, all tests, schemas and SVG checks pass, inspect `validation_reports/v2_core_validation.json`, update `docs/V2_0_VALIDATION_REPORT.md` with the new commit/test counts and normalized-network gate, then commit the refreshed report artifacts.

## Why

The implementation subtask is complete, but the published V2.0 validation report predates the new network exporter, visualization schema field and 43rd test. A clean OpenMP-OFF/ON gate is the next authoritative release checkpoint.

## Open threads

- Authoritative checklist: `../openspec/changes/add-multifidelity-separation-platform/tasks.md`; remaining items are 5.5, 6.2, 6.4 and 6.5.
- Add honest runnable rigid-zeolite and flexible-conformer examples; canonical MIP-203 CIF/grid/process assets are absent, so physical MIP-203 validation cannot yet be claimed.
- Validate rigid and flexible mixture transport against matched public reference data.
- Benchmark workflow DAG parallel efficiency, large-grid memory and acceleration; task scheduling is still serial.
- `examples/grid_to_diffusion.sh` closes `grid.cube -> D_self_infinite`; the final general CIF-to-report orchestration still needs analyze-stage dependency integration after `pes-grid`.

## Do not

- Do not modify or relabel default legacy outputs; V2 sidecars remain explicit opt-in only.
- Do not report synthetic Kr/Xe fixtures as MIP-203 predictions or adapter timings as MD speed.
- Do not average conformer barriers or rename self diffusion as transport diffusion.
- Keep the fixed simulation force field UFF + Greathouse, Lorentz--Berthelot, with `O_carb` 70.5 K/3.11 A and `C` 47 K/3.74 A; preserve charge/electrostatics provenance.
