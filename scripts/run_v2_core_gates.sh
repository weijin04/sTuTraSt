#!/usr/bin/env bash
set -euo pipefail

root=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
build_root=${1:-$root/.validation-build}
report_dir=${2:-$root/validation_reports}
mkdir -p "$build_root" "$report_dir/logs" "$report_dir/metrics"

run_timed() {
    local name=$1
    shift
    /usr/bin/time -f '{"wall_seconds":%e,"peak_rss_kib":%M}' \
        -o "$report_dir/metrics/$name.json" \
        "$@" >"$report_dir/logs/$name.log" 2>&1
}

run_timed configure_off cmake -S "$root" -B "$build_root/off" \
    -DCMAKE_BUILD_TYPE=Release -DTUTRAST_ENABLE_OPENMP=OFF -DBUILD_TESTING=ON
run_timed build_off cmake --build "$build_root/off" -j2
run_timed test_off ctest --test-dir "$build_root/off" --output-on-failure -j2

run_timed configure_on cmake -S "$root" -B "$build_root/on" \
    -DCMAKE_BUILD_TYPE=Release -DTUTRAST_ENABLE_OPENMP=ON \
    -DTUTRAST_BUILD_BENCHMARKS=ON -DBUILD_TESTING=ON
run_timed build_on cmake --build "$build_root/on" -j2
run_timed test_on ctest --test-dir "$build_root/on" --output-on-failure -j2
run_timed benchmark_mixture "$build_root/on/benchmark_mixture_transport"

run_timed kr_xe_example env TUTRAST_EXE="$build_root/on/tutrast" \
    bash "$root/examples/run_kr_xe_pair.sh" "$build_root/kr_xe"

schema_status=not_run_jsonschema_cli_unavailable
if command -v jsonschema >/dev/null 2>&1; then
    run_timed schema_path jsonschema \
        -i "$build_root/on/test-path-cli/result_process_1_path_meta.json" \
        "$root/schemas/path_meta.schema.json"
    run_timed schema_diffusion jsonschema \
        -i "$build_root/on/test-diffusion-cli/result_diffusion_tensor.json" \
        "$root/schemas/diffusion_tensor.schema.json"
    run_timed schema_legacy_network jsonschema \
        -i "$build_root/on/test-legacy-network-export/normalized_T300_network_meta.json" \
        "$root/schemas/legacy_network_metadata.schema.json"
    run_timed schema_kmc jsonschema \
        -i "$build_root/on/test-diffusion-cli/validated_kmc_validation.json" \
        "$root/schemas/kmc_validation.schema.json"
    run_timed schema_uncertainty jsonschema \
        -i "$build_root/on/test-diffusion-cli/validated_uncertainty_report.json" \
        "$root/schemas/uncertainty_report.schema.json"
    run_timed schema_ensemble jsonschema \
        -i "$build_root/on/test-ensemble-cli/result_ensemble_diffusion.json" \
        "$root/schemas/ensemble_diffusion.schema.json"
    run_timed schema_joint_conformer jsonschema \
        -i "$build_root/on/test-ensemble-cli/result_joint_conformer_diffusion.json" \
        "$root/schemas/joint_conformer_diffusion.schema.json"
    run_timed schema_probe jsonschema \
        -i "$build_root/kr_xe/Kr_Xe_probe_comparison.json" \
        "$root/schemas/probe_comparison.schema.json"
    run_timed schema_convergence jsonschema \
        -i "$build_root/kr_xe/Kr_Xe_convergence_report.json" \
        "$root/schemas/convergence_report.schema.json"
    run_timed schema_adsorption jsonschema \
        -i "$build_root/on/test-adsorption-cli/Kr_300K_adsorption_result.json" \
        "$root/schemas/adsorption_result.schema.json"
    run_timed schema_adsorption_batch jsonschema \
        -i "$build_root/on/test-adsorption-batch/scan_batch_summary.json" \
        "$root/schemas/adsorption_batch.schema.json"
    run_timed schema_mixture jsonschema \
        -i "$build_root/on/test-mixture-cli/weak_mixture_transport.json" \
        "$root/schemas/mixture_transport.schema.json"
    run_timed schema_direct jsonschema \
        -i "$build_root/on/test-direct-transport-cli/result_direct_transport.json" \
        "$root/schemas/direct_transport.schema.json"
    if command -v jq >/dev/null 2>&1; then
        run_timed schema_platform bash "$root/tests/validate_platform_schema.sh"
    fi
    run_timed schema_workflow jsonschema \
        -i "$build_root/on/test-workflow-cli/second_workflow.json" \
        "$root/schemas/workflow_summary.schema.json"
    schema_status=passed
fi

visualization_status=not_run_xmllint_unavailable
if command -v xmllint >/dev/null 2>&1; then
    run_timed visualization_svg xmllint --noout \
        "$build_root/on/test-path-cli/result_process_1_path_visualization.svg" \
        "$build_root/on/test-diffusion-cli/result_diffusion_visualization.svg" \
        "$build_root/on/test-diffusion-cli/validated_uncertainty_visualization.svg" \
        "$build_root/on/test-mixture-cli/weak_separation_visualization.svg" \
        "$build_root/on/test-mixture-cli/weak_upgrade_visualization.svg" \
        "$build_root/on/test-direct-transport-cli/result_direct_transport_visualization.svg"
    visualization_status=passed
fi

commit=$(git -C "$root" rev-parse HEAD)
compiler=$(c++ --version | sed -n '1p' | sed 's/"/\\"/g')
cpu=$(lscpu | sed -n 's/^Model name:[[:space:]]*//p' | sed -n '1p' | sed 's/"/\\"/g')
gpu=not_detected
if command -v nvidia-smi >/dev/null 2>&1; then
    gpu=$(nvidia-smi --query-gpu=name,driver_version --format=csv,noheader 2>/dev/null \
        | paste -sd ';' - | sed 's/"/\\"/g')
    [[ -n $gpu ]] || gpu=not_detected
fi
timestamp=$(date -u +%Y-%m-%dT%H:%M:%SZ)
kr_hash=$(sha256sum "$root/examples/kr_xe_pair/Kr.cube" | awk '{print $1}')
xe_hash=$(sha256sum "$root/examples/kr_xe_pair/Xe.cube" | awk '{print $1}')
legacy_hash=$(sha256sum "$root/tests/fixtures/legacy_periodic_smoke/grid.cube" | awk '{print $1}')
off_tests=$(sed -n 's/.*100% tests passed, 0 tests failed out of \([0-9][0-9]*\).*/\1/p' \
    "$report_dir/logs/test_off.log")
on_tests=$(sed -n 's/.*100% tests passed, 0 tests failed out of \([0-9][0-9]*\).*/\1/p' \
    "$report_dir/logs/test_on.log")

report="$report_dir/v2_core_validation.json"
printf '{\n' >"$report"
printf '  "schema_version":1,\n' >>"$report"
printf '  "scope":"V2.0_core_without_MIP203_canonical_acceptance",\n' >>"$report"
printf '  "git_commit":"%s",\n' "$commit" >>"$report"
printf '  "generated_at_utc":"%s",\n' "$timestamp" >>"$report"
printf '  "compiler":"%s",\n' "$compiler" >>"$report"
printf '  "hardware":{"cpu":"%s","gpu":"%s"},\n' "$cpu" "$gpu" >>"$report"
printf '  "build_type":"Release",\n' >>"$report"
printf '  "openmp_off_tests":{"passed":%s,"failed":0},\n' "$off_tests" >>"$report"
printf '  "openmp_on_tests":{"passed":%s,"failed":0},\n' "$on_tests" >>"$report"
printf '  "schema_validation":"%s",\n' "$schema_status" >>"$report"
printf '  "visualization_validation":"%s",\n' "$visualization_status" >>"$report"
printf '  "force_field":"UFF+Greathouse/uff-greathouse-v1",\n' >>"$report"
printf '  "framework_overrides":{"O_carb":{"epsilon_over_k_K":70.5,"sigma_angstrom":3.11},"C":{"epsilon_over_k_K":47.0,"sigma_angstrom":3.74}},\n' >>"$report"
printf '  "fixture_sha256":{"legacy_grid":"%s","synthetic_Kr_grid":"%s","synthetic_Xe_grid":"%s"},\n' \
    "$legacy_hash" "$kr_hash" "$xe_hash" >>"$report"
printf '  "timings":{\n' >>"$report"
for name in configure_off build_off test_off configure_on build_on test_on benchmark_mixture kr_xe_example; do
    value=$(<"$report_dir/metrics/$name.json")
    comma=,
    [[ $name == kr_xe_example ]] && comma=
    printf '    "%s":%s%s\n' "$name" "$value" "$comma" >>"$report"
done
printf '  },\n' >>"$report"
printf '  "mip203_gate":{"status":"not_run","reason":"canonical Kr/Xe potential grids and process assets are absent from this repository"},\n' >>"$report"
printf '  "overall_status":"core_passed_MIP203_pending"\n' >>"$report"
printf '}\n' >>"$report"

printf 'V2.0 core report: %s\n' "$report"
