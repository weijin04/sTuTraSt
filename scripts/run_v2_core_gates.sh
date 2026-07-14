#!/usr/bin/env bash
set -euo pipefail

root=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
build_root=${1:-$root/.validation-build}
report_dir=${2:-$root/validation_reports}
mkdir -p "$build_root" "$report_dir/logs" "$report_dir/metrics"

platform=$(uname -s)

run_timed() {
    local name=$1
    shift
    local metric="$report_dir/metrics/$name.json"
    local log="$report_dir/logs/$name.log"
    local rc=0
    if [[ $platform == Darwin ]]; then
        local raw="$metric.raw"
        if /usr/bin/time -l -o "$raw" "$@" >"$log" 2>&1; then
            rc=0
        else
            rc=$?
        fi
        awk '
            NR == 1 && $2 == "real" { wall = $1 }
            /maximum resident set size/ { rss_bytes = $1 }
            END {
                if (wall == "" || rss_bytes == "") exit 1
                printf "{\"wall_seconds\":%.2f,\"peak_rss_kib\":%d}\n", \
                    wall, int((rss_bytes + 1023) / 1024)
            }
        ' "$raw" >"$metric"
        rm -f "$raw"
    else
        if /usr/bin/time -f '{"wall_seconds":%e,"peak_rss_kib":%M}' \
            -o "$metric" "$@" >"$log" 2>&1; then
            rc=0
        else
            rc=$?
        fi
    fi
    return "$rc"
}

sha256_file() {
    if command -v sha256sum >/dev/null 2>&1; then
        sha256sum "$1" | awk '{print $1}'
    elif command -v shasum >/dev/null 2>&1; then
        shasum -a 256 "$1" | awk '{print $1}'
    else
        openssl dgst -sha256 "$1" | awk '{print $NF}'
    fi
}

cpu_model() {
    if [[ $platform == Darwin ]]; then
        sysctl -n machdep.cpu.brand_string 2>/dev/null \
            || system_profiler SPHardwareDataType 2>/dev/null \
                | sed -n 's/^[[:space:]]*Chip:[[:space:]]*//p' \
            || sysctl -n hw.model 2>/dev/null \
            || printf unknown
    elif command -v lscpu >/dev/null 2>&1; then
        lscpu | sed -n 's/^Model name:[[:space:]]*//p' | sed -n '1p'
    elif [[ -r /proc/cpuinfo ]]; then
        sed -n 's/^model name[[:space:]]*:[[:space:]]*//p' /proc/cpuinfo | sed -n '1p'
    else
        uname -m
    fi
}

gpu_model() {
    if command -v nvidia-smi >/dev/null 2>&1; then
        nvidia-smi --query-gpu=name,driver_version --format=csv,noheader 2>/dev/null \
            | paste -sd ';' -
    elif [[ $platform == Darwin ]] && command -v system_profiler >/dev/null 2>&1; then
        system_profiler SPDisplaysDataType 2>/dev/null \
            | sed -n 's/^[[:space:]]*Chipset Model:[[:space:]]*//p' \
            | paste -sd ';' -
    else
        printf not_detected
    fi
}

run_timed configure_off cmake -S "$root" -B "$build_root/off" \
    -DCMAKE_BUILD_TYPE=Release -DTUTRAST_ENABLE_OPENMP=OFF -DBUILD_TESTING=ON
run_timed build_off cmake --build "$build_root/off" -j2
run_timed test_off ctest --test-dir "$build_root/off" --output-on-failure -j2

openmp_cmake_args=()
if [[ $platform == Darwin ]] && command -v brew >/dev/null 2>&1; then
    libomp_root=$(brew --prefix libomp 2>/dev/null || true)
    if [[ -n $libomp_root ]]; then
        openmp_cmake_args+=("-DOpenMP_ROOT=$libomp_root")
    fi
fi
run_timed configure_on cmake -S "$root" -B "$build_root/on" \
    -DCMAKE_BUILD_TYPE=Release -DTUTRAST_ENABLE_OPENMP=ON \
    -DTUTRAST_BUILD_BENCHMARKS=ON -DBUILD_TESTING=ON \
    "${openmp_cmake_args[@]}"
run_timed build_on cmake --build "$build_root/on" -j2
run_timed test_on ctest --test-dir "$build_root/on" --output-on-failure -j2
run_timed benchmark_mixture "$build_root/on/benchmark_mixture_transport"
run_timed benchmark_workflow_parallel env TUTRAST_EXE="$build_root/on/tutrast" \
    bash "$root/benchmarks/benchmark_workflow_parallel.sh" 64 \
    "$build_root/workflow-parallel-benchmark"

run_timed kr_xe_example env TUTRAST_EXE="$build_root/on/tutrast" \
    bash "$root/examples/run_kr_xe_pair.sh" "$build_root/kr_xe"
run_timed reference_transport python3 "$root/scripts/validate_reference_transport.py" \
    "$root/tests/fixtures/reference_transport/public_cases.json" \
    "$report_dir/reference_transport_validation.json"

schema_validator=$root/scripts/validate_json_schema.sh
schema_status=not_run_jsonschema_cli_unavailable
if bash "$schema_validator" --available; then
    run_timed schema_path bash "$schema_validator" \
        "$build_root/on/test-path-cli/result_process_1_path_meta.json" \
        "$root/schemas/path_meta.schema.json"
    run_timed schema_diffusion bash "$schema_validator" \
        "$build_root/on/test-diffusion-cli/result_diffusion_tensor.json" \
        "$root/schemas/diffusion_tensor.schema.json"
    run_timed schema_legacy_network bash "$schema_validator" \
        "$build_root/on/test-legacy-network-export/normalized_T300_network_meta.json" \
        "$root/schemas/legacy_network_metadata.schema.json"
    run_timed schema_kmc bash "$schema_validator" \
        "$build_root/on/test-diffusion-cli/validated_kmc_validation.json" \
        "$root/schemas/kmc_validation.schema.json"
    run_timed schema_uncertainty bash "$schema_validator" \
        "$build_root/on/test-diffusion-cli/validated_uncertainty_report.json" \
        "$root/schemas/uncertainty_report.schema.json"
    run_timed schema_ensemble bash "$schema_validator" \
        "$build_root/on/test-ensemble-cli/result_ensemble_diffusion.json" \
        "$root/schemas/ensemble_diffusion.schema.json"
    run_timed schema_joint_conformer bash "$schema_validator" \
        "$build_root/on/test-ensemble-cli/result_joint_conformer_diffusion.json" \
        "$root/schemas/joint_conformer_diffusion.schema.json"
    run_timed schema_probe bash "$schema_validator" \
        "$build_root/kr_xe/Kr_Xe_probe_comparison.json" \
        "$root/schemas/probe_comparison.schema.json"
    run_timed schema_convergence bash "$schema_validator" \
        "$build_root/kr_xe/Kr_Xe_convergence_report.json" \
        "$root/schemas/convergence_report.schema.json"
    run_timed schema_adsorption bash "$schema_validator" \
        "$build_root/on/test-adsorption-cli/Kr_300K_adsorption_result.json" \
        "$root/schemas/adsorption_result.schema.json"
    run_timed schema_adsorption_batch bash "$schema_validator" \
        "$build_root/on/test-adsorption-batch/scan_batch_summary.json" \
        "$root/schemas/adsorption_batch.schema.json"
    run_timed schema_mixture bash "$schema_validator" \
        "$build_root/on/test-mixture-cli/weak_mixture_transport.json" \
        "$root/schemas/mixture_transport.schema.json"
    run_timed schema_direct bash "$schema_validator" \
        "$build_root/on/test-direct-transport-cli/result_direct_transport.json" \
        "$root/schemas/direct_transport.schema.json"
    run_timed schema_reference_transport bash "$schema_validator" \
        "$report_dir/reference_transport_validation.json" \
        "$root/schemas/reference_transport_validation.schema.json"
    if command -v jq >/dev/null 2>&1; then
        run_timed schema_platform bash "$root/tests/validate_platform_schema.sh"
    fi
    run_timed schema_workflow bash "$schema_validator" \
        "$build_root/on/test-workflow-cli/second_workflow.json" \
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
cpu=$(cpu_model | sed 's/"/\\"/g')
gpu=$(gpu_model | sed 's/"/\\"/g')
[[ -n $cpu ]] || cpu=unknown
[[ -n $gpu ]] || gpu=not_detected
timestamp=$(date -u +%Y-%m-%dT%H:%M:%SZ)
kr_hash=$(sha256_file "$root/examples/kr_xe_pair/Kr.cube")
xe_hash=$(sha256_file "$root/examples/kr_xe_pair/Xe.cube")
legacy_hash=$(sha256_file "$root/tests/fixtures/legacy_periodic_smoke/grid.cube")
off_tests=$(sed -n 's/.*100% tests passed.*out of \([0-9][0-9]*\).*/\1/p' \
    "$report_dir/logs/test_off.log")
on_tests=$(sed -n 's/.*100% tests passed.*out of \([0-9][0-9]*\).*/\1/p' \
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
for name in configure_off build_off test_off configure_on build_on test_on benchmark_mixture benchmark_workflow_parallel kr_xe_example reference_transport; do
    value=$(<"$report_dir/metrics/$name.json")
    comma=,
    [[ $name == reference_transport ]] && comma=
    printf '    "%s":%s%s\n' "$name" "$value" "$comma" >>"$report"
done
printf '  },\n' >>"$report"
printf '  "mip203_gate":{"status":"not_run","reason":"canonical Kr/Xe potential grids and process assets are absent from this repository"},\n' >>"$report"
printf '  "overall_status":"core_passed_MIP203_pending"\n' >>"$report"
printf '}\n' >>"$report"

if [[ $schema_status == passed ]]; then
    run_timed schema_core_report bash "$schema_validator" \
        "$report" "$root/schemas/v2_core_validation.schema.json"
fi

printf 'V2.0 core report: %s\n' "$report"
