#!/usr/bin/env bash
set -euo pipefail

root=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
exe=${TUTRAST_EXE:-$root/build/tutrast}
task_count=${1:-32}
work=${2:-${TMPDIR:-/tmp}/tutrast-workflow-parallel-benchmark}
parallel_jobs=${TUTRAST_BENCHMARK_JOBS:-4}

if [[ ! -x $exe ]]; then
    printf 'Executable not found: %s\n' "$exe" >&2
    exit 2
fi
for value in "$task_count" "$parallel_jobs"; do
    if [[ ! $value =~ ^[1-9][0-9]*$ ]]; then
        printf 'Task count and job count must be positive integers\n' >&2
        exit 2
    fi
done

rm -rf "$work"
mkdir -p "$work/input"
work=$(cd "$work" && pwd)
bash "$root/tests/fixtures/direct_transport/generate_synthetic_nemd.sh" "$work/input"

manifest=$work/workflow_tasks.csv
printf '%s\n' \
    'schema_version,task_id,parent_task_ids,command,arguments_file,result_file,structure_id,gas_or_mixture,temperature_K,pressure_Pa,composition,framework_model,flexibility_level,restart_count' \
    >"$manifest"

for ((index = 1; index <= task_count; ++index)); do
    task=$(printf 'direct_%03d' "$index")
    args=$work/$task.args
    mkdir -p "$work/results/$task"
    printf '%s\n' \
        --manifest "$work/input/nemd_runs.csv" \
        --series "$work/input/nemd_timeseries.csv" \
        --components A:0.5,B:0.5 \
        --selectivity A/B \
        --temperature 300 \
        --feed-pressure 100000 \
        --permeate-pressure 10000 \
        --direction x \
        --source-program synthetic-nemd \
        --source-version "benchmark-task-$index" \
        --source-kind synthetic \
        --charge-version not-applicable-synthetic \
        --electrostatics-method not-applicable-synthetic \
        --output-prefix "$work/results/$task/result" >"$args"
    printf '1,%s,,direct-transport,%s,results/%s/result_direct_transport.json,synthetic-%s,A+B,300,100000,A:0.5;B:0.5,synthetic-rigid,rigid,0\n' \
        "$task" "$(basename "$args")" "$task" "$task" >>"$manifest"
done

now_ns() {
    python3 -c 'import time; print(time.perf_counter_ns())'
}

run_case() {
    local jobs=$1
    local label=$2
    rm -rf "$work/cache-$label" "$work/results"
    mkdir -p "$work/results"
    local start end
    start=$(now_ns)
    if ! "$exe" workflow \
            --manifest "$manifest" \
            --cache-dir "$work/cache-$label" \
            --jobs "$jobs" \
            --output-prefix "$work/$label" >/dev/null; then
        return 1
    fi
    end=$(now_ns)
    printf '%s' "$((end - start))"
}

serial_ns=$(run_case 1 serial)
parallel_ns=$(run_case "$parallel_jobs" parallel)

awk -v tasks="$task_count" -v jobs="$parallel_jobs" \
    -v serial_ns="$serial_ns" -v parallel_ns="$parallel_ns" '
    BEGIN {
        serial_ms = serial_ns / 1e6;
        parallel_ms = parallel_ns / 1e6;
        print "tasks,parallel_jobs,serial_total_ms,parallel_total_ms,speedup";
        printf "%d,%d,%.6f,%.6f,%.6f\n", tasks, jobs,
            serial_ms, parallel_ms, serial_ms / parallel_ms;
    }'
