#!/usr/bin/env bash
set -euo pipefail

root=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
exe=${TUTRAST_EXE:-$root/build/tutrast}
repetitions=${1:-100}
work=${2:-${TMPDIR:-/tmp}/tutrast-workflow-cache-benchmark}

if [[ ! -x $exe ]]; then
    printf 'Executable not found: %s\n' "$exe" >&2
    exit 2
fi
if [[ ! $repetitions =~ ^[1-9][0-9]*$ ]]; then
    printf 'Repetitions must be a positive integer\n' >&2
    exit 2
fi

rm -rf "$work"
TUTRAST_EXE=$exe "$root/examples/run_multifidelity_workflow.sh" "$work/setup" >/dev/null

run_cold() {
    local index
    for ((index = 1; index <= repetitions; ++index)); do
        "$exe" workflow \
            --manifest "$work/setup/workflow_tasks.csv" \
            --cache-dir "$work/cold-cache-$index" \
            --output-prefix "$work/cold-result-$index" >/dev/null
    done
}

run_warm() {
    local index
    for ((index = 1; index <= repetitions; ++index)); do
        rm -f "$work/setup/direct/result_direct_transport.json"
        "$exe" workflow \
            --manifest "$work/setup/workflow_tasks.csv" \
            --cache-dir "$work/setup/cache" \
            --output-prefix "$work/warm-result-$index" >/dev/null
    done
}

now_ns() {
    python3 -c 'import time; print(time.perf_counter_ns())'
}

cold_start=$(now_ns)
run_cold
cold_end=$(now_ns)
warm_start=$(now_ns)
run_warm
warm_end=$(now_ns)

awk -v cold_ns=$((cold_end - cold_start)) \
    -v warm_ns=$((warm_end - warm_start)) \
    -v repetitions=$repetitions \
    'BEGIN {
        cold_ms = cold_ns / 1e6;
        warm_ms = warm_ns / 1e6;
        print "repetitions,cold_total_ms,warm_total_ms,cold_mean_ms,warm_mean_ms,speedup";
        printf "%d,%.6f,%.6f,%.6f,%.6f,%.6f\n", repetitions,
            cold_ms, warm_ms, cold_ms / repetitions, warm_ms / repetitions,
            cold_ms / warm_ms;
    }'
