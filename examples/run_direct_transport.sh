#!/usr/bin/env bash
set -euo pipefail

root=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
tutrast=${TUTRAST_EXE:-$root/build/tutrast}
output=${1:-$root/example_output/direct_transport/synthetic}
input=${output}_input
mkdir -p "$(dirname "$output")"

bash "$root/tests/fixtures/direct_transport/generate_synthetic_nemd.sh" "$input"
"$tutrast" direct-transport \
    --manifest "$input/nemd_runs.csv" \
    --series "$input/nemd_timeseries.csv" \
    --components A:0.5,B:0.5 \
    --selectivity A/B \
    --temperature 300 \
    --feed-pressure 100000 \
    --permeate-pressure 10000 \
    --direction x \
    --source-program synthetic-nemd \
    --source-version v1 \
    --source-kind synthetic \
    --charge-version not-applicable-synthetic \
    --electrostatics-method not-applicable-synthetic \
    --output-prefix "$output"

printf 'Synthetic direct-transport output: %s_direct_transport.json\n' "$output"
