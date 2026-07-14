#!/usr/bin/env bash
set -euo pipefail

root=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
tutrast=${TUTRAST_EXE:-$root/build/tutrast}
work=${1:-$root/example_output/workflow}
mkdir -p "$work/input" "$work/direct"
bash "$root/tests/fixtures/direct_transport/generate_synthetic_nemd.sh" "$work/input"

args=$work/direct.args
manifest=$work/workflow_tasks.csv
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
    --source-version v1 \
    --source-kind synthetic \
    --charge-version not-applicable-synthetic \
    --electrostatics-method not-applicable-synthetic \
    --output-prefix "$work/direct/result" >"$args"

printf '%s\n' \
    'schema_version,task_id,parent_task_ids,command,arguments_file,result_file,structure_id,gas_or_mixture,temperature_K,pressure_Pa,composition,framework_model,flexibility_level,restart_count' \
    '1,direct,,direct-transport,direct.args,direct/result_direct_transport.json,synthetic,A+B,300,100000,A:0.5;B:0.5,synthetic-rigid,rigid,0' \
    >"$manifest"

"$tutrast" workflow \
    --manifest "$manifest" \
    --cache-dir "$work/cache" \
    --output-prefix "$work/campaign"
printf 'Workflow report: %s/campaign_report.html\n' "$work"
