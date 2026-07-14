#!/usr/bin/env bash
set -euo pipefail

root=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
tutrast=${TUTRAST_EXE:-$root/build/tutrast}
fixture=$root/tests/fixtures/mixture
output=${1:-$root/example_output/mixture/weak}
mkdir -p "$(dirname "$output")"

"$tutrast" mixture \
    --state "$fixture/weak_state.csv" \
    --thermodynamic-factor "$fixture/gamma.csv" \
    --friction "$fixture/friction.csv" \
    --driving "$fixture/driving.csv" \
    --onsager "$fixture/onsager.csv" \
    --temperature 300 \
    --pressure 100000 \
    --adsorbent-density 1000 \
    --source-program synthetic-linear-response \
    --source-version v1 \
    --source-kind synthetic \
    --charge-version not-applicable-synthetic \
    --electrostatics-method not-applicable-synthetic \
    --selectivity A/B \
    --output-prefix "$output"

printf 'Synthetic mixture transport outputs: %s_mixture_transport.json\n' "$output"
