#!/usr/bin/env bash
set -euo pipefail

root=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
tutrast=${TUTRAST_EXE:-$root/build/tutrast}
output=${1:-$root/example_output/adsorption_temperature_scan}
mkdir -p "$(dirname "$output")"

"$tutrast" adsorption-batch \
    --manifest "$root/tests/fixtures/adsorption/manifest.csv" \
    --output-prefix "$output"

printf 'Synthetic temperature/pressure/loading scan: %s_combined_scan.csv\n' "$output"
