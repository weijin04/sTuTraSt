#!/usr/bin/env bash
set -euo pipefail

root=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
tutrast=${TUTRAST_EXE:-$root/build/tutrast}
output=${1:-$root/example_output/nist_rm8850}
mkdir -p "$(dirname "$output")"

"$tutrast" adsorption \
    --isotherm "$root/tests/fixtures/adsorption/nist_rm8850_ch4_298K.csv" \
    --structure-id NIST-RM-8850-zeolite-Y \
    --gas CH4/reference-experiment \
    --source-program NIST-interlaboratory-reference \
    --source-version doi-10.1007-s10450-020-00253-0 \
    --source-kind experiment \
    --charge-version not_applicable-experimental-reference \
    --electrostatics-method not_applicable-experimental-reference \
    --loading-basis surface-excess \
    --temperature 298.15 \
    --loading-model none \
    --output-prefix "$output"

printf 'NIST RM 8850 import benchmark: %s_adsorption_result.json\n' "$output"
