#!/usr/bin/env bash
set -euo pipefail

root=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
tutrast=${TUTRAST_EXE:-$root/build/tutrast}
output=${1:-$root/example_output/single_component}
mkdir -p "$output"

"$tutrast" adsorption \
    --isotherm "$root/tests/fixtures/adsorption/langmuir.csv" \
    --structure-id synthetic-langmuir \
    --gas Kr/UFF \
    --source-program synthetic-analytical \
    --source-version langmuir-v1 \
    --source-kind synthetic \
    --charge-version not_applicable-neutral-Kr \
    --electrostatics-method not_included-lennard-jones-only \
    --loading-basis absolute \
    --temperature 300 \
    --loading-model available-site \
    --D-self-infinite 1e-9 \
    --D-self-infinite-se 1e-11 \
    --D-collective 2e-9 \
    --D-collective-se 2e-11 \
    --output-prefix "$output/Kr_300K"

printf 'Synthetic V2.1 outputs: %s\n' "$output"
