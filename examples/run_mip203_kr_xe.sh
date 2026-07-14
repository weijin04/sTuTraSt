#!/usr/bin/env bash
set -euo pipefail

root=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
tutrast=${TUTRAST_EXE:-$root/build/tutrast}
assets=${1:?usage: run_mip203_kr_xe.sh CANONICAL_ASSET_DIRECTORY [OUTPUT_DIRECTORY]}
output=${2:-$PWD/mip203_kr_xe_results}

required=(MIP-203.cif Kr.cube Xe.cube basis.dat TS_data.out processes_300.dat convergence.csv)
for name in "${required[@]}"; do
    if [[ ! -s $assets/$name ]]; then
        printf 'Missing canonical MIP-203 asset: %s\n' "$assets/$name" >&2
        exit 2
    fi
done
if [[ ! -x $tutrast ]]; then
    printf 'Executable not found: %s\n' "$tutrast" >&2
    exit 2
fi

mkdir -p "$output"
for probe in Kr Xe; do
    "$tutrast" path \
        --grid "$assets/${probe}.cube" \
        --basis "$assets/basis.dat" \
        --ts "$assets/TS_data.out" \
        --processes "$assets/processes_300.dat" \
        --ts-group 1 --from-basin 1 --to-basin 2 \
        --neighbors 26 --metric lexicographic --hard-mask-energy 250 \
        --framework "$assets/MIP-203.cif" \
        --probe "$probe" --output-prefix "$output/$probe"
done

"$tutrast" compare-probes \
    --kr-path "$output/Kr_path.csv" \
    --kr-processes "$assets/processes_300.dat" \
    --xe-path "$output/Xe_path.csv" \
    --xe-processes "$assets/processes_300.dat" \
    --process-row 1 --temperature 300 \
    --output-prefix "$output/MIP203_Kr_Xe"

"$tutrast" convergence \
    --manifest "$assets/convergence.csv" \
    --BT-abs-tol 0.2 --barrier-abs-tol 0.2 \
    --rate-relative-tol 0.1 --diffusion-relative-tol 0.1 \
    --output-prefix "$output/MIP203_Kr_Xe"

printf 'Candidate MIP-203 acceptance outputs: %s\n' "$output"
printf 'Review input hashes and provenance before marking canonical acceptance passed.\n'
