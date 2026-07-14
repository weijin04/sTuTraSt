#!/usr/bin/env bash
set -euo pipefail

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
tutrast_exe=${TUTRAST_EXE:-tutrast}
output_dir=${1:-$PWD/kr_xe_pair_results}
mkdir -p "$output_dir"

for probe in Kr Xe; do
    "$tutrast_exe" path \
        --grid "$script_dir/kr_xe_pair/${probe}.cube" \
        --basis "$script_dir/kr_xe_pair/basis.dat" \
        --ts "$script_dir/kr_xe_pair/TS_data.out" \
        --processes "$script_dir/kr_xe_pair/processes_300.dat" \
        --ts-group 1 --from-basin 1 --to-basin 2 \
        --neighbors 6 --metric lexicographic --hard-mask-energy 10 \
        --probe "$probe" --output-prefix "$output_dir/$probe"
done

"$tutrast_exe" compare-probes \
    --kr-path "$output_dir/Kr_path.csv" \
    --kr-processes "$script_dir/kr_xe_pair/processes_300.dat" \
    --xe-path "$output_dir/Xe_path.csv" \
    --xe-processes "$script_dir/kr_xe_pair/processes_300.dat" \
    --process-row 1 --temperature 300 \
    --output-prefix "$output_dir/Kr_Xe"

"$tutrast_exe" convergence \
    --manifest "$script_dir/kr_xe_pair/convergence.csv" \
    --BT-abs-tol 0.2 --barrier-abs-tol 0.2 \
    --rate-relative-tol 0.1 --diffusion-relative-tol 0.1 \
    --output-prefix "$output_dir/Kr_Xe"

printf 'Kr/Xe comparison ready: %s\n' \
    "$output_dir/Kr_Xe_probe_comparison.json"
printf 'Kr/Xe sensitivity ready: %s\n' \
    "$output_dir/Kr_Xe_convergence_report.json"
