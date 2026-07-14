#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 2 || $# -gt 3 ]]; then
  echo "Usage: $0 <case-dir-with-input.param-and-grid.cube> <output-dir> [tutrast]" >&2
  exit 2
fi

case_dir=$(realpath "$1")
output_dir=$(realpath -m "$2")
tutrast=${3:-$(cd "$(dirname "$0")/.." && pwd)/build/tutrast}
tutrast=$(realpath "$tutrast")

for input in input.param grid.cube; do
  if [[ ! -f "$case_dir/$input" ]]; then
    echo "Error: missing $case_dir/$input" >&2
    exit 2
  fi
done
mkdir -p "$output_dir"
cp "$case_dir/input.param" "$case_dir/grid.cube" "$output_dir/"

(
  cd "$output_dir"
  "$tutrast" analyze \
    --export-basin-labels basin_labels.csv \
    --export-network-prefix normalized

  shopt -s nullglob
  states=(normalized_T*_network_states.csv)
  if (( ${#states[@]} == 0 )); then
    echo "Error: analysis produced no periodic jump network" >&2
    exit 3
  fi
  for states_file in "${states[@]}"; do
    tag=${states_file#normalized_T}
    tag=${tag%_network_states.csv}
    "$tutrast" diffusion \
      --states "$states_file" \
      --edges "normalized_T${tag}_network_edges.csv" \
      --cell "normalized_T${tag}_cell.dat" \
      --temperature "${tag//p/.}" \
      --output-prefix "diffusion_T${tag}"
  done
)

echo "Grid-to-D_self_infinite reports written to $output_dir"
