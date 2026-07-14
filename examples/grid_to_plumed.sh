#!/usr/bin/env bash
set -euo pipefail

usage() {
    cat <<'EOF'
Usage: grid_to_plumed.sh --workdir DIR --temperature K --framework FILE
       --probe Kr|Xe --ts-group ID --from-basin ID --to-basin ID
       [--output-prefix PATH] [--tutrast PATH] [--charge-version ID]
       [--electrostatics-method ID]

DIR must contain grid.cube and input.param. The script runs the compatible
analysis, exports basin_labels.csv, then creates a validated curved-path
PATHMSD reference and plumed_path.dat. UFF+Greathouse/uff-greathouse-v1 and
Lorentz-Berthelot mixing are fixed by the V2 workflow.
EOF
}

workdir=
temperature=
framework=
probe=
ts_group=
from_basin=
to_basin=
output_prefix=
tutrast_exe=${TUTRAST_EXE:-tutrast}
charge_version=not_applicable-neutral-noble-gas-probe
electrostatics_method=not_included-lennard-jones-grid-only

while (($#)); do
    case "$1" in
        --workdir) workdir=${2:?}; shift 2 ;;
        --temperature) temperature=${2:?}; shift 2 ;;
        --framework) framework=${2:?}; shift 2 ;;
        --probe) probe=${2:?}; shift 2 ;;
        --ts-group) ts_group=${2:?}; shift 2 ;;
        --from-basin) from_basin=${2:?}; shift 2 ;;
        --to-basin) to_basin=${2:?}; shift 2 ;;
        --output-prefix) output_prefix=${2:?}; shift 2 ;;
        --tutrast) tutrast_exe=${2:?}; shift 2 ;;
        --charge-version) charge_version=${2:?}; shift 2 ;;
        --electrostatics-method) electrostatics_method=${2:?}; shift 2 ;;
        -h|--help) usage; exit 0 ;;
        *) echo "Error: unknown option $1" >&2; usage >&2; exit 2 ;;
    esac
done

if [[ -z $workdir || -z $temperature || -z $framework || -z $probe \
      || -z $ts_group || -z $from_basin || -z $to_basin ]]; then
    echo "Error: missing required option" >&2
    usage >&2
    exit 2
fi
if [[ $probe != Kr && $probe != Xe ]]; then
    echo "Error: --probe must be Kr or Xe" >&2
    exit 2
fi

workdir=$(cd "$workdir" && pwd)
framework=$(cd "$(dirname "$framework")" && pwd)/$(basename "$framework")
if [[ $tutrast_exe == */* ]]; then
    tutrast_exe=$(cd "$(dirname "$tutrast_exe")" && pwd)/$(basename "$tutrast_exe")
elif ! tutrast_exe=$(command -v "$tutrast_exe"); then
    echo "Error: tutrast executable not found" >&2
    exit 2
fi
if [[ ! -f $workdir/grid.cube || ! -f $workdir/input.param ]]; then
    echo "Error: workdir must contain grid.cube and input.param" >&2
    exit 2
fi
if [[ ! -f $framework ]]; then
    echo "Error: framework file not found: $framework" >&2
    exit 2
fi
if [[ -z $output_prefix ]]; then
    output_prefix=$workdir/${probe}_T${temperature}_ts${ts_group}
fi

(
    cd "$workdir"
    "$tutrast_exe" analyze --export-basin-labels basin_labels.csv
)

processes=$workdir/processes_${temperature}.dat
for required in "$workdir/basis.dat" "$workdir/TS_data.out" "$processes" \
                "$workdir/basin_labels.csv"; do
    if [[ ! -f $required ]]; then
        echo "Error: analysis did not produce $required" >&2
        exit 2
    fi
done

"$tutrast_exe" path \
    --grid "$workdir/grid.cube" \
    --basis "$workdir/basis.dat" \
    --ts "$workdir/TS_data.out" \
    --processes "$processes" \
    --basin-labels "$workdir/basin_labels.csv" \
    --ts-group "$ts_group" \
    --from-basin "$from_basin" \
    --to-basin "$to_basin" \
    --probe "$probe" \
    --framework "$framework" \
    --force-field-id UFF+Greathouse/uff-greathouse-v1 \
    --charge-version "$charge_version" \
    --electrostatics-method "$electrostatics_method" \
    --smooth energy-aware-spline \
    --smooth-tolerance 0.1 \
    --frames 32 \
    --output-prefix "$output_prefix"

if [[ ! -f ${output_prefix}_plumed_path.dat ]]; then
    echo "Error: PLUMED export was not generated" >&2
    exit 2
fi
printf 'PLUMED path ready: %s\n' "${output_prefix}_plumed_path.dat"
