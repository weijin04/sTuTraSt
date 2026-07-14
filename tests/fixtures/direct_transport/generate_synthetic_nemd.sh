#!/usr/bin/env bash
set -euo pipefail

output=${1:?output directory required}
mkdir -p "$output"
manifest=$output/nemd_runs.csv
series=$output/nemd_timeseries.csv

printf '%s\n' 'run_id,drive_id,drive_scale,system_length_angstrom,membrane_thickness_angstrom,report_condition,framework_mode,seed' >"$manifest"
printf '%s\n' 'run_id,time_ps,component_id,flux_feed_mol_per_m2_s,flux_permeate_mol_per_m2_s,concentration_feed_mol_per_m3,concentration_permeate_mol_per_m3,control_mass_mol' >"$series"

seed=1000
for drive in drive_A drive_B; do
    for scale in 1 2; do
        for length in 20 40; do
            for repeat in 0 1; do
                run_id=${drive}_s${scale}_l${length}_r${repeat}
                report=0
                if [[ $drive == drive_A && $scale == 1 && $length == 40 ]]; then
                    report=1
                fi
                printf '%s,%s,%s,%s,100,%s,rigid,%s\n' \
                    "$run_id" "$drive" "$scale" "$length" "$report" "$seed" >>"$manifest"
                seed=$((seed + 1))
                for frame in $(seq 0 19); do
                    for component in A B; do
                        awk -v run="$run_id" -v time="$frame" -v drive="$drive" \
                            -v scale="$scale" -v repeat="$repeat" -v component="$component" '
                            BEGIN {
                                factor = repeat == 0 ? 0.99 : 1.01
                                if (drive == "drive_A") {
                                    grad = component == "A" ? -1000 * scale : -100 * scale
                                    flux = component == "A" ? 1.02e-7 * scale : 1.8e-8 * scale
                                } else {
                                    grad = component == "A" ? -200 * scale : -1000 * scale
                                    flux = component == "A" ? 4.0e-8 * scale : 8.2e-8 * scale
                                }
                                mass = component == "A" ? 1.0e-18 : 2.0e-18
                                printf "%s,%d,%s,%.17g,%.17g,1000,%.17g,%.17g\n", \
                                    run, time, component, flux * factor, flux * factor, \
                                    1000 + grad * 1.0e-8, mass
                            }' >>"$series"
                    done
                done
            done
        done
    done
done
