#!/usr/bin/env bash
set -euo pipefail

root=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
schema=$root/schemas/platform_result.schema.json
validator=$root/scripts/validate_json_schema.sh
bash "$validator" "$root/tests/fixtures/platform_results/infinite_self.json" "$schema"

for state in computed not_computed not_applicable failed; do
    jq -c ".${state}" "$root/tests/fixtures/platform_results/availability_states.json" \
        >"${TMPDIR:-/tmp}/tutrast-availability-${state}.json"
    jq -n --slurpfile value "${TMPDIR:-/tmp}/tutrast-availability-${state}.json" \
        '{schema_version:1,result_type:"D_self_infinite",key:{structure_id:"s",gas_or_mixture_id:"g",conformer_id:"c",temperature_K:300,method_id:"m",direction:[1,0,0]},method:{regime:"infinite_dilution",framework:"rigid",mixture:false,assumptions:[]},force_field_id:"UFF+Greathouse/uff-greathouse-v1",D_self_infinite:$value[0],uncertainty:{standard_error:{status:"not_computed",reason:"n"},confidence_interval:{status:"not_computed",reason:"n"},confidence:"C",basis:"fixture"},provenance:{git_commit:"fixture",input_sha256:{},cache_key:"aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa",parent_result_ids:[]}}' \
        >"${TMPDIR:-/tmp}/tutrast-platform-${state}.json"
    bash "$validator" "${TMPDIR:-/tmp}/tutrast-platform-${state}.json" "$schema"
done
