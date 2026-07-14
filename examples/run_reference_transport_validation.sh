#!/usr/bin/env bash
set -euo pipefail

root=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
output=${1:-$root/example_output/reference_transport_validation.json}
python3 "$root/scripts/validate_reference_transport.py" \
    "$root/tests/fixtures/reference_transport/public_cases.json" "$output"
bash "$root/scripts/validate_json_schema.sh" \
    "$output" "$root/schemas/reference_transport_validation.schema.json"
printf 'Reference transport validation: %s\n' "$output"
