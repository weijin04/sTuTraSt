#!/usr/bin/env bash
set -euo pipefail

if [[ ${1:-} == --available ]]; then
    if command -v jsonschema >/dev/null 2>&1 \
        || python3 -c 'import jsonschema' >/dev/null 2>&1 \
        || command -v npx >/dev/null 2>&1; then
        exit 0
    fi
    exit 1
fi

if [[ $# -ne 2 ]]; then
    printf 'usage: %s INSTANCE SCHEMA\n' "$0" >&2
    exit 2
fi

instance=$1
schema=$2
if command -v jsonschema >/dev/null 2>&1; then
    exec jsonschema -i "$instance" "$schema"
fi
if python3 -c 'import jsonschema' >/dev/null 2>&1; then
    exec python3 -m jsonschema -i "$instance" "$schema"
fi
if command -v npx >/dev/null 2>&1; then
    exec npx --yes \
        --package=ajv-cli@5.0.0 \
        --package=ajv-formats@3.0.1 \
        ajv validate --spec=draft2020 -c ajv-formats \
        -s "$schema" -d "$instance"
fi

printf 'no JSON Schema validator found (jsonschema, Python jsonschema, or npx)\n' >&2
exit 127
