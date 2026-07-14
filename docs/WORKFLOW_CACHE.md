# Content-addressed workflow cache and runtime provenance

The workflow foundation exposes a deterministic cache identity for every
stage. The identity includes:

- cache schema version and stage name;
- SHA-256 of every named input artifact;
- normalized method options, including model and schema versions;
- sorted immutable parent cache keys.

Length-prefixed canonical fields prevent separator ambiguity. Map order and
parent input order do not change the key; any input hash, option, stage, schema,
or parent change does. Records are stored as:

```text
<cache>/<first-two-key-characters>/<full-key>/result.json
<cache>/<first-two-key-characters>/<full-key>/artifacts.tsv
<cache>/<first-two-key-characters>/<full-key>/artifacts/<sha256>.bin
```

Publication uses a temporary file followed by an atomic rename. Reusing an
existing key is a cache hit only when the payload is byte-identical. A changed
payload under the same identity is rejected as an immutability violation; it is
never silently overwritten. This is deliberate: result correction requires a
new input, option, parent, code/schema version, or cache schema version.

The workflow stores every regular file sharing the declared output prefix as a
content-addressed artifact bundle. Suffixes are validated against traversal,
tab, newline, and duplicate-name attacks; every restored blob is SHA-256
verified. `pes-grid` is handled as a positional-output command and bundles the
cube plus `<cube>.json`. Its implicit atom-mapping and force-field files are
hashed even though they do not appear as command arguments. Old primary-only
cache records remain readable and restore zero auxiliary artifacts.

`ComputationProvenance` now has fields for UTC timestamp, compiler/build, CPU,
GPU visibility, thread count, wall and CPU time, peak RSS, random seeds,
intermediate files, parent result IDs, cache key/hit, restart count, and the
existing input/unit/external-program records. `RuntimeProvenanceTracker`
captures the runtime-dependent subset without requiring CUDA or Python. GPU
reporting in the core is intentionally limited to `CUDA_VISIBLE_DEVICES`; a
launcher or validation script should add the concrete device/driver version.

The cache library does not infer which files are scientifically equivalent.
Callers must normalize units and options and hash all structure, gas,
force-field, charge, condition, conformer, and method inputs that affect a
result. The unit and integration tests prove ordering invariance, option
sensitivity, immutable hits, artifact collision/traversal rejection, complete
bundle restoration, implicit PES force-field invalidation, and runtime
provenance capture.
