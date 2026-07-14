# Performance benchmarks

## Deterministic periodic Markov solver

The benchmark constructs a periodic ring with spatially varying reversible
rates.  Its cell problem is non-trivial, while the graph remains sparse with
two directed edges per state.  It reports solver wall time and process peak
RSS; input construction occurs before the timer but contributes to peak RSS.

Build and run:

```sh
cmake -S . -B build-benchmark -DCMAKE_BUILD_TYPE=Release \
  -DTUTRAST_ENABLE_OPENMP=OFF -DTUTRAST_BUILD_BENCHMARKS=ON
cmake --build build-benchmark -j2
build-benchmark/benchmark_markov_diffusion 10000 50000 100000
```

Reference run on 2026-07-14:

- CPU: AMD Ryzen 9 9950X3D, 16 cores / 32 threads
- Compiler: GCC 15.2.0
- Build: C++17 Release, OpenMP disabled
- Commit under test: `4060b11cce89fd07cd7000c95e3ae193c1b5c7e5`

| States | Directed edges | Solver wall time | Peak RSS | Converged |
| ---: | ---: | ---: | ---: | :---: |
| 10,000 | 20,000 | 9.91 ms | 13,448 KiB | yes |
| 50,000 | 100,000 | 78.25 ms | 52,352 KiB | yes |
| 100,000 | 200,000 | 221.92 ms | 102,672 KiB | yes |

These numbers characterize the deterministic sparse network solver only. They
do not include grid generation, basin/TS detection, path extraction, kMC,
GCMC, or EMD/NEMD.  Results on other CPUs and network condition numbers will
vary; the executable is supplied so every release can be remeasured.

## Periodic path search

The original 36 x 36 x 36 public TuTraSt fixture was read with
`--index-origin 1`; process row 3 connects basis 1 to 2 through TS group 2.
The search used 26 neighbors, a 100 kJ/mol hard mask, dense edge checks, and
the exact zero process crossing.

| Metric | Path points | Barrier | Search wall time | Peak RSS |
| --- | ---: | ---: | ---: | ---: |
| minimax (default) | 26 | 3 kJ/mol | 0.356 s | 18,960 KiB |
| lexicographic | 26 | 3 kJ/mol | 4.69 s | 173,164 KiB |

Minimax uses a bottleneck pass followed by an additive tie-break pass within
the optimal barrier. Lexicographic search additionally carries incoming edge
direction so curvature remains a valid path-state cost; this explains its
larger constant memory. Both modes use implicit adjacency, and neither builds
an all-edge matrix. The measurements include path search but exclude input
parsing and output serialization; end-to-end minimax wall time was 0.36 s.

### Ordered-region batch and frame export

Commit `fb637fbf2e1a` was rebuilt with GCC 15.2.0, C++17 Release, and OpenMP
enabled. The same 36 x 36 x 36 public fixture was re-analyzed to produce the
cube-hash-bound basin-label sidecar, then all 30 directed process rows (15 TS
groups) were solved with 26 neighbors, a 250 kJ/mol hard mask, ordered
basin--TS--basin constraints, zero-tolerance energy-aware simplification, and
a 32-frame request.

| Quantity | Result |
| --- | ---: |
| Legacy analysis plus basin sidecar | 0.10 s wall, 9,212 KiB peak RSS |
| All 30 paths, end to end | 21.10 s wall, 71,536 KiB peak RSS |
| Sum / mean recorded search time | 19.00 s / 0.633 s per edge |
| Raw / simplified centerline points | 534 / 221 |
| Export frames | 32--34 per edge |
| Edges requiring adaptive frame increase | 8 of 30 |
| Maximum frame chord-distance CV | 4.965% |
| Ordered/crossing/hard-mask/barrier/QC pass | 30 of 30 |

The simplifier removed 58.6% of redundant centerline points without changing
the barrier or region sequence. Export validation is intentionally run before
any batch file is opened and repeated while writing; this adds bounded work but
prevents a late unsafe path from leaving a partially written batch. Search is
currently serial across process rows, so this is a correctness baseline rather
than the final parallel-performance target.

### Full path-QC and reversible-edge cache

Commit `f94af43c1eaf` was rebuilt with the same compiler and Release/OpenMP
settings. In addition to the preceding gates, every path was checked for a
strictly lower route avoiding its selected TS, continuous self-intersection,
abnormal frame spacing, and nearest hard-mask clearance. Exact reverse process
pairs reuse the reversed node/image sequence and bypass result, but every
reused path is independently reconstructed, densely sampled, validated, and
exported.

| Quantity | 250 kJ/mol mask | 10 kJ/mol mask |
| --- | ---: | ---: |
| All 30 paths, end to end | 16.96 s | 17.60 s |
| Selected-path search sum | 10.99 s | 11.39 s |
| Bounded bypass-audit search sum | 3.58 s | 3.70 s |
| Reverse cache hits | 15 of 30 | 15 of 30 |
| Peak RSS | 71,740 KiB | 64,236 KiB |
| Valid paths | 30 of 30 | 30 of 30 |
| Paths with numeric hard-mask clearance | 0 of 30 | 30 of 30 |
| Minimum reported hard-mask clearance | not applicable | 0.1000 A |
| Maximum frame chord-distance CV | 4.965% | 4.965% |

At the original 250 kJ/mol setting, no cube node is above the mask and
clearance is therefore correctly `not_applicable`. The 10 kJ/mol run exercises
the non-empty periodic distance transform without changing the accepted
paths. The like-for-like 250 kJ/mol result is 19.6% faster than the earlier
21.10 s batch despite the additional QC. These are single-run wall-clock
measurements, not statistical performance intervals.
