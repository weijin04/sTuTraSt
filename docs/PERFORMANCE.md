# Performance benchmarks

## Parallel workflow DAG

`benchmarks/benchmark_workflow_parallel.sh` creates 64 independent direct-
transport analysis tasks with distinct cache identities and compares fresh
`--jobs 1` and `--jobs 4` executions. On commit
`72737a98f60cbc19f4693fc9591aada0b90183be`, Apple Clang 21 Release/OpenMP
enabled on Apple M4 Pro, serial execution took 198.154 ms and four-task
execution took 100.778 ms: 1.97x speedup and 49.2% parallel efficiency. The
complete benchmark process used 14,912 KiB peak RSS.

This measures scheduler plus adapter/I/O throughput for small independent
tasks. It is not an MD acceleration claim. Nested OpenMP and external-engine
thread counts must be limited to prevent oversubscription.

## Immutable workflow cache

`benchmarks/benchmark_workflow_cache.sh` measures the complete workflow process,
including executable startup, manifest/input hashing, primary-result restore or
direct-transport recomputation, and summary JSON/CSV/HTML writes. Fixture
generation is outside the timer. A cold repetition uses a new cache directory;
a warm repetition removes the primary output and requires restoration from the
existing immutable cache.

On commit `da771c4566ccd2a4c092d2f4c207da1855fc19ac`, GCC 15.2.0 Release with
OpenMP enabled on the AMD Ryzen 9 9950X3D, the cache restored the complete five-
file direct-transport bundle. One hundred cold executions took 350.148 ms
(3.501 ms each) and 100 warm executions took 293.232 ms (2.932 ms each), an
end-to-end 1.19x speedup. The task-level provenance for the final repetitions
recorded 1.822 ms cold versus 0.558 ms cached, a 3.26x in-process stage speedup,
and 6,216 versus 5,592 KiB peak RSS. A separate `/usr/bin/time` process sample
reported 6,372 KiB cold and 5,892 KiB warm.

The small fixture is dominated by process startup and report writing, so this
is primarily a cache-correctness/overhead benchmark. It does not predict the
speedup for expensive path, GCMC, EMD, or NEMD producers; the cache avoids only
work whose primary immutable result is already present.

## Direct NEMD adapter

The V2.3 end-to-end benchmark imports 16 independent-run records and 640
long-form component samples, performs all stationarity, conservation,
repeat-error, linear-response, finite-size, matrix, and selectivity checks, and
writes five outputs. On commit `72737a98f60cbc19f4693fc9591aada0b90183be`
with Apple Clang 21 Release/OpenMP enabled on Apple M4 Pro, 100 separate CLI
executions averaged 3.569 ms per execution. A separate single execution used
3,024 KiB peak RSS.

Process startup, CSV parsing, and output replacement are included; synthetic
fixture generation is excluded. This is adapter-analysis throughput, not MD
simulation speed and not a material transport prediction.

## Mixture Maxwell--Stefan solver

`benchmark_mixture_transport` constructs dense, symmetric component-exchange
friction matrices and runs the full V2.2 analysis without Onsager input or
nonzero uncertainty perturbations. The timer covers validation, dense matrix
assembly, pivoted solve, flux/selectivity diagnostics, and upgrade evaluation.

Reference run on commit `c545310fa920d24e7b072ac20f2fff8e02d988db`, with
GCC 15.2.0, C++17 Release, on an AMD Ryzen 9 9950X3D:

| Components | Repetitions | Mean solve time | Process peak RSS |
| ---: | ---: | ---: | ---: |
| 2 | 1,000 | 0.000410 ms | 4,104 KiB |
| 8 | 250 | 0.001402 ms | 4,104 KiB |
| 32 | 62 | 0.010851 ms | 4,360 KiB |
| 128 | 15 | 0.292553 ms | 5,384 KiB |

The solver uses dense matrices and therefore has cubic asymptotic solve cost;
the large component counts above are scaling checks, not typical gas mixtures.
Nonzero uncertainty propagation performs additional solves per uncertain
parameter, while Onsager validation adds a dense symmetric eigensolve. These
synthetic timings exclude GCMC/EMD generation and file I/O and are not physical
material predictions.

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

## Continuous-time kMC validation

The analytical 1D fixture was validated with 1,024 independent runs, 100,000
expected events per run, 24 logarithmic observation times, and 1,000 bootstrap
resamples. The fixed master seed was `20260714`. Both executions generated the
same 102,412,305 events; after removing the recorded thread-count metadata,
their validation JSON and MSD series were byte-identical.

| OpenMP threads | Wall time | Peak RSS | CPU utilization |
| ---: | ---: | ---: | ---: |
| 1 | 1.93 s | 6,792 KiB | 99% |
| 8 | 0.28 s | 5,288 KiB | 769% |

This single-run comparison corresponds to a 6.9x wall-time speedup. The kMC
estimate was 2.00391e-18 m^2/s versus the exact 2.00000e-18 m^2/s (0.195%
relative difference); its run-bootstrap 95% interval was
[1.83664e-18, 2.18309e-18] m^2/s and the selected MSD fit had R^2 = 0.999821.
The default online mode estimated 1,843,200 bytes of trajectory-statistics
storage. Peak RSS includes the executable and runtime libraries. These are
single wall-clock measurements on the CPU/compiler described above, not
multi-repeat performance confidence intervals.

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

### Multi-path and coarse/fine regression cost

Commit `cb6ddf9` was checked with the deterministic 9 x 7 x 1 competing-channel
fixture. The two routes pass different points of one TS group and have known
original-grid barriers of 2 and 3 kJ/mol.

| Mode | Searches | Paths | Search wall | Search CPU | Peak RSS |
| --- | ---: | ---: | ---: | ---: | ---: |
| distinct `--k-paths 2` | 10 deviation searches | 2 | 1.41 ms | 1.41 ms | 4,656 KiB |
| `--coarse-factor 2 --refine-radius 1.5` | coarse + corridor refine | 1 | 0.186 ms | 0.186 ms | 4,812 KiB |

The coarse guide reported 0 kJ/mol because block reduction is deliberately
optimistic, while the retained fine path remained 2 kJ/mol. Metadata therefore
records `final_barrier_source=original_grid`. The fine corridor contained 62
of 63 wrapped nodes in this deliberately tiny smoke fixture, so this number is
a correctness regression, not evidence of large-grid acceleration.

Multi-path search reuses the loaded grid and implicit neighbor generator. It
stores only accepted/candidate paths plus predecessor-based search state; its
deviation-search budget is fixed at 4,096 rather than growing quadratically
with grid-node count. Coarse corridor construction rasterizes segment bounding
boxes in Cartesian space and does not compare every grid point against every
centerline segment. Large-grid speedup remains input-dependent and must be
reported from supplied benchmark inputs rather than inferred from this small
fixture.
