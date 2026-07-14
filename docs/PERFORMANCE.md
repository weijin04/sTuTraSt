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
