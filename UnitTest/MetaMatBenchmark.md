# MetaMat benchmark

This report accompanies `UnitTest/TestMetaMatAll.cpp`.  It records a run of the
`[MetaMat.Benchmark]` test case on the hardware and software listed below.

## Hardware

| Item | Detail |
|---|---|
| CPU | AMD EPYC 9334 (24 logical cores exposed to the virtual machine, 1 socket, 1 thread/core, 384 MiB L3 cache, 2.0 GHz platform) |
| Memory | 251 GiB visible, 2 GiB swap |
| GPU | NVIDIA L40, 46,068 MiB, compute capability 8.9, driver 580.126.09 |
| OS | Ubuntu 24.04.5 LTS |

## Software and build

| Item | Detail |
|---|---|
| Compiler | GCC 13.3.0, C++20, Release (`-O3`) |
| BLAS/LAPACK | Intel oneMKL 2026.2 (`INTEL_MKL_VERSION` 20260200) |
| MPI | Intel MPI 2021.19 |
| CUDA | 12.6 (V12.6.85) |
| MAGMA | 2.10.0, built for `GPU_TARGET=Ada` (`sm_89`) |
| GSPIKE | bundled submodule |
| suanPan | branch `metamat-audit`, based on commit `b443dece` |
| Build options | `SP_ENABLE_MKL=ON`, `SP_ENABLE_MPI=ON`, `MKL_MPI=intelmpi`, `SP_ENABLE_CUDA=ON`, `SP_ENABLE_MAGMA=ON`, `SP_ENABLE_AVX2=ON`; TBB disabled |

The build reports `This build lacks parallelization support` because TBB is
not enabled.  The benchmark therefore measures the solver implementations and
their accelerator paths, not TBB scaling.

## Benchmark method

- Matrix size: 4096.
- Bandwidth: `max(N / 100, 3) = 40`, i.e. approximately one percent of the
  matrix size.
- Matrix: symmetric positive definite band matrix.  The diagonal is set to
  `1 + sum(off-diagonals)` and the off-diagonal at offset `d` is `1 / (|d| + 1)`,
  so the matrix is diagonally dominant.
- Right-hand side: computed from a deterministic, known solution, so every
  solver is checked against the same exact result.
- `--benchmark-samples 10`; each sample refills the matrix (which invalidates
  the cached factorisation) and performs one solve.  The measured time
  therefore includes assembly/fill, factorisation and the solve.
- Threading: `OMP_WAIT_POLICY=PASSIVE`, `OMP_NUM_THREADS=1`,
  `MKL_NUM_THREADS=1`.  The values below are single-thread host measurements;
  the CUDA and MAGMA rows still use the GPU.
- Values are mean ± sample standard deviation reported by Catch2.

The committed default is deliberately smaller (`N = 512`) so ordinary CI runs
stay fast.  The 4096 case was generated with:

```bash
SUANPAN_BENCHMARK_SIZE=4096 \
OMP_WAIT_POLICY=PASSIVE OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
./build/suanPan -ct "[MetaMat.Benchmark]" --benchmark-samples 10 -r xml
```

## Double precision: full and mixed

`Full` uses double precision factorisation.  `Mixed` requests the mixed
precision path (single precision factorisation with double precision iterative
refinement) where the solver implements it.  `Speedup` is `Full / Mixed`; a
value above one means mixed precision was faster.

| Solver | Family | Full | Mixed | Speedup |
|---|---|---|---|---|
| FullMat | CPU | 941.898 ms ± 3.691 ms | 673.642 ms ± 1.550 ms | 1.40× |
| SymmPackMat | CPU | 568.947 ms ± 3.088 ms | 277.547 ms ± 1.366 ms | 2.05× |
| BandMat | CPU | 2.541 ms ± 36.0 µs | 2.599 ms ± 76.2 µs | 0.98× |
| BandMatSpike | CPU | 2.397 ms ± 22.0 µs | 2.395 ms ± 59.2 µs | 1.00× |
| BandSymmMat | CPU | 1.617 ms ± 10.9 µs | 1.767 ms ± 23.2 µs | 0.92× |
| SparseMatSuperLU | CPU | 48.190 ms ± 204.4 µs | 48.106 ms ± 158.4 µs | 1.00× |
| SparseMatPARDISO | CPU | 66.568 ms ± 432.9 µs | 66.321 ms ± 162.2 µs | 1.00× |
| SparseSymmMatPARDISO | CPU | 50.685 ms ± 1.146 ms | 50.654 ms ± 1.132 ms | 1.00× |
| FullMatCUDA | GPU | 66.524 ms ± 73.3 µs | 35.463 ms ± 162.9 µs | 1.88× |
| BandMatSpikeGPU | GPU | 5.512 ms ± 83.3 µs | 5.525 ms ± 102.4 µs | 1.00× |
| SparseMatCUDA | GPU | 122.242 ms ± 438.0 µs | 289.605 ms ± 524.1 µs | 0.42× |
| BandMatMAGMA | MAGMA | 75.982 ms ± 704.5 µs | 34.400 ms ± 146.0 µs | 2.21× |
| SparseMatMAGMA | MAGMA | 87.250 ms ± 736.2 µs | 86.935 ms ± 257.8 µs | 1.00× |
| FullMatCluster | MPI | 1.086 s ± 2.096 ms | 1.090 s ± 2.068 ms | 1.00× |
| FullSymmMatCluster | MPI | 781.024 ms ± 1.834 ms | 778.971 ms ± 2.181 ms | 1.00× |
| BandMatCluster | MPI | 7.042 ms ± 90.6 µs | 7.068 ms ± 94.1 µs | 1.00× |
| BandSymmMatCluster | MPI | 1.879 ms ± 57.6 µs | 1.881 ms ± 54.0 µs | 1.00× |
| SparseMatClusterMUMPS | MPI | 38.431 ms ± 274.8 µs | 38.278 ms ± 151.3 µs | 1.00× |
| SparseSymmMatClusterMUMPS | MPI | 45.898 ms ± 301.1 µs | 45.863 ms ± 205.0 µs | 1.00× |
| SparseSPDMatClusterMUMPS | MPI | 38.837 ms ± 238.0 µs | 38.657 ms ± 216.7 µs | 1.00× |
| SparseMatClusterPARDISO | MPI | 58.277 ms ± 3.604 ms | 56.242 ms ± 379.1 µs | 1.04× |
| SparseSymmMatClusterPARDISO | MPI | 56.096 ms ± 481.0 µs | 55.689 ms ± 196.1 µs | 1.01× |
| SparseSPDMatClusterPARDISO | MPI | 49.101 ms ± 171.0 µs | 49.126 ms ± 212.8 µs | 1.00× |
| SparseMatFGMRES | CPU | 24.290 ms ± 129.7 µs | 24.257 ms ± 178.4 µs | 1.00× |
| SparseMatClusterLIS | MPI | 36.416 ms ± 167.8 µs | 36.462 ms ± 154.4 µs | 1.00× |

## Single precision

Single precision matrices are solved with their native float factorisation.
`SparseMatFGMRES` and `SparseMatClusterLIS` are omitted because their underlying
libraries only expose double precision interfaces.

| Solver | Family | Full |
|---|---|---|
| FullMat | CPU | 695.135 ms ± 1.192 ms |
| SymmPackMat | CPU | 264.415 ms ± 1.074 ms |
| BandMat | CPU | 1.896 ms ± 15.3 µs |
| BandMatSpike | CPU | 1.855 ms ± 53.4 µs |
| BandSymmMat | CPU | 1.389 ms ± 14.3 µs |
| SparseMatSuperLU | CPU | 47.216 ms ± 143.6 µs |
| SparseMatPARDISO | CPU | 60.352 ms ± 1.406 ms |
| SparseSymmMatPARDISO | CPU | 46.616 ms ± 1.203 ms |
| FullMatCUDA | GPU | 15.001 ms ± 125.5 µs |
| BandMatSpikeGPU | GPU | 4.638 ms ± 53.0 µs |
| SparseMatCUDA | GPU | 111.373 ms ± 2.364 ms |
| BandMatMAGMA | MAGMA | 11.856 ms ± 108.5 µs |
| SparseMatMAGMA | MAGMA | 81.476 ms ± 267.5 µs |
| FullMatCluster | MPI | 2.249 s ± 18.992 ms |
| FullSymmMatCluster | MPI | 397.561 ms ± 785.7 µs |
| BandMatCluster | MPI | 5.325 ms ± 74.8 µs |
| BandSymmMatCluster | MPI | 1.603 ms ± 27.0 µs |
| SparseMatClusterMUMPS | MPI | 32.179 ms ± 98.9 µs |
| SparseSymmMatClusterMUMPS | MPI | 38.154 ms ± 269.6 µs |
| SparseSPDMatClusterMUMPS | MPI | 30.093 ms ± 749.8 µs |
| SparseMatClusterPARDISO | MPI | 52.876 ms ± 310.9 µs |
| SparseSymmMatClusterPARDISO | MPI | 50.920 ms ± 111.9 µs |
| SparseSPDMatClusterPARDISO | MPI | 46.872 ms ± 2.022 ms |

## Notes

- The `Mixed` column only differs for solvers that implement the mixed
  algorithm: the CPU dense and banded classes, `FullMatCUDA`, `SparseMatCUDA`
  and `BandMatMAGMA`.  `BandMatSpikeGPU` always uses the GSPIKE mixed solver for
  double input, and the remaining solvers ignore `Precision::MIXED`, so their
  two columns follow the same code path and are expected to match.
- At this size the full dense direct solvers are dominated by factorisation,
  which is why the mixed path is noticeably faster for `SymmPackMat`,
  `FullMatCUDA` and `BandMatMAGMA`.  Conversely, `SparseMatCUDA` pays for the
  extra single precision factorisation and refinement on the GPU at this
  problem size.
- The MPI solvers were run with a single process.  Their timings include the
  BLACS/MPI setup overhead and are not a multi-rank scaling measurement.
