# Distributed (MPI) Build: Status and Verification

This file tracks the work needed to make the distributed build behave the same as
the serial build. It records the build/run procedure, the fixes that are in place,
the verification performed, and any remaining limitations.

## Build and run

MPI is opt-in and must be enabled at configure time. From the repository root:

```bash
source /opt/intel/oneapi/setvars.sh   # provides mpi.h / mpiexec / MKL
cmake -S . -B build-mpi \
  -DCMAKE_BUILD_TYPE=RelWithDebInfo \
  -DSP_ENABLE_MPI=ON \
  -DSP_ENABLE_MKL=ON \
  -DSP_BUILD_PARALLEL=ON
cmake --build build-mpi --target suanPan --parallel
```

A single `build-mpi/suanPan` binary is produced. Run it through the launcher:

```bash
cd build-mpi
export OMP_WAIT_POLICY=PASSIVE
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
mpiexec -n 2 ./suanPan -nc -f ../Example/Other/MD2D.supan
```

For more than one rank, keep one OpenMP/MKL thread per rank. Passive waiting stops
idle OpenMP workers from spinning while MPI ranks are in collectives.

Coverage is explicit about ranks; it never guesses whether a build is distributed:

```bash
cd build-mpi
bash ../Script/Coverage.sh . --no-tests --mpi 2
```

`Script/Coverage.sh` also accepts `--timeout SECONDS` (default `300`), exports
`OMP_WAIT_POLICY=PASSIVE` by default, and sets `OMP_NUM_THREADS=1` when more than
one MPI rank is requested (unless the caller already set it). CI runs the same
command from the MPI coverage job.

## Distributed sparse solver

When `set sparse_mat 1` is used without an explicit system solver, the distributed
build now selects a cluster solver instead of silently falling back to the
iterative LIS path:

1. MUMPS (`SUANPAN_MUMPS`, the default for LP64 builds),
2. MKL PARDISO cluster (`SUANPAN_MKL`, used when MUMPS is unavailable, e.g. ILP64),
3. `SparseMatClusterLIS` only when neither is available.

An explicit `set system_solver lis ...`, `MUMPS`, or `PARDISO` still wins, so
`Example/Solver/lis.supan` and `Example/Solver/mumps.supan` keep testing their
respective backends. PARDISO and MUMPS already have cluster implementations in
`Domain/MetaMat/Sparse.Cluster`.

## Fixed

| Area | Change |
| --- | --- |
| Recorder ordering | `Domain::record()` runs recorders sequentially in distributed builds. Record summarisation and gathering can issue MPI collectives, and parallel scheduling made ranks call them in different orders, which hung `Example/Solver/ElementalNonviscous.supan` with 2 ranks. |
| Material initialization | `Domain::initialize_material()` and `initialize_section()` initialize sequentially. Wrapper materials such as `Axisymmetric` copy and initialize another material, so the parallel `for_all` allowed a copy to observe a partially published source (the `CAX4.supan` SIGSEGV race). |
| Recorder output | Non-distributed recorders (global energy, modal, eigenvalue, node) write only on rank 0 into an unprefixed file. `FrameRecorder` writes one `P<rank>-` file, filters non-local elements, and `combine()`s them in `save()`. Distributed merges now run inline instead of in detached async tasks. |
| Band determinant | `ezp::pgbsv` gathers the pre-factorization band during `solve()` but evaluates the O(n^3) serial determinant only when `det()`/`sign_det()` is requested. The fix is on ezp `master` and synced to `lite-lib` with `bump.sh`. |
| Default sparse solver | Distributed `StorageScheme::SPARSE`/`SPARSESYMM` defaults to MUMPS, then PARDISO, then LIS; see above. |
| Element loops | `Constraint/Criterion/MinMaxHistory.cpp` evaluates only local elements and gathers the disable set with `allgather`, so every rank disables the same elements. |
| Element loops | `Constraint/Criterion/EnergyEvolution.cpp` computes energy from local elements only, then `allreduce`s the energy and state vectors. |
| Recorders | `Recorder/GlobalRecorder.cpp` sums energies and assembles stiffness/mass matrices from local elements only, then `allreduce`s the result. |
| Integrator | `Solver/Integrator/Implicit/RayleighNewmark.cpp` applies Rayleigh damping to local elements only. |
| MPI helpers | `suanPan.h` provides `allgather(const std::vector<T>&)` alongside the existing `bcast_from_root`, `allreduce` and `reduce`. |
| Tooling / CI | `Script/Coverage.sh` supports `--mpi RANKS`, `--timeout`, and the OMP environment defaults above; the MPI coverage job runs `bash ../Script/Coverage.sh . --no-tests --mpi 2`. |

## Verification

Build used for the runs below: GNU 13.3, Intel MPI 2021.19, Intel MKL 2026.2,
oneTBB, `RelWithDebInfo`, `SP_ENABLE_MPI=ON`, `SP_ENABLE_MKL=ON`,
`SP_BUILD_PARALLEL=ON`.

Three complete sweeps of every example except `Example/Misc` and the
`Example/Other/Example.supan` benchmark, each run through `mpiexec -n 2` with
`OMP_WAIT_POLICY=PASSIVE`, `OMP_NUM_THREADS=1`, `MKL_NUM_THREADS=1`:

| Sweep | Examples | Result | Wall time |
| --- | --- | --- | --- |
| 1 | 368 | 368 pass | 510 s |
| 2 | 368 | 368 pass | 506 s |
| 3 | 368 | 368 pass | 505 s |

The sweeps used an idle-output watchdog (10 s without output = hang) and a hard
120 s cap, so stalled examples would be reported instead of blocking the run.

The official launcher also passes:

```bash
cd build-mpi
bash ../Script/Coverage.sh . --no-tests --mpi 2 --timeout 60
```

All 368 non-benchmark examples and all CLI smoke commands finish successfully.
`Script/Coverage.sh` now skips `Example/Other/Example.supan` because it is a
benchmark that needs minutes even on one rank.

Targeted stress on the previously failing candidates:

- `Example/Element/CAX4.supan`: 40 consecutive 2-rank runs, no crash.
- `Example/Solver/ElementalNonviscous.supan`: 15 consecutive 2-rank runs, no hang.

Representative timings (2 ranks unless noted):

| Example | Before | After |
| --- | --- | --- |
| `ElementalNonviscous.supan` | hang past 60 s | 1.9 s |
| `DC3D4.supan`, banded, 1 rank | ~31 s (`serial_det`) | 1.5 s |
| `DC3D4.supan`, banded, 2 ranks | ~13 s | ~10.7 s (ScaLAPACK communication) |
| `DC3D4.supan`, `sparse_mat 1`, 1 rank | ~106 s (LIS) | 1.4 s (MUMPS) |
| `DC3D4.supan`, `sparse_mat 1`, 2 ranks | n/a | ~10 s (MUMPS) |
| `RayleighNewmark.supan`, 1 / 2 ranks | | 0.37 s / 0.67 s |

Expected/non-blocking output seen while sweeping:

- `peek`/`terminal`/CLI commands print `CLI mode is not available on distributed
  platforms.` by design (`Toolbox/argument.cpp`).
- `BandMatCluster.hpp` warns when the band storage would exceed a full matrix.
- `section US2D M4X3.45/M4X3.2` in `Example/Section/Code.supan` refers to section
  names that do not exist in the parser; unrelated to MPI.
- External `ModuleBundle` examples fail to load their `.so` files unless
  `SP_BUILD_DLL_EXAMPLE=ON`; unrelated to MPI.

## Remaining tasks

- [ ] Keep the Catch2 suite out of MPI coverage (`--no-tests`) until it is
      verified to be rank-safe.
- [ ] Add a regression example that saves `FrameRecorder` output; no bundled
      example exercises it yet.
- [ ] The 2-rank banded/ScaLAPACK path is still slower than one rank on small
      models (`DC3D4.supan`); profile the communication if it becomes important.
