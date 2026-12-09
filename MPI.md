# Distributed (MPI) Build: Status, Blockers and Pending Tasks

This file tracks the work needed to make the distributed build behave the same as
the serial build. It records what is already fixed, how to reproduce the current
state, the known blockers, and the remaining tasks.

## Build and run

MPI is opt-in and must be enabled at configure time. From the repository root:

```bash
source /opt/intel/oneapi/setvars.sh   # provides mpi.h / mpiexec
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
mpiexec -n 2 ./suanPan -nc -f ../Example/Other/MD2D.supan
```

Coverage is explicit about ranks; it never guesses whether a build is
distributed:

```bash
cd build-mpi
bash ../Script/Coverage.sh . --no-tests --mpi 2
```

`Script/Coverage.sh` also accepts `--timeout SECONDS` (default `300`), exports
`OMP_WAIT_POLICY=PASSIVE` by default, and sets `OMP_NUM_THREADS=1` when more than
one MPI rank is requested (unless the caller already set it). CI runs the same
command from the MPI coverage job.

## Already fixed

| Area | Change |
| --- | --- |
| Element loops | `Constraint/Criterion/MinMaxHistory.cpp` evaluates only local elements and gathers the disable set with `allgather`, so every rank disables the same elements. |
| Element loops | `Constraint/Criterion/EnergyEvolution.cpp` computes energy from local elements only, then `allreduce`s the energy and state vectors. |
| Recorders | `Recorder/GlobalRecorder.cpp` sums energies and assembles stiffness/mass matrices from local elements only, then `allreduce`s the result. |
| Integrator | `Solver/Integrator/Implicit/RayleighNewmark.cpp` applies Rayleigh damping to local elements only. |
| MPI helpers | `suanPan.h` provides `allgather(const std::vector<T>&)` alongside the existing `bcast_from_root`, `allreduce` and `reduce`. |
| Tooling | `Script/Coverage.sh` supports `--mpi RANKS`, `--timeout`, and the OMP environment defaults above. |
| CI | The MPI coverage job runs `bash ../Script/Coverage.sh . --no-tests --mpi 2`. |

Regression checks that pass:

- `Example/Other/MaxHistory.supan`: 2 ranks now finish in well under a second
  (previously stalled for minutes) and match the 1-rank result.
- `Example/Other/MD2D.supan`: 2 ranks finish in under a second; `Global KE` is
  consistent with 1 rank.

## Example sweep (2 ranks)

Every example except `Misc` was run through `mpiexec -n 2` with a hard 180 s
timeout (concurrent workers, so wall times are upper bounds):

| Group | Run | Result |
| --- | --- | --- |
| `Example/Converger` | 7 | all pass |
| `Example/Section` | 21 | all pass |
| `Example/Material` | 129 | all pass |
| `Example/Other` | 36 | all pass (`Example.supan` is a benchmark) |
| `Example/Element` | 102 | 1 crash: `CAX4.supan` |
| `Example/Solver` | 74 | 1 timeout: `ElementalNonviscous.supan` |

Expected/non-blocking output seen in the sweep:

- `peek`/`terminal`/CLI commands print `CLI mode is not available on distributed
  platforms.` by design (`Toolbox/argument.cpp`).
- `BandMatCluster.hpp:63` warns when the band storage would exceed a full matrix.
- `section US2D M4X3.45/M4X3.2` in `Example/Section/Code.supan` refers to section
  names that do not exist in the parser; unrelated to MPI.

## Blockers

### 1. `Example/Solver/ElementalNonviscous.supan` hangs with 2 ranks

- Serial build: ~20 ms.
- MPI build, 1 rank: ~1.2 s.
- MPI build, 2 ranks: still at analysis time `1.70` of `7.00` after 60 s
  (extrapolates to several minutes). Both ranks print identical increments, so
  this is a slowdown, not divergence.
- The model is tiny (2 nodes, 2 elements) and has `ElementalNonviscous` modifiers
  plus `Global KE/SE/VE/NVE` HDF5 recorders active, so the cost is per-increment
  overhead rather than element work.
- Suspects, in order: the distributed sparse fallback (`SparseMatClusterLIS`,
  iterative BiCG with a serial fallback) being much slower with more than one
  rank; per-increment collectives issued by `GlobalRecorder`/`Domain`; the
  modifier's internal eigenvalue solve running on every rank.
- Next step: sample the live process with `gdb -p` (or `perf`, not permitted on
  this host) while it runs under `mpiexec -n 2` to find the dominant frame.
  Comparing `-n 1` against `-n 2` with the same binary already isolates the rank
  count as the trigger.

### 2. `Example/Element/CAX4.supan` intermittently segfaults (SIGSEGV)

- Reproduced once in the sweep (`core.131741`); not reproducible on repeated
  runs, which points at a race.
- Core backtrace:

  ```
  #0 NonlinearCamClay::update_trial_status  (Material3D/Clay/CamClay/NonlinearCamClay.cpp:67)
  #1 Axisymmetric::update_trial_status       (Material2D/Wrapper/Axisymmetric.cpp:52)
  #2 CAX4::update_status                     (Element/Membrane/Axisymmetric/CAX4.cpp:101)
  #3 Domain::update_trial_status             (Domain/DomainState.cpp:506, tbb::parallel_for)
  ```

- In the core, `trial_history`/`current_history` have `n_elem == 0`, so
  `trial_history(0)` returns a reference to address `0` and `compute_da(alpha)`
  dereferences it. The material has `initialized == true`, so `initialize()` was
  considered complete but `NonlinearCamClay::initialize`'s
  `initialize_history(1)` did not stick for that instance.
- The model uses a wrapper material (`Axisymmetric` around `BilinearCC`).
  `Domain::initialize_material()` initializes all materials with
  `suanpan::for_all`, which is `tbb::parallel_for` even in distributed builds,
  while `Axisymmetric::initialize()` calls `Domain::initialized_material_copy()`
  to copy another material. Material copies are made member-wise while the source
  may still be initializing, so a copy can observe a partially published state.
- Only TBB builds are affected; the local serial build has `SP_BUILD_PARALLEL=OFF`,
  which is why the same example never crashes there.
- Candidate fixes (pick one, then stress the example):
  1. Initialize materials (and sections) sequentially, or at least in dependency
     order, instead of through the parallel `for_all`.
  2. Make lazy copies in `initialized_material_copy()` robust: always run
     `initialize_base`/`initialize` on the copy rather than trusting the copied
     `initialized` flag, or publish `initialized` only after the full state is
     consistent (for example copy the object under a lock).
  3. Defensive guard: `NonlinearCamClay::update_trial_status` returns
     `SUANPAN_FAIL` when the history is empty instead of dereferencing `(0)`.

### 3. Per-rank HDF5 output is not combined for global recorders

- `Recorder::combine()` only runs for recorders that override
  `is_distributed()`; `ElementRecorder` does, `GlobalRecorder` does not.
- `GlobalRecorder` now stores global (already reduced) values, so every rank
  writes the same data into `P0-...h5`/`P1-...h5`, and no combined file is
  produced.
- Most examples have `save recorder` commented out, so this is latent. Fix by
  writing only on rank 0 (preferred, data is identical) or by marking the
  recorder distributed and merging.
- `Recorder/FrameRecorder.cpp` is worse: it opens one non-prefixed HDF5 file
  from every rank and truncates it, and it iterates all elements. No example uses
  it today, but it would corrupt output under MPI. It needs per-rank file names
  plus `combine()`, and a `is_local` filter.

### 4. Distributed sparse solver performance

- Without a cluster MUMPS/PARDISO solver, `StorageScheme::SPARSE` falls back to
  `SparseMatClusterLIS`, which uses iterative LIS with a serial fallback and can
  be far slower than the serial SuperLU path.
- Observed: `DC3D4.supan` with `set sparse_mat 1` took ~106 s on 1 MPI rank
  (BiCG in `lis_matvech_csr_serial_fallback`), while the serial build and the
  banded path take about a second.
- The banded cluster path has its own problem: `ezp::pgbsv` calls
  `serial_det()` eagerly in `solve()` (a non-optimized O(n^3) determinant for
  band width close to the matrix size). `DC3D4.supan` (`set sparse_mat 0`,
  n ~ 1300) takes ~31 s on 1 MPI rank versus ~1.2 s serial, and `gdb` sampling
  shows it inside `pgbsv::serial_det`. The determinant is only needed by
  `Solver/Ramm.cpp` (`sign_det()`); it should be computed lazily, only when
  requested, or derived cheaply from the stored factors and pivots.
- `ElementalNonviscous.supan` may be another instance of the same class of
  problem; see blocker 1.

## Pending tasks

- [ ] Profile and fix `ElementalNonviscous.supan` with 2 ranks (blocker 1).
- [ ] Fix the material-initialization race and add a stress loop for `CAX4.supan`
      under a TBB + MPI build (blocker 2).
- [ ] Make `serial_det`/`sign_det` lazy in `ezp::pgbsv` (blocker 4) and re-time
      `DC3D4.supan` on 1 and 2 ranks.
- [ ] Decide the default distributed sparse solver and document it; add MUMPS or
      PARDISO cluster support where available.
- [ ] Mark `GlobalRecorder` output as rank-0-only or distributed; give
      `FrameRecorder` per-rank files and `combine()` support (blocker 3).
- [ ] Re-run the full MPI coverage with a fresh binary:
      `cd build-mpi && bash ../Script/Coverage.sh . --no-tests --mpi 2`.
- [ ] Keep the Catch2 suite out of MPI coverage (`--no-tests`) until it is
      verified to be rank-safe.
- [ ] `Example/Other/Example.supan` is a benchmark; skip it when timing examples
      (it needs more than 200 s even on one rank).
