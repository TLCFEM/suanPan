# COLOR: CSR adjacency for graph coloring

Status: proposed
Baseline: `1b310588` (`feature/refactor-sort-color`)
Scope: graph representation, element connectivity construction, `sort_color_mis`,
`sort_color_jp`, and their callers.

## 1. Context and findings

The branch removed the old `multiset`-based coloring and introduced a parallel
Jones-Plassmann (`sort_color_jp`) implementation. Both algorithms now treat the
graph as read-only:

- `sort_color_mis` is sequential; it reads row sizes and iterates neighbours.
- `sort_color_jp` converts the input graph to an internal CSR once per call,
  then runs parallel rounds on that CSR.

The production graph is currently `suanpan::graph<T>`, which is
`std::vector<std::set<T>>` in serial builds and
`tbb::concurrent_vector<tbb::concurrent_set<T>>` in multi-threaded builds
(`Toolbox/container.h`). The concurrent containers exist only so that
`Domain::get_element_connectivity` can insert into rows from a parallel
`suanpan::for_all` (`Domain/Domain.cpp:840`).

Prototype measurements (24-core EPYC, GCC 13, `-O3`; indicative, not final):

| Case | Current | CSR |
|---|---:|---:|
| MIS coloring, 100k nodes, avg degree 20 | 232 ms | 11 ms |
| JP coloring, 100k nodes, avg degree 20 | 282 ms | 108 ms |
| Build element line graph, 250k quads (TBB) | 171 ms | 4 ms (parallel CSR) |
| MIS end-to-end, 250k quads | 393 ms | 10.5 ms |
| JP end-to-end, 250k quads | 217 ms | 22 ms |

The important conclusions are:

1. CSR adjacency makes `sort_color_mis` 8-40x faster because neighbour scans
   become contiguous.
2. `sort_color_jp` already uses CSR internally, so changing only the input type
   saves the conversion but not the coloring loop. End-to-end gains require
   changing the build path too.
3. The concurrent containers are the wrong tool. A count -> prefix-sum ->
   parallel-fill builder is faster than concurrent skip-list insertion and does
   not need any concurrent container.
4. 32-bit adjacency indices are enough for FEM models and measured faster than
   `uword`; `off` can stay 64-bit.

## 2. Goals and non-goals

Goals:

- Replace the production adjacency representation with an immutable CSR graph.
- Build the element line graph with a parallel count/fill algorithm, without
  `unordered_map`/`unordered_set`/`concurrent_set` on the hot path.
- Make `sort_color_mis` and `sort_color_jp` consume CSR directly.
- Keep coloring deterministic and preserve the current public behavior
  (element tag mapping, self-loops, `all_elements` flag).
- Keep serial and `SP_BUILD_PARALLEL` builds correct.

Non-goals:

- Changing the coloring algorithm or its color count.
- Parallelizing `sort_color_mis` itself.
- Changing element or node tag conventions.
- Optimizing unrelated MetaMat or solver code.

## 3. Target design

### 3.1 `csr_graph`

Add to a new header `Toolbox/csr_graph.h` (or to `Toolbox/container.h` if a new
file is undesirable):

```cpp
#ifndef CSR_GRAPH_H
#define CSR_GRAPH_H

#include <cstdint>
#include <span>
#include <vector>

#include <suanPan.h> // uword

namespace suanpan {
    struct csr_graph {
        std::vector<uword> off;          // size n + 1
        std::vector<std::uint32_t> idx;  // neighbour indices

        [[nodiscard]] uword size() const noexcept { return off.empty() ? 0 : off.size() - 1; }

        [[nodiscard]] std::span<const std::uint32_t> operator[](uword i) const noexcept {
            return std::span<const std::uint32_t>(idx).subspan(off[i], off[i + 1] - off[i]);
        }
    };
} // namespace suanpan

#endif
```

Requirements:

- `idx` is `std::uint32_t`. Add a check when building: if the number of
  adjacency entries would exceed `UINT32_MAX`, fail with `suanpan_error` or use
  a 64-bit variant. FEM models are far below this.
- `off` is `uword` and must have exactly `n + 1` entries.
- `operator[]` uses `subspan` so an empty `idx` is safe.
- Keep self-loops in the row, matching the current `get_element_connectivity`
  behavior. `sort_color` handles them correctly.
- The type is immutable after construction. Do not add `insert` or mutation.

### 3.2 Parallel builder

The builder replaces the current two-stage hash/set construction. It has two
levels:

1. Node -> incident elements incidence CSR.
2. Element -> adjacent elements line graph CSR.

Pipeline for `n` selected elements and `m` involved nodes:

```
snapshot selected elements -> element_map[local] = tag, local = 0..n-1
build dense node map (tag -> 0..m-1) once
count incidence per node            (parallel, atomics or per-thread counts)
prefix sum -> node_off
fill node_elem                      (parallel, atomic cursors)
for each element: gather node_elem rows, sort + unique, record row size
prefix sum -> csr.off
for each element: gather again, sort + unique, copy into csr.idx
```

Implementation notes:

- Use a dense node index. `Domain` already exposes `get_compact_node_map()`;
  use it if it covers the selected nodes. Otherwise collect the involved node
  tags, sort/unique them once, and map them to dense indices. Do not put a hash
  lookup inside the parallel gather loops.
- The incidence gather for one element is small for typical elements (a few
  nodes, each with a few incident elements). Use a `thread_local`
  `std::vector<std::uint32_t>` buffer inside the parallel body and reuse it.
- `std::sort` + `std::unique` per row both deduplicates and gives stable,
  cache-friendly adjacency. The exact adjacency order does not affect either
  coloring algorithm.
- Self-loops appear naturally because an element is incident to its own nodes.
  Do not remove them; test expectations currently rely on them.
- Use `suanpan::for_each` for parallel loops so serial builds degrade to a
  normal loop. Guard atomics with `#ifdef SUANPAN_MT` only if needed; the
  algorithm also works serially.
- Below a small threshold (for example 4096 elements), run the serial path to
  avoid parallel startup overhead. Serial CSR was already faster than the
  current set-based path.
- Keep temporary memory bounded: incidence is roughly `sum(element_nodes)`
  entries; the final graph is `sum(row_degree)` entries.
- Do not call `shrink_to_fit` in the hot path unless profiling shows it helps;
  it adds a full copy.

Builder API can be a private `Domain` helper plus a small generic utility:

```cpp
// returns false if the requested graph cannot be represented with 32-bit indices
bool build_line_graph_csr(
    uword n_element,
    const std::vector<uword>& element_node_off,
    const std::vector<uword>& element_node,
    const std::vector<uword>& node_off,
    const std::vector<uword>& node_element,
    suanpan::csr_graph& graph
);
```

Exact signatures may change; the important part is the phase order above.

## 4. Work plan

### Phase 1: introduce CSR type and builder

- [ ] Add `Toolbox/csr_graph.h` with `suanpan::csr_graph`.
- [ ] Add the generic count/fill helpers and the per-row gather + `sort`/`unique`
      routine.
- [ ] Add a `make_csr` test helper that accepts an edge list, so tests can build
      graphs without `std::set`.
- [ ] Add unit tests for the type: empty graph, single node, row access,
      prefix sums, self-loops.
- [ ] Register the new header in the MSVC project files if a new header is
      added (`MSVC/suanPan/suanPan/suanPan.vcxproj` and `.vcxproj.filters`).

### Phase 2: rewrite element connectivity construction

- [ ] Rewrite `Domain::get_element_connectivity` (`Domain/Domain.cpp:817`):
  - snapshot selected elements into local indices and `element_map`,
  - build the dense node mapping,
  - build incidence and line-graph CSR using the pipeline in section 3.2,
  - return `std::pair<std::vector<unsigned>, suanpan::csr_graph>`.
- [ ] Preserve `all_elements` semantics: `true` includes all elements,
      `false` uses the active element pool.
- [ ] Preserve the current local-index convention: CSR indices are local
      element indices; `assign_color` maps them back through `element_map`.
- [ ] Remove the `unordered_map`/`unordered_set`/`concurrent_set` path from this
      function.
- [ ] Add a temporary reference implementation (old set-based construction) in
      the tests and compare edge sets for a small model.

### Phase 3: switch coloring algorithms

- [ ] Change signatures to
      `sort_color_mis(const suanpan::csr_graph&)` and
      `sort_color_jp(const suanpan::csr_graph&)`.
- [ ] In `sort_color_mis`:
  - compute degree from `off[I + 1] - off[I]`,
  - keep the existing descending-degree ordering,
  - iterate `for(const auto neighbour : graph[I])`.
- [ ] In `sort_color_jp`:
  - delete the internal offset/adjacency construction
    (`Toolbox/sort_color.hpp:124-132`),
  - build priorities from CSR degrees,
  - keep the parallel selection and coloring rounds unchanged.
- [ ] Keep the `thread_local` color buffer and the deterministic priority
      tie-breaker.
- [ ] Verify both algorithms on empty, single-node, complete, bipartite,
      grid, isolated-node, and random graphs.

### Phase 4: update callers and interfaces

- [ ] `Domain/DomainBase.h`: change
      `get_element_connectivity` return type to
      `std::pair<std::vector<unsigned>, suanpan::csr_graph>`.
- [ ] `Domain/Domain.h` / `Domain/Domain.cpp`: update the override and
      `assign_color`.
- [ ] `Constraint/Criterion/EnergyEvolution.h`: change `suanpan::graph<unsigned>
      map` to `suanpan::csr_graph map`.
- [ ] `Constraint/Criterion/EnergyEvolution.cpp`: only read access is used
      (`map[I]`, `map[I].size()`), so no logic change should be needed.
- [ ] Search for remaining `suanpan::graph` users and migrate or remove them.

### Phase 5: clean up and tests

- [ ] Remove `suanpan::graph` from `Toolbox/container.h` if no production caller
      remains. Keep it only as a test builder if tests still need mutation.
- [ ] Update `UnitTest/TestColor.cpp`:
  - replace `make_graph`/`connect` with the CSR builder,
  - add self-loops explicitly where required,
  - keep the existing coverage: empty, single, complete, self-loops,
    no-self-loops, bipartite, isolated nodes, regular graph, random graphs.
- [ ] Update `UnitTest/TestColoring.cpp`:
  - build CSR graphs from edge lists,
  - replace `set::find` in `check_coloring` with `std::ranges::find` over the
    row span,
  - keep the MIS/JP benchmarks and add a serial-vs-CSR comparison.
- [ ] Update `UnitTest/TestContainer.cpp` if `suanpan::graph` is removed.
- [ ] Add an integration test: build a small model with several elements per
      node, compare the old set-based connectivity (reference helper) with the
      new CSR edge set, then validate both colorings.
- [ ] Run `clang-format` on all changed files.
- [ ] Add any new source files to the relevant `CMakeLists.txt` and MSVC
      projects.

## 5. Parallelization rules

- Parallel loops must go through `suanpan::for_each` (or directly through TBB
  under `SUANPAN_MT`) so serial builds remain correct.
- No `tbb::concurrent_*` containers in the production construction path.
- Count/fill pattern:
  - count pass writes only distinct counters (atomics or per-thread arrays),
  - prefix sum is serial or a parallel scan,
  - fill pass writes to disjoint slices via precomputed offsets/cursors.
- Per-thread scratch buffers must be `thread_local` and reused; do not allocate
  inside the innermost loop.
- The coloring rounds remain parallel over node indices. With CSR, each thread
  scans contiguous rows.
- Do not parallelize the final `color_map` grouping without measuring; it is a
  cheap serial pass.

## 6. Validation

Run at minimum:

```bash
# serial release
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=build/dist
cmake --build build --target suanPan --parallel
./build/suanPan -ct "[Utility.Color]"
./build/suanPan -ct "[Utility.Coloring]"
./build/suanPan -ct "[Utility.Container]"

# multi-threaded TBB release
cmake -S . -B build-tbb -DCMAKE_BUILD_TYPE=Release -DSP_BUILD_PARALLEL=ON
cmake --build build-tbb --target suanPan --parallel
./build-tbb/suanPan -ct "[Utility.Color]"
./build-tbb/suanPan -ct "[Utility.Coloring]"
```

Also:

- Run a representative model that enables coloring with both `MIS` and `JP`
  methods, for example via an `Example/**/*.supan` model that sets the color
  method, and check the reported color count and successful solve.
- Run `Script/Coverage.sh <build_folder>` before merging.
- Optionally build with ASan/UBSan for the new builder; the empty-`idx`
  `subspan` path and the atomic counters are the main risks.

Correctness criteria:

- Same local element mapping (`element_map`) as before.
- Same edge set as the old implementation for the reference models.
- A valid coloring for every test graph; color count should match the old
  implementation or be lower (never higher invalid coloring).
- Both serial and `SP_BUILD_PARALLEL` builds pass.

## 7. Performance targets

Use the prototype numbers as the baseline expectation, not as a guarantee:

- `sort_color_mis` coloring time: at least 8x faster on graphs with average
  degree >= 10.
- `sort_color_jp` from CSR: at least 2x faster than the current
  set -> internal CSR path for the same graph.
- End-to-end (`get_element_connectivity` + coloring), multi-threaded:
  - MIS: at least 10x faster on models with >= 100k elements,
  - JP: at least 3x faster.
- Graph construction: at least 2x faster than the current serial set-based
  path; parallel CSR should be close to linear scaling on the count/fill phases.
- Memory: final adjacency memory at least 4x smaller than the concurrent
  skip-list representation.

If the node tag densification cost turns out to be significant, measure it
separately and keep the dense map cached across calls if the domain permits.

## 8. Risks and mitigations

| Risk | Mitigation |
|---|---|
| Node tags are sparse/large, so a dense index is required | Use `get_compact_node_map()` or build a sorted tag list once; keep the mapping outside the hot gather loops |
| 32-bit `idx` overflow on huge models | Check `idx.size()` during build; provide a 64-bit fallback or fail explicitly |
| Self-loops change coloring behavior | Keep including self-loops, matching current semantics; add a regression test |
| Element/node encoding contains duplicates | `sort` + `unique` per row already deduplicates |
| Parallel build overhead on small models | Use a serial threshold (e.g. 4096 elements) |
| Tests rely on mutable `suanpan::graph` | Keep a test-only builder or a small `make_csr` helper |
| New header missing from MSVC projects | Add it to both `.vcxproj` and `.vcxproj.filters` |
| Performance regressions from atomics | Start with atomics; if contention shows up, switch to per-thread counts plus a reduction pass |

## 9. Rollout

Recommended commit sequence:

1. Add `csr_graph`, the builder utilities, and their unit tests. Keep the old
   path intact.
2. Switch tests to CSR and add the old-vs-new connectivity reference test.
3. Rewrite `get_element_connectivity` and the `DomainBase` interface.
4. Switch `sort_color_mis` / `sort_color_jp` and remove the JP internal
   conversion.
5. Migrate `EnergyEvolution`.
6. Remove the unused concurrent-graph alias and update build files.
7. Run the full validation and coverage scripts; record final benchmark numbers
   in this file.

## Appendix: prototype measurement setup

The prototype built element line graphs from quad meshes and from random sparse
graphs, compared `std::set`, `tbb::concurrent_set`, serial CSR, and parallel
CSR, and timed `sort_color_mis` and `sort_color_jp` separately from graph
construction. The goal was to isolate representation and build costs; final
numbers should be re-measured on the repository model set.
