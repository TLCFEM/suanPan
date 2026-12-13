<!--
  Copyright (C) 2017-2027 Theodore Chang

  This program is free software: you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation, either version 3 of the License, or
  (at your option) any later version.

  This program is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
  GNU General Public License for more details.

  You should have received a copy of the GNU General Public License
  along with this program.  If not, see <http://www.gnu.org/licenses/>.
-->

# AGENTS.md

suanPan is a C++20 FEM framework. Library code, the CLI, and the Catch2 tests all link into a single executable named `suanPan`; there is no per-module library and no CTest suite.

## Build

- Initialize submodules if missing: `git submodule update --init --recursive`. `Include/ezp` is only used for MPI builds and `Include/GSPIKE` only for CUDA builds.
- Standard local build (same as `CONTRIBUTING.md`):

  ```bash
  cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=build/dist
  cmake --build build --target install --parallel
  ```

  Use `--target suanPan` instead of `install` for a quicker test binary at `build/suanPan` (or `build/<Config>/` with multi-config generators).
- Defaults: bundled OpenBLAS, AVX2 on x86, HDF5 on, serial (no TBB). Main switches: `SP_BUILD_PARALLEL` (TBB), `SP_ENABLE_VTK`, `SP_ENABLE_MKL`, `SP_ENABLE_CUDA` / `SP_ENABLE_MAGMA`, `SP_ENABLE_AOCL`. `SP_ENABLE_MPI` is only declared in the `SP_ENABLE_MKL` branch, so MPI builds require MKL.
- `build/`, `build-*`, `cmake-build*`, and `dist` are git-ignored. This workspace may already contain configured build directories with different options; check `CMakeCache.txt` before trusting one.
- `Script/CompileAll.sh` rebuilds every `cmake-build*` and `build/*` directory sequentially; it is not a quick check.
- Configure-time writes can dirty the tree: `Toolbox/revision.h` is generated from git HEAD and marked `assume-unchanged`, and options such as `SP_ENABLE_ARMA_SMALL_MEMORY` (or an older MKL) apply patches to vendored code. Do not treat those as hand edits.

## Tests

- Tests are Catch2, live in `UnitTest/`, and are compiled into the `suanPan` executable.
- Run the full suite with a built binary:

  ```bash
  ./build/dist/bin/suanPan -ct
  ```

  `-ct` / `--catch2test` is handled before CLI parsing; remaining arguments go to Catch2. Use `-ct "Exact test name"`, `-ct "[Utility.Binomial]"` for a tag, or `-ct --list-tests`.
- There is no `ctest` target; `cmake --build build --target test` will not run these tests.
- Add tests as `Test<Subject>.cpp` and list the file in `UnitTest/CMakeLists.txt` (`target_sources` is explicit, not globbed).
- `Script/Coverage.sh <build_folder>` is the end-to-end check: it runs every `Example/**/*.supan` except `Misc`, smoke-tests CLI flags, then Catch2 with `~"Large Mixed Precision" ~"Large Sparse Solve Type"` excluded (the known slow tests). Run it from inside the build folder with `../Example` present.
- `-t` / `--test` is currently a no-op placeholder; do not use it to verify behavior. CI's normal "Test" step only runs `suanPan -v`; the full suite runs in the coverage job.

## Architecture and adding features

- Entry point: `suanPan.cpp` -> `argument_parser()` in `Toolbox/argument.cpp`. Interactive/model-file commands go through `process_command()` in `Toolbox/command.cpp`.
- Model files are text commands (`.supan`, legacy `.sp`). `-f` accepts a path and also tries adding or switching those suffixes. Run one with `./build/suanPan -nc -f Example/Element/B21`; `Example/` is the best reference for command syntax.
- `Step/Bead.h` is the top-level container of one or more `Domain` objects; `Domain` owns nodes, elements, materials, steps, etc.
- Each object type has a parser, e.g. `Element/ElementParser.cpp`, `Material/MaterialParser.cpp`, `Section/SectionParser.cpp`, `Constraint/ConstraintParser.cpp`, `Load/LoadParser.cpp`, `Step/StepParser.cpp`, `Solver/SolverParser.cpp`. Each uses a function-local static `TokenRegistry` mapping lowercase tokens to factory functions; matching is case-insensitive.
- To add a model object: implement the class in its module, add the `.cpp` to that directory's `CMakeLists.txt` `target_sources`, then register the token in the appropriate parser. CMake does not glob sources, so a new file is invisible until listed; re-run CMake.
- `Include/` is vendored third-party code, `Libs/` holds prebuilt platform libraries, and `Developer/` contains external element/material/section templates built as a shared `ModuleBundle` when `SP_BUILD_DLL_EXAMPLE=ON` (loaded at runtime with the `import` command).
- Include project headers with angle brackets rooted at the repo, e.g. `#include <Element/Element.h>`.

## Style and checks

- Follow `CONTRIBUTING.md` for naming and review rules; `.clang-format` and `.clang-tidy` are the executable sources of truth.
- Format only changed files (`clang-format -i path/...`). CI's `guard` job runs `Script/Format.sh` across the tree and fails on any diff, using clang-format 23; running the full script locally reformats unrelated files.
- Project-specific style that differs from defaults: 4-space indent, no tabs, no column limit, `if(...)` with no space, pointers left (`int* p`); include guards (`#ifndef` / `#define` / `#endif`), never `#pragma once`; no `using namespace` in headers; use `suanpan_info` / `suanpan_debug` / `suanpan_warning` / `suanpan_error` / `suanpan_fatal` instead of `std::cout` or `printf` in library code.
- New files keep the GPL-3.0 copyright header used throughout the tree.
- Branch flow: develop on `dev`; pull requests target `dev`, not `master` (releases only).
