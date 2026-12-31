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

suanPan is a C++20 finite element analysis framework. The core library, the command-line shell and the Catch2 tests all compile into one executable called `suanPan`; there are no per-module libraries and no CTest integration.

## Build

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=build/dist
cmake --build build --target install --parallel
```

- Use `--target suanPan` instead of `install` for a quicker binary at `build/suanPan` (or `build/<Config>/` with multi-config generators).
- A Fortran compiler is required (ARPACK/FEAST). MSVC is the exception: it links a prebuilt `fext`.
- Dependencies are vendored: headers in `Include/`, prebuilt libraries in `Libs/<platform>`. `Include/ezp` and `Include/GSPIKE` are submodules needed only for MPI and CUDA builds respectively.
- Defaults: bundled OpenBLAS, HDF5 on, no TBB, AVX2 on x86. Common switches: `SP_BUILD_PARALLEL` (TBB), `SP_ENABLE_VTK`, `SP_ENABLE_MKL` (required for `SP_ENABLE_MPI`), `SP_ENABLE_CUDA`/`SP_ENABLE_MAGMA`, `SP_ENABLE_AOCL`. On CPUs without AVX2, configure with `-DSP_ENABLE_AVX2=OFF`.
- `build/`, `build-*`, `cmake-build*` and `dist` are git-ignored; CMake options are cached in `CMakeCache.txt`, so check it before reusing a build directory.
- `Script/CompileAll.sh` rebuilds every `cmake-build*` directory and every subdirectory of `build/`; it is not a quick check.
- Configure-time writes can dirty the tree: `Toolbox/revision.h` is generated from git HEAD and marked assume-unchanged, and MKL older than 2026 or `SP_ENABLE_ARMA_SMALL_MEMORY` patches vendored code. Do not treat those changes as hand edits.
- `.devcontainer/devcontainer.json` points at the `tlcfem/suanpan-env` image (MKL/VTK/CUDA) if a prepared environment is useful.

## Tests

- Tests are Catch2, live in `UnitTest/`, and are linked into the executable. `UnitTest/CMakeLists.txt` globs `Test*.cpp`, so add `Test<Subject>.cpp` and re-run CMake.
- Run the suite: `./build/dist/bin/suanPan -ct`. `-ct`/`--catch2test` is handled before CLI parsing and everything after it goes to Catch2, e.g. `-ct "[Utility.Binomial]"`, `-ct "Exact test name"` or `-ct --list-tests`.
- Hidden Catch2 cases tagged `[.benchmark]` are skipped unless explicitly requested.
- There is no `ctest` target; `cmake --build build --target test` does not run these tests.
- `-t`/`--test` only calls the empty `test_mode()` in `UnitTest/TestMode.cpp`; it verifies nothing.
- `Script/Coverage.sh <build_folder>` is the end-to-end check: every `Example/**/*.supan` except `Misc` and the `Other/Example.supan` benchmark, CLI smoke commands, then Catch2. The build folder must contain the `suanPan` binary and sit next to `Example/`. CI runs it with `--concurrent-tests`; the ordinary CI smoke test is just `suanPan -v`.

## Code map

- Entry point: `suanPan.cpp` calls `suanpan::cli::argument_parser()` in `Toolbox/argument.cpp`. Interactive and file-driven commands are dispatched by `process_command()` in `Toolbox/command.cpp`.
- `Step/Bead.h` is the top-level model container (one or more domains); `Domain` holds nodes, elements, materials, constraints, steps and the rest of the model.
- Main modules: `Element/`, `Material/`, `Section/`, `Constraint/`, `Load/`, `Step/`, `Solver/`, `Converger/`, `Recorder/`, `Database/`, `Domain/`, `Toolbox/`.
- `Include/` is vendored third-party code (as are `Toolbox/arpack-src`, `feast-src`, `superlu-src`, ...), `Libs/` holds prebuilt platform binaries, and `Example/` is the best reference for input syntax.
- `Developer/` contains templates for external elements/materials/sections/modifiers. With `-DSP_BUILD_DLL_EXAMPLE=ON` they build as a shared `ModuleBundle`, loaded at runtime with the `import` command.
- `Checker/` is a Go version-check helper (`updater.go`) built by CI, not by CMake.

## Model files

- Inputs are plain-text command files (`.supan`, legacy `.sp`). `-f` tries the exact path, then `.supan`/`.sp`, then the lowercase and uppercase variants: `./build/suanPan -nc -f Example/Element/B21`.
- After `-f` finishes the binary enters the interactive shell unless the file ends with `exit` (the examples do).
- Adding a model object: implement the class in its module, list the `.cpp` in that module's `CMakeLists.txt` `target_sources` (module CMake files list sources explicitly, no globbing), then register the token in the matching parser (`Element/ElementParser.cpp`, `Material/MaterialParser.cpp`, `Section/SectionParser.cpp`, `Constraint/ConstraintParser.cpp`, `Load/LoadParser.cpp`, `Step/StepParser.cpp`, `Solver/SolverParser.cpp`). Parsers use a function-local static `TokenRegistry` and match tokens case-insensitively.
- Include project headers with angle brackets rooted at the repo, e.g. `#include <Element/Element.h>`.

## Conventions and checks

- `CONTRIBUTING.md` has the full guide; `.clang-format` and `.clang-tidy` are authoritative.
- Format only touched files (`clang-format -i ...`). CI runs `Script/Format.sh` with clang-format 23 and fails on any diff; the script excludes `Include/`, `Toolbox/superlu*`, `cmake*` and build dirs but reformats all other first-party files.
- `Script/Tidy.sh --base <ref>` runs clang-tidy on changed files; CI treats warnings as errors.
- Style quirks: 4-space indent, no tabs, no column limit, `if(...)` with no space, pointers left (`int* p`); include guards, never `#pragma once`; no `using namespace` in headers; keep the GPL-3.0 header on new files.
- Library code logs with `suanpan_info`/`suanpan_debug`/`suanpan_warning`/`suanpan_error`/`suanpan_fatal`, not `std::cout`/`printf`.
- Namespace rule: utilities go in `namespace suanpan`; model classes (elements, materials, sections, solvers, steps) stay global. `Script/NamespaceCheck.sh` enforces this in CI.
- Development happens on `dev`; pull requests target `dev`. `master` is release-only.

## Versioning

- Version constants are `SUANPAN_MAJOR`/`MINOR`/`PATCH` in `Toolbox/command.h`, mirrored into `CMakeLists.txt`, packaging files and workflows. Use `Script/Version.sh <major> <minor> <patch>` instead of editing the copies by hand.
- `CHANGELOG.md` has one section per release; list only major, user-aware changes with PR links under the upcoming version, and rewrite, merge or remove entries freely while the release is unreleased. See the changelog rules in `CONTRIBUTING.md`.
