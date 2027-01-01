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

# Workflow conventions

- Workflow display names use `<Category>: <Subject>`, for example `Build: Develop`, `Docker: Latest` and `Quality: Tidy`.
- Job IDs use imperative kebab-case `<verb>-<subject>[-<variant>]`, for example `compare-benchmarks`, `check-formatting` and `delete-packages`.
- Build jobs use `build-<platform>[-<toolchain>]-<channel>[-<variant>]`, for example `build-linux-dev`, `build-macos-stable`, `build-windows-msvc-dev` and `build-linux-dev-mpi`.
- Docker jobs use `build-<image>-image` and `publish-<image>-image`, for example `build-base-image`, `publish-base-image`, `build-suanpan-image` and `build-cuda-image`.
- Utility jobs use short imperative names such as `sync-mirrors`, `trigger-cookbook` and `scan-virustotal`; the shared repository gate keeps the reserved name `guard`.
- Job IDs are also the job display names, so they stay stable and descriptive because `needs` references them.
- Step names use short imperative phrases such as `Checkout repository`, `Configure and build` and `Upload artifacts`.
- Reusable workflows live in this folder and are called with `uses: ./.github/workflows/<name>.yml`.
- Reusable actions live in `.github/actions` and are called with `uses: ./.github/actions/<name>`.
- Actions are pinned to the latest maintained major tag so Dependabot can update them automatically. Use a `major.minor` tag when the action does not publish a major tag, and fall back to a full version only when no coarser tag exists.
- Workflow YAML is formatted with the [CodeShack YAML Formatter](https://codeshack.io/yaml-formatter/) using two-space indentation and sorted keys. New or edited workflows should keep that style.
- macOS build jobs are controlled by the workflow-level `BUILD_MACOS` environment variable. It defaults to `OFF`; set it to `ON` to build on macOS. Manual `Build: Daily` runs can override this with the `build_macos` dispatch input.
