# Workflow conventions

- Workflow display names use `<Category>: <Subject>`, for example `Build: Develop`, `Docker: Latest` and `Quality: Tidy`.
- Build jobs use `<platform>-<channel>[-<toolchain>]`, for example `linux-dev`, `macos-stable` and `windows-msvc-dev`.
- Docker jobs use `<image>-build` and `<image>-publish`, for example `image-build` and `base-publish`.
- Utility jobs use short kebab-case names such as `benchmark-compare`, `delete-package` and `virustotal-scan`.
- Reusable workflows live in this folder and are called with `uses: ./.github/workflows/<name>.yml`.
- Actions are pinned to the latest maintained major tag so Dependabot can update them automatically. Use a `major.minor` tag when the action does not publish a major tag, and fall back to a full version only when no coarser tag exists.
- Workflow YAML is formatted with the [CodeShack YAML Formatter](https://codeshack.io/yaml-formatter/) using two-space indentation and sorted keys. New or edited workflows should keep that style.
