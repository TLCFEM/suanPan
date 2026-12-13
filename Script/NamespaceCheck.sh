#!/usr/bin/env bash
#  Copyright (C) 2017-2027 Theodore Chang
#
#  This program is free software: you can redistribute it and/or modify
#  it under the terms of the GNU General Public License as published by
#  the Free Software Foundation, either version 3 of the License, or
#  (at your option) any later version.
#
#  This program is distributed in the hope that it will be useful,
#  but WITHOUT ANY WARRANTY; without even the implied warranty of
#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#  GNU General Public License for more details.
#
#  You should have received a copy of the GNU General Public License
#  along with this program.  If not, see <https://www.gnu.org/licenses/>.

# -----------------------------------------------------------------------------
# NamespaceCheck.sh - Guard the namespace layout of first-party code
#
# First-party code must use the `suanpan` namespace for utilities. Model classes
# (elements, materials, sections, solvers, steps, ...) are intentionally global.
#
# Fails on:
#   1. a first-party namespace definition outside `suanpan`;
#   2. namespace nesting deeper than three levels;
#   3. `using namespace` in a first-party header.
#
# Usage: ./Script/NamespaceCheck.sh
# -----------------------------------------------------------------------------

ROOT_DIR=$(dirname "$(dirname "$(realpath "$0")")")

cd "$ROOT_DIR" || exit 1

python3 - <<'PY'
import pathlib
import re
import sys

ROOT = pathlib.Path(".")
SKIP_DIRS = {".git", "Include", "Libs", "build", "cmake-build", "dist", "Developer"}
SUFFIXES = {".h", ".hpp", ".cpp"}
ALLOWED_USING = re.compile(r"^using\s+namespace\s+arma\s*;")
NAMESPACE = re.compile(r"^namespace\s+([A-Za-z_][A-Za-z0-9_:]*)")


def strip_code(text):
    """Remove comments and string/character literals, keep newlines."""
    out = []
    i, n = 0, len(text)
    state = "code"
    while i < n:
        c = text[i]
        if state == "code":
            if c == "/" and i + 1 < n and text[i + 1] == "/":
                state = "line"
                i += 2
                continue
            if c == "/" and i + 1 < n and text[i + 1] == "*":
                state = "block"
                i += 2
                continue
            if c == '"':
                state = "string"
                out.append(" ")
                i += 1
                continue
            if c == "'":
                state = "char"
                out.append(" ")
                i += 1
                continue
            out.append(c)
            i += 1
        elif state == "line":
            if c == "\n":
                out.append(c)
                state = "code"
            i += 1
        elif state == "block":
            if c == "*" and i + 1 < n and text[i + 1] == "/":
                state = "code"
                i += 2
                continue
            if c == "\n":
                out.append(c)
            i += 1
        elif state in {"string", "char"}:
            quote = '"' if state == "string" else "'"
            if c == "\\":
                i += 2
                continue
            if c == quote:
                state = "code"
            if c == "\n":
                out.append(c)
            i += 1
    return "".join(out)


def check_file(path):
    problems = []
    text = strip_code(path.read_text(encoding="utf-8", errors="ignore"))
    stack = []  # (namespace full name or None, brace depth when opened)
    depth = 0
    for lineno, line in enumerate(text.splitlines(), start=1):
        match = NAMESPACE.match(line.strip())
        if match and "=" not in line.split("{")[0]:
            short = match.group(1)
            parent = next((name for name, _ in reversed(stack) if name is not None), "")
            full = f"{parent}::{short}" if parent else short
            if full != "suanpan" and not full.startswith("suanpan::"):
                problems.append(f"{path}:{lineno}: namespace '{full}' is outside 'suanpan'")
            elif len(full.split("::")) > 3:
                problems.append(f"{path}:{lineno}: namespace '{full}' is nested deeper than three levels")
            stack.append((full, depth))
        if path.suffix in {".h", ".hpp"} and ALLOWED_USING.match(line.strip()) is None and re.match(r"^using\s+namespace\s+", line.strip()):
            problems.append(f"{path}:{lineno}: 'using namespace' is not allowed in headers")
        depth += line.count("{") - line.count("}")
        while stack and depth <= stack[-1][1]:
            stack.pop()
    return problems


problems = []
for path in sorted(ROOT.rglob("*")):
    if not path.is_file() or path.suffix not in SUFFIXES:
        continue
    if any(part in SKIP_DIRS for part in path.parts):
        continue
    if path.name == "revision.h":
        continue
    problems.extend(check_file(path))

for problem in problems:
    print(problem, file=sys.stderr)

sys.exit(1 if problems else 0)
PY
