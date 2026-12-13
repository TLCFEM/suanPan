#!/usr/bin/env python3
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

"""
compare.py - Compare files across commits, ignoring timestamps and noise.

Compares two commits (or directories) and outputs unified diffs for changed files.
Excludes known non-deterministic files and timestamps from comparison.

Usage: python3 compare.py <commit1> <commit2>
       python3 compare.py <tarball1> <tarball2>
       python3 compare.py <dir1> <dir2>
"""

import sys
import tarfile
from difflib import unified_diff
from pathlib import Path
from tempfile import TemporaryDirectory

skip_files: tuple = (
    "DKTS3.supan",
    "Example.supan",
    "FEAST.BAND.supan",
    "FEAST.FULL.supan",
    "FEAST.SPARSE.supan",
    "MPC.supan",
    "MultilinearElastic1D.supan",
)


def skip(line: str):
    if "Time Wasted" in line:
        return True
    if " / __| | | | |_) / _` | '_ \\" in line:
        return True
    return "by tlc @" in line


def readlines(file_path: Path):
    with file_path.open("r") as file:
        return [x for x in file if not skip(x)]


def compare_folders(current: Path, parent: Path):
    error_flag: bool = False

    for current_path in current.rglob("*"):
        if not current_path.is_file():
            continue

        if current_path.name in skip_files:
            continue

        relative_path = current_path.relative_to(current)
        parent_path = parent / relative_path

        if not parent_path.exists():
            print(f"{parent_path} does not exist in the previous commit.")
            continue

        try:
            lines = list(
                unified_diff(
                    readlines(current_path),
                    readlines(parent_path),
                    fromfile=current_path.as_posix(),
                    tofile=parent_path.as_posix(),
                )
            )

            if not lines:
                continue

            error_flag = True

            print(f"\n{'=' * 80}\nComparing: {relative_path}...\n{'=' * 80}")

            for line in lines:
                print(line.rstrip())

        except Exception as e:  # noqa
            print(f"Error reading files: {e}.")

    return error_flag


def compare_commits(current: Path, parent: Path):
    print(f"Comparing {current} and {parent}...")

    if current.is_dir() and parent.is_dir():
        return compare_folders(current, parent)

    if not current.is_file() or not parent.is_file():
        return True

    with TemporaryDirectory() as current_tmp, TemporaryDirectory() as parent_tmp:
        with tarfile.open(current, "r:gz") as tar:
            tar.extractall(current_dir := Path(current_tmp))
        with tarfile.open(parent, "r:gz") as tar:
            tar.extractall(parent_dir := Path(parent_tmp))

        return compare_folders(current_dir, parent_dir)


if __name__ == "__main__":
    if len(sys.argv) > 2 and compare_commits(Path(sys.argv[1]), Path(sys.argv[2])):
        sys.exit(1)
