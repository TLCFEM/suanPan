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



import hashlib
import os
import shutil
import sys
from pathlib import Path


def pack(root_folder: str):
    dest = "tools"

    if os.path.exists(dest):
        shutil.rmtree(dest)

    os.mkdir(dest)

    with open(dest + "/VERIFICATION.txt", "w") as checksum:
        checksum.write(
            "VERIFICATION\n"
            "\tTo verify, please visit https://github.com/TLCFEM/suanPan/releases"
            " where the same archive is uploaded.\n"
            "\nDEPENDENCY\n"
        )

        for f in os.listdir(root_folder):
            if f.endswith(".dll"):
                full_path = os.path.join(root_folder, f)
                with open(full_path, "rb") as target:
                    checksum.write(
                        f"\t{f} : {hashlib.sha256(target.read()).hexdigest()}\n"
                    )
                shutil.copy(full_path, dest)

        checksum.write("\nEXECUTABLE\n")

        for f in ["suanPan.exe"]:
            full_path = os.path.join(root_folder, f)
            if os.path.exists(full_path):
                with open(full_path, "rb") as target:
                    checksum.write(
                        f"\t{f} : {hashlib.sha256(target.read()).hexdigest()}\n"
                    )
                shutil.copy(full_path, dest)

        checksum.write("\nTEXT\n")

        for f in [
            "AddAssociation.bat",
            "suanPan.sublime-completions",
            "suanPan.sublime-syntax",
            "LICENSE",
            "CHANGELOG.md",
            "README.md",
        ]:
            full_path = os.path.join(root_folder, f)
            if os.path.exists(full_path):
                checksum.write(f"\t{f}\n")
                shutil.copy(full_path, dest)

    Path("suanPan-win-mkl-vtk.sha256").write_text(
        hashlib.sha256(Path("suanPan-win-mkl-vtk.zip").read_bytes()).hexdigest()
    )

    shutil.copy("Enhancement/suanPan.nuspec", ".")

    os.system("choco pack")


if __name__ == "__main__":
    pack(sys.argv[1] if len(sys.argv) > 1 else "build/dist/bin")
