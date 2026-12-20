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

import json
import os
import posixpath
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import time
import zipfile
from pathlib import Path
from urllib.request import Request, urlopen

URL = "https://github.com/TLCFEM/suanPan/releases"
VERSION_PATTERN = re.compile(r"suanPan-v(\d+)\.(\d+)(?:\.(\d+))?")


def parse_tag_version(tag_name: str):
    match = VERSION_PATTERN.search(tag_name)
    if not match:
        raise ValueError(f"cannot parse version from tag {tag_name!r}")
    return (
        int(match.group(1)),
        int(match.group(2)),
        int(match.group(3)) if match.group(3) else 0,
    )


def parse_current_version(args):
    if not args:
        return (0, 0, 0), False
    if len(args) == 1:
        packed = int(args[0])
        return (packed // 100, (packed // 10) % 10, packed % 10), True
    if len(args) in (2, 3):
        major = int(args[0])
        minor = int(args[1])
        patch = int(args[2]) if len(args) == 3 else 0
        return (major, minor, patch), True
    raise ValueError("invalid version arguments")


def fetch_latest_release():
    request = Request(
        "https://api.github.com/repos/TLCFEM/suanPan/releases/latest",
        headers={"User-Agent": "suanPan-updater"},
    )
    with urlopen(request, timeout=10) as response:
        data = json.load(response)
    if not data.get("tag_name"):
        raise ValueError("latest release has no tag name")
    return data


def ask_yes(prompt: str) -> bool:
    try:
        result = input(prompt).strip()
    except EOFError:
        return False
    return len(result) > 0 and result[0] in ("y", "Y")


def is_supported_archive(name: str) -> bool:
    return name.lower().endswith((".zip", ".tar.gz", ".tgz"))


def is_archive(name: str) -> bool:
    return name.lower().endswith((".zip", ".tar.gz", ".tgz", ".7z"))


def download_file(url: str, file_name: str) -> Path:
    destination = Path(file_name).resolve()
    request = Request(url, headers={"User-Agent": "suanPan-updater"})
    try:
        with urlopen(request, timeout=300) as source, open(destination, "wb") as output:
            shutil.copyfileobj(source, output)
    except Exception:
        destination.unlink(missing_ok=True)
        raise
    return destination


def install_root() -> Path:
    script = Path(__file__).resolve()
    binary = "suanPan.exe" if sys.platform.startswith("win") else "suanPan"
    bin_dir = script.parent
    for directory in (script.parent, Path.cwd(), Path.cwd() / "bin"):
        if (directory / binary).is_file():
            bin_dir = directory
            break
    return bin_dir if sys.platform.startswith("win") else bin_dir.parent


def safe_path(destination: Path, name: str):
    name = name.replace("\\", "/")
    cleaned = posixpath.normpath(name)
    if cleaned in ("", "."):
        return None, None
    if (
        cleaned == ".."
        or cleaned.startswith(("/", "../"))
        or (len(cleaned) >= 2 and cleaned[1] == ":")
    ):
        raise ValueError(f"unsafe path {name!r} in archive")
    target = Path(os.path.abspath(destination / Path(*cleaned.split("/"))))
    try:
        target.relative_to(Path(os.path.abspath(destination)))
    except ValueError as exc:
        raise ValueError(f"unsafe path {name!r} in archive") from exc
    return target, cleaned


def validate_symlink(relative: str, link: str):
    link = link.replace("\\", "/")
    if (
        link.startswith(("/", "\\"))
        or os.path.isabs(link)
        or (len(link) >= 2 and link[1] == ":")
    ):
        raise ValueError(f"unsafe symlink {relative!r} -> {link!r}")
    resolved = posixpath.normpath(posixpath.join(posixpath.dirname(relative), link))
    if resolved == ".." or resolved.startswith(("../", "/")):
        raise ValueError(f"unsafe symlink {relative!r} -> {link!r}")


def extract_tar_gz(archive_path: str, destination: Path):
    with tarfile.open(archive_path, "r:gz") as archive:
        for member in archive.getmembers():
            target, relative = safe_path(destination, member.name)
            if target is None:
                continue
            if member.isdir():
                target.mkdir(parents=True, exist_ok=True)
            elif member.isfile() or member.isreg():
                target.parent.mkdir(parents=True, exist_ok=True)
                source = archive.extractfile(member)
                if source is None:
                    continue
                with source, open(target, "wb") as output:
                    shutil.copyfileobj(source, output)
                os.chmod(target, member.mode & 0o777 or 0o644)
            elif member.issym():
                validate_symlink(relative, member.linkname)
                target.parent.mkdir(parents=True, exist_ok=True)
                target.unlink(missing_ok=True)
                os.symlink(member.linkname, target)


def extract_zip(archive_path: str, destination: Path):
    with zipfile.ZipFile(archive_path) as archive:
        for info in archive.infolist():
            target, _ = safe_path(destination, info.filename)
            if target is None:
                continue
            if info.is_dir() or info.filename.endswith("/"):
                target.mkdir(parents=True, exist_ok=True)
                continue
            target.parent.mkdir(parents=True, exist_ok=True)
            with archive.open(info) as source, open(target, "wb") as output:
                shutil.copyfileobj(source, output)
            os.chmod(target, (info.external_attr >> 16) & 0o777 or 0o644)


def extract_archive(archive_path: str, destination: Path):
    if archive_path.lower().endswith(".zip"):
        extract_zip(archive_path, destination)
    elif archive_path.lower().endswith((".tar.gz", ".tgz")):
        extract_tar_gz(archive_path, destination)
    else:
        raise ValueError("unsupported archive format")


def apply_staged(stage_dir: Path, destination: Path):
    failures = []

    def process_directory(source_root: Path, relative_root: Path):
        try:
            entries = list(os.scandir(source_root))
        except OSError as exc:
            failures.append(str(exc))
            return
        for entry in entries:
            relative = relative_root / entry.name
            target = destination / relative
            try:
                if entry.is_dir(follow_symlinks=False):
                    target.mkdir(parents=True, exist_ok=True)
                    process_directory(Path(entry.path), relative)
                else:
                    target.parent.mkdir(parents=True, exist_ok=True)
                    os.replace(entry.path, target)
            except OSError as exc:
                failures.append(f"{relative}: {exc}")

    process_directory(stage_dir, Path())
    if not failures:
        shutil.rmtree(stage_dir, ignore_errors=True)
        return None
    return f"could not replace files: {'; '.join(failures)}"


def apply_with_retry(stage_dir: str, destination: str):
    last_error = None
    for _ in range(300):
        last_error = apply_staged(Path(stage_dir), Path(destination))
        if last_error is None:
            return
        time.sleep(0.1)
    raise RuntimeError(last_error)


def spawn_apply_helper(stage_dir: Path, destination: Path):
    script = Path(__file__).resolve()
    fd, temporary_path = tempfile.mkstemp(prefix="suanpan-updater-", suffix=".py")
    os.close(fd)
    try:
        shutil.copyfile(script, temporary_path)
        options = {
            "stdin": subprocess.DEVNULL,
            "stdout": subprocess.DEVNULL,
            "stderr": subprocess.DEVNULL,
            "close_fds": True,
        }
        command = [
            sys.executable,
            temporary_path,
            "--apply",
            str(stage_dir),
            str(destination),
        ]
        if sys.platform.startswith("win"):
            options["creationflags"] = 0x00000008 | 0x00000200
        else:
            options["start_new_session"] = True
        subprocess.Popen(command, **options)
    except Exception:
        Path(temporary_path).unlink(missing_ok=True)
        raise


def self_update(archive_path: str, destination: Path) -> bool:
    stage_dir = Path(tempfile.mkdtemp(prefix=".suanpan-update-", dir=destination))
    try:
        extract_archive(archive_path, stage_dir)
    except Exception:
        shutil.rmtree(stage_dir, ignore_errors=True)
        raise

    if sys.platform.startswith("win"):
        spawn_apply_helper(stage_dir, destination)
        print("The update will complete after suanPan exits.")
        return True

    error = apply_staged(stage_dir, destination)
    if error:
        shutil.rmtree(stage_dir, ignore_errors=True)
        raise RuntimeError(error)
    print("Self-update completed.")
    return False


def check_version(args):
    current, from_main = parse_current_version(args)
    release = fetch_latest_release()
    tag_name = release["tag_name"]
    latest = parse_tag_version(tag_name)
    if from_main and latest <= current:
        return False

    if not ask_yes(
        f"Found new version {tag_name}, you can download it using this updater, or using package managers.\n"
        "Do you want to download now? [y/N] "
    ):
        return False

    assets = [asset["name"] for asset in release.get("assets", [])]
    if sys.platform.startswith("win32"):
        token = "win"
    elif sys.platform.startswith("linux"):
        token = "linux"
    elif sys.platform.startswith("darwin"):
        token = "macos"
    else:
        return False

    packages = sorted(asset for asset in assets if token in asset and is_archive(asset))
    if not packages:
        print("No suitable packages found for this platform.")
        return False

    print("\nDownload the new version:")
    for index, item in enumerate(packages):
        print(f"    [{index}] {item}")

    try:
        selection = input(
            "\nPlease select the version you want to download (leave empty to exit): "
        ).strip()
    except EOFError:
        return False
    if not selection.isdigit() or int(selection) >= len(packages):
        return False

    file_name = packages[int(selection)]
    print("Downloading files...")
    try:
        archive_path = download_file(
            f"{URL}/download/{tag_name}/{file_name}", file_name
        )
    except Exception as exc:  # noqa: BLE001
        print(f"Download failed: {exc}")
        return False
    print(f"Downloaded {archive_path}.")

    if not is_supported_archive(str(archive_path)):
        print(
            "Automatic self-update is not supported for this archive format.\n"
            "You can manually extract the archive to overwrite the existing folder."
        )
        return False

    destination = install_root()
    print(f"The archive will be extracted into {destination}.")
    if not ask_yes("Do you want to self-update now? [y/N] "):
        print("You can manually extract the archive to overwrite the existing folder.")
        return False

    try:
        return self_update(str(archive_path), destination)
    except Exception as exc:  # noqa: BLE001
        print(f"Self-update failed: {exc}")
        return False


def main():
    if len(sys.argv) >= 4 and sys.argv[1] == "--apply":
        try:
            apply_with_retry(sys.argv[2], sys.argv[3])
        except Exception as exc:  # noqa: BLE001
            print(f"Error: {exc}", file=sys.stderr)
            sys.exit(1)
        return

    try:
        if check_version(sys.argv[1:]):
            sys.exit(1)
    except Exception as exc:  # noqa: BLE001
        print(f"Error: {exc}", file=sys.stderr)


if __name__ == "__main__":
    main()
