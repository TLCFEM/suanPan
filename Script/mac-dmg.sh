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
# mac-dmg.sh - Build, verify and checksum a distributable suanPan DMG
#
# Wraps an installed tree (bin/lib/share) into suanPan.app, adds a Finder
# layout with an Applications shortcut, converts the image to compressed UDZO,
# then verifies it, smoke-tests the binary from inside the mounted image and
# writes a sha256 checksum next to the DMG.
#
# Usage: ./mac-dmg.sh [dist_dir] [output_dmg]
#   dist_dir:   install prefix produced by cmake --install (default: build/dist)
#   output_dmg: output image path (default: build/suanPan.dmg)
#
# Example: ./mac-dmg.sh build/dist build/suanPan-macos.dmg
#
# Must run on macOS (uses hdiutil, codesign, osascript and shasum).
# -----------------------------------------------------------------------------

set -euo pipefail

DIST_DIR="${1:-build/dist}"
OUTPUT_DMG="${2:-build/suanPan.dmg}"

APP_NAME="suanPan"
VOLUME_NAME="suanPan"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

for TOOL in codesign file hdiutil osascript plutil shasum; do
  if ! command -v "$TOOL" >/dev/null 2>&1; then
    echo "Error: required tool '$TOOL' is not available." >&2
    exit 1
  fi
done

if [[ ! -x "$DIST_DIR/bin/suanPan" ]]; then
  echo "Error: '$DIST_DIR/bin/suanPan' does not exist or is not executable." >&2
  exit 1
fi

if [[ ! -d "$DIST_DIR/lib" ]]; then
  echo "Error: '$DIST_DIR/lib' does not exist; run cmake --install first." >&2
  exit 1
fi

version_part() {
  sed -n "s/^inline constexpr auto SUANPAN_$1 = \([0-9]*\);/\1/p" "$SCRIPT_DIR/../Toolbox/command.h"
}
VERSION="$(version_part MAJOR).$(version_part MINOR).$(version_part PATCH)"
if [[ -z "$VERSION" || "$VERSION" == ".." ]]; then
  VERSION="0.0.0"
fi

OUTPUT_DIR="$(dirname "$OUTPUT_DMG")"
mkdir -p "$OUTPUT_DIR"
OUTPUT_DMG="$(cd "$OUTPUT_DIR" && pwd)/$(basename "$OUTPUT_DMG")"
OUTPUT_DMG="${OUTPUT_DMG%.dmg}.dmg"

WORK_DIR="$(mktemp -d "${RUNNER_TEMP:-${TMPDIR:-/tmp}}/suanPan-dmg.XXXXXX")"
STAGING_DIR="$WORK_DIR/staging"
APP_DIR="$STAGING_DIR/$APP_NAME.app"
RW_DMG="$WORK_DIR/$APP_NAME-rw.dmg"
MOUNT_POINT=""
MARKER="$WORK_DIR/start-marker"
MOUNTED=0
touch "$MARKER"

cleanup() {
  if [[ "$MOUNTED" == 1 ]]; then
    hdiutil detach -force -quiet "$MOUNT_POINT" >/dev/null 2>&1 || true
  fi
  rm -rf "$WORK_DIR"
}
trap cleanup EXIT

smoke_test() {
  local binary="$1"
  echo "Smoke testing $binary ..."
  if "$binary" -v; then
    return 0
  fi

  echo "Error: '$binary' failed to run." >&2
  echo "== otool -L ==" >&2
  otool -L "$binary" >&2 || true
  echo "== codesign ==" >&2
  codesign --verify --verbose=4 "$APP_DIR" >&2 || true
  echo "== dyld libraries ==" >&2
  DYLD_PRINT_LIBRARIES=1 "$binary" -v >&2 || true

  if command -v lldb >/dev/null 2>&1; then
    echo "== lldb backtrace ==" >&2
    lldb --batch -o run -o 'bt all' -- "$binary" -v >&2 2>&1 || true
  fi

  echo "== crash reports ==" >&2
  sleep 5
  local report
  for report in "$HOME"/Library/Logs/DiagnosticReports/suanPan*; do
    [[ -f "$report" && "$report" -nt "$MARKER" ]] || continue
    echo "== $report ==" >&2
    cat "$report" >&2 || true
  done
  return 1
}

echo "Checking the installed binary before packaging ..."
if "$DIST_DIR/suanPan.sh" -v; then
  echo "The installed binary exited cleanly."
else
  echo "Warning: the installed binary did not exit cleanly (exit code $?)." >&2
fi

echo "Building $APP_NAME.app from $DIST_DIR ..."

mkdir -p "$APP_DIR/Contents/MacOS" "$APP_DIR/Contents/lib" "$APP_DIR/Contents/Resources"
cp -R "$DIST_DIR/bin/." "$APP_DIR/Contents/MacOS/"
cp -R "$DIST_DIR/lib/." "$APP_DIR/Contents/lib/"
# TBB's allocator self-pins with a bare dlopen("libtbbmalloc.2.dylib"), which
# only resolves with DYLD_LIBRARY_PATH set (suanPan.sh does). Without the pin it
# is unloaded at exit while TBB still calls into it, so the app bundle omits it
# and TBB uses the standard allocator. The dist artifact keeps it.
rm -f "$APP_DIR/Contents/lib/libtbbmalloc"*
if [[ -d "$DIST_DIR/share" ]]; then
  cp -R "$DIST_DIR/share" "$APP_DIR/Contents/Resources/share"
fi

cat > "$APP_DIR/Contents/Info.plist" <<PLIST
<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN" "http://www.apple.com/DTDs/PropertyList-1.0.dtd">
<plist version="1.0">
<dict>
    <key>CFBundleDevelopmentRegion</key>
    <string>en</string>
    <key>CFBundleDisplayName</key>
    <string>${APP_NAME}</string>
    <key>CFBundleExecutable</key>
    <string>${APP_NAME}</string>
    <key>CFBundleIdentifier</key>
    <string>com.tlcfem.suanpan</string>
    <key>CFBundleInfoDictionaryVersion</key>
    <string>6.0</string>
    <key>CFBundleName</key>
    <string>${APP_NAME}</string>
    <key>CFBundlePackageType</key>
    <string>APPL</string>
    <key>CFBundleShortVersionString</key>
    <string>${VERSION}</string>
    <key>CFBundleVersion</key>
    <string>${VERSION}</string>
    <key>LSApplicationCategoryType</key>
    <string>public.app-category.developer-tools</string>
    <key>NSHighResolutionCapable</key>
    <true/>
</dict>
</plist>
PLIST
plutil -lint "$APP_DIR/Contents/Info.plist"

# install_name_tool invalidated the signatures and arm64 refuses to run those.
echo "Signing bundle (ad-hoc) ..."
while IFS= read -r -d '' TARGET; do
  if file "$TARGET" | grep -q 'Mach-O'; then
    codesign --force --sign - "$TARGET"
  fi
done < <(find "$APP_DIR/Contents" -type f -print0)
codesign --force --sign - "$APP_DIR"
codesign --verify --verbose=2 "$APP_DIR"

smoke_test "$APP_DIR/Contents/MacOS/$APP_NAME"

echo "Creating disk image ..."

ln -s /Applications "$STAGING_DIR/Applications"

hdiutil create -volname "$VOLUME_NAME" -srcfolder "$STAGING_DIR" -ov -format UDRW -quiet "$RW_DMG"
ATTACH_OUTPUT="$(hdiutil attach "$RW_DMG" -noautoopen)"
MOUNT_POINT="$(printf '%s\n' "$ATTACH_OUTPUT" | awk -F '\t' '/\/Volumes\// { print $NF; exit }')"
MOUNTED=1
if [[ -z "$MOUNT_POINT" || ! -d "$MOUNT_POINT" ]]; then
  echo "Error: failed to mount $RW_DMG." >&2
  exit 1
fi
MOUNTED_NAME="$(basename "$MOUNT_POINT")"

echo "Applying Finder layout ..."
if ! osascript <<APPLESCRIPT
with timeout of 60 seconds
    tell application "Finder"
        tell disk "$MOUNTED_NAME"
            open
            set current view of container window to icon view
            set toolbar visible of container window to false
            set statusbar visible of container window to false
            set the bounds of container window to {400, 100, 900, 420}
            set viewOptions to the icon view options of container window
            set arrangement of viewOptions to not arranged
            set icon size of viewOptions to 128
            set position of item "$APP_NAME.app" of container window to {130, 180}
            set position of item "Applications" of container window to {370, 180}
            close
            open
            update without registering applications
            delay 1
        end tell
    end tell
end timeout
APPLESCRIPT
then
  echo "Warning: could not apply the Finder layout; keeping the default layout." >&2
fi

sync
for attempt in 1 2 3 4 5; do
  if hdiutil detach -quiet "$MOUNT_POINT" 2>/dev/null; then
    MOUNTED=0
    break
  fi
  sleep 1
done
if [[ "$MOUNTED" == 1 ]]; then
  hdiutil detach -force -quiet "$MOUNT_POINT"
  MOUNTED=0
fi

echo "Converting to compressed UDZO ..."
hdiutil convert "$RW_DMG" -format UDZO -imagekey zlib-level=9 -ov -quiet -o "${OUTPUT_DMG%.dmg}"

echo "Verifying $OUTPUT_DMG ..."
hdiutil verify -quiet "$OUTPUT_DMG"

MOUNT_POINT="$WORK_DIR/mnt-verify"
mkdir -p "$MOUNT_POINT"
hdiutil attach "$OUTPUT_DMG" -mountpoint "$MOUNT_POINT" -nobrowse -noautoopen -quiet
MOUNTED=1

if [[ ! -x "$MOUNT_POINT/$APP_NAME.app/Contents/MacOS/$APP_NAME" ]]; then
  echo "Error: '$APP_NAME.app/Contents/MacOS/$APP_NAME' is missing from the mounted image." >&2
  exit 1
fi

smoke_test "$MOUNT_POINT/$APP_NAME.app/Contents/MacOS/$APP_NAME"

hdiutil detach -quiet "$MOUNT_POINT"
MOUNTED=0

echo "Writing checksum ..."
(cd "$(dirname "$OUTPUT_DMG")" && shasum -a 256 "$(basename "$OUTPUT_DMG")") > "$OUTPUT_DMG.sha256"

echo "Created $OUTPUT_DMG"
