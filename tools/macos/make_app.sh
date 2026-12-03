#!/bin/sh
# Make AtomEye.app from a viewer built with -Dwindow_system=sdl3.
#
#   tools/macos/make_app.sh <path to A> <version> [output directory]
#
# The libraries the viewer uses that are not part of macOS are copied
# into the bundle (this needs dylibbundler: brew install dylibbundler),
# and the bundle is signed ad hoc. It is not notarised: the first time,
# open it with a right-click and "Open", or allow it in System Settings
# under Privacy & Security.
set -e
A=$1
version=${2:-0}
out=${3:-.}
here=$(cd "$(dirname "$0")" && pwd)
app="$out/AtomEye.app"
rm -rf "$app"
mkdir -p "$app/Contents/MacOS" "$app/Contents/Resources" "$app/Contents/Frameworks"
cp "$A" "$app/Contents/MacOS/A"
cp "$here/launcher.sh" "$app/Contents/MacOS/AtomEye"
chmod +x "$app/Contents/MacOS/A" "$app/Contents/MacOS/AtomEye"
sed "s/@VERSION@/$version/g" "$here/Info.plist" > "$app/Contents/Info.plist"
# the licence, and that of HDF5, which is inside the viewer
mkdir -p "$app/Contents/Resources/licenses"
cp "$here/../../LICENSE" "$app/Contents/Resources/licenses/AtomEye.txt"
cp "$here/../../LICENSES/HDF5.txt" "$app/Contents/Resources/licenses/"

# the icon, from the picture the web application uses
icon="$here/../../wasm/app/icon-512.png"
set_dir=$(mktemp -d)/AtomEye.iconset
mkdir -p "$set_dir"
for size in 16 32 128 256; do
    sips -z $size $size "$icon" --out "$set_dir/icon_${size}x${size}.png" > /dev/null
    sips -z $((2*size)) $((2*size)) "$icon" --out "$set_dir/icon_${size}x${size}@2x.png" > /dev/null
done
iconutil -c icns "$set_dir" -o "$app/Contents/Resources/AtomEye.icns"

dylibbundler -od -b -x "$app/Contents/MacOS/A" \
    -d "$app/Contents/Frameworks" -p @executable_path/../Frameworks/ > /dev/null
# (dylibbundler can add the same search path twice, which dyld refuses)
for f in "$app/Contents/MacOS/A" "$app"/Contents/Frameworks/*.dylib; do
    while [ "$(otool -l "$f" | grep -c 'path @executable_path/../Frameworks/ ')" -gt 1 ]; do
        install_name_tool -delete_rpath @executable_path/../Frameworks/ "$f" 2> /dev/null
    done
done
codesign --force --deep --sign - "$app"
echo "$app"
