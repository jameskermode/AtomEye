#!/bin/sh
# Build the WebAssembly viewer and the notebook widget's JavaScript bundle.
#
#   wasm/build.sh [build directory]        (default: build-wasm)
#
# Needs the Emscripten SDK (emcc on the PATH), Meson, Ninja, Python with
# pyleri (for the Extended XYZ grammar) and Node.js with npx (for esbuild).
# Results:
#   <build directory>/atomeye-core.mjs     the viewer, WebAssembly embedded
#   wasm/python/atomeye_widget/static/widget.js   everything, for anywidget
set -e
here=$(cd "$(dirname "$0")" && pwd)
src=$(dirname "$here")
build=${1:-$src/build-wasm}

if [ ! -f "$build/build.ninja" ]; then
    meson setup "$build" "$src" --cross-file "$here/emscripten.cross" \
        -Dwindow_system=wasm -Dline_editor=none \
        -Dlapack=disabled -Dgsl=disabled -Dextxyz=enabled \
        --force-fallback-for=pcre2
fi
meson compile -C "$build"

# one self-contained ES module: widget.js + atomeye.js + the core
stage=$build/widget-bundle
rm -rf "$stage"
mkdir -p "$stage" "$here/python/atomeye_widget/static"
cp "$here/widget.js" "$here/atomeye.js" "$build/atomeye-core.mjs" "$stage/"
npx --yes esbuild@0.25 "$stage/widget.js" --bundle --format=esm \
    --platform=browser --target=es2020 --external:module \
    --external:node:* --external:fs --external:path --external:url \
    --charset=utf8 --log-level=warning \
    --outfile="$here/python/atomeye_widget/static/widget.js"
ls -l "$build/atomeye-core.mjs" "$here/python/atomeye_widget/static/widget.js"
