#!/bin/sh
# Open a real backend window, drive it with a script and capture PNGs.
#
# usage: window.sh <path to A binary>
#
# For the SDL backend. `meson test` runs it with SDL's "dummy" video
# driver, so the window and event code runs without any display.
set -e
A=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
tests=$(cd "$(dirname "$0")" && pwd)
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
cd "$out"
cp "$tests/si.xyz" "$tests/smoke.script" .
# stop a viewer that fails to exit rather than hang (124 = timed out)
run() { if command -v timeout > /dev/null; then timeout 60 "$@"; else "$@"; fi; }
run "$A" -f=smoke.script si.xyz:1 < /dev/null > window.log 2>&1 || { status=$?; tail -n 20 window.log; echo "viewer exited with status $status"; exit 1; }
if grep -q 'cannot open a window' window.log; then
    cat window.log
    exit 1
fi
grep -q 'got 64 atoms' window.log
test -s frame1.png
test -s frame0_force.png
echo "window test passed"
