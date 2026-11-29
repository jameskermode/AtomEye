#!/bin/sh
# Headless smoke test: load an Extended XYZ trajectory, step frames and
# write PNGs.
#
# usage: smoke.sh <path to A binary> [extxyz|no-extxyz]
#
# Needs an X display, e.g. `xvfb-run -a meson test -C build`; exits with
# status 77 (skipped) if there isn't one.
set -e
A=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
tests=$(cd "$(dirname "$0")" && pwd)
if [ "$2" = "no-extxyz" ]; then
    echo "built without Extended XYZ support, skipping"
    exit 77
fi
if [ -z "$DISPLAY" ]; then
    echo "no X display, skipping"
    exit 77
fi
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
cd "$out"
cp "$tests/si.xyz" "$tests/smoke.script" .
"$A" -nowindow -f=smoke.script si.xyz:1 < /dev/null > smoke.log 2>&1 || { cat smoke.log; exit 1; }
grep -q 'reading from "si.xyz" frame 1 of 2' smoke.log
grep -q 'reading from "si.xyz" frame 0 of 2' smoke.log
grep -q 'got 64 atoms' smoke.log
test -s frame1.png
test -s frame0_force.png
echo "smoke test passed"
