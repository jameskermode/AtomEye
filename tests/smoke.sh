#!/bin/sh
# Headless smoke test: load an Extended XYZ trajectory, step frames and
# write PNGs. Needs an X display, e.g. `xvfb-run -a tests/smoke.sh`.
set -e
cd "$(dirname "$0")"
rm -f frame1.png frame0_force.png
../bin/A -nowindow -f=smoke.script si.xyz:1 < /dev/null > smoke.log 2>&1 || { cat smoke.log; exit 1; }
grep -q 'reading from "si.xyz" frame 1 of 2' smoke.log
grep -q 'reading from "si.xyz" frame 0 of 2' smoke.log
grep -q 'got 64 atoms' smoke.log
test -s frame1.png
test -s frame0_force.png
echo "smoke test passed"
