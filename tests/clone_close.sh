#!/bin/sh
# A window that is closed while others stay goes at once, not when the
# program ends. Needs an X display (xvfb-run) and xwininfo.
#
# usage: clone_close.sh <path to A binary, built for X11>
set -e
A=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
tests=$(cd "$(dirname "$0")" && pwd)
work=$(mktemp -d)
cd "$work"
mkfifo commands
windows() { xwininfo -root -tree | grep -c '"si.xyz' || true; }
"$A" "$tests/si.xyz" < commands > viewer.log 2>&1 &
viewer=$!
exec 3> commands
trap 'kill $viewer 2>/dev/null || true; rm -rf "$work"' EXIT

wait_for() {  # <number of windows>
    i=0
    while [ "$(windows)" != "$1" ]; do
        i=$((i+1))
        if [ $i -gt 100 ]; then
            echo "expected $1 windows, there are $(windows)"; cat viewer.log | tail -5
            exit 1
        fi
        sleep 0.1
    done
}
wait_for 1
echo clone >&3
wait_for 2
# the clone is the window that commands go to now: close it
echo next >&3
echo close >&3
wait_for 1
kill -0 $viewer || { echo "the viewer ended with a window still open"; exit 1; }
echo clone >&3
wait_for 2
echo quit >&3
wait $viewer
echo "clone and close test passed"
