#!/bin/sh
# Headless smoke test: load an Extended XYZ trajectory, step frames and
# write PNGs.
#
# usage: smoke.sh <path to A binary> [extxyz|no-extxyz]
#
# Rendering is offscreen (-nowindow), so no display is needed.
set -e
A=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
tests=$(cd "$(dirname "$0")" && pwd)
if [ "$2" = "no-extxyz" ]; then
    echo "built without Extended XYZ support, skipping"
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
# Encapsulated PostScript: the picture as JPEG data inside a small program
# (EPS, and any capture given a size, is drawn larger than the window)
printf 'resize 200 160\ncapture_eps shot.eps\ncapture_png big.png 800\nquit\n' > eps.script
"$A" -nowindow -f=eps.script si.xyz:0 < /dev/null > eps.log 2>&1 || { cat eps.log; exit 1; }
head -n 1 shot.eps | grep -q '^%!PS-Adobe-3.0 EPSF-3.0'
grep -q '^%%BoundingBox: 20 20 [0-9]* [0-9]*$' shot.eps
grep -q '/DCTDecode filter' shot.eps
test "$(tail -n 1 shot.eps)" = '%%EOF'
test "$(wc -c < shot.eps)" -gt 10000
test -s big.png

# the same file with Windows (CR LF) line endings
sed 's/$/\r/' si.xyz > crlf.xyz
printf 'capture_png crlf.png\nquit\n' > crlf.script
"$A" -nowindow -f=crlf.script crlf.xyz:1 < /dev/null > crlf.log 2>&1 || { cat crlf.log; exit 1; }
grep -q 'reading from "crlf.xyz" frame 1 of 2' crlf.log
grep -q 'got 64 atoms' crlf.log
test -s crlf.png
echo "smoke test passed"
