#!/bin/sh
# The keyboard shortcuts list ("?" or F1): drawn over the scene in a
# window enlarged to hold it, and taken away again.
#
# usage: help.sh <path to A binary> [extxyz|no-extxyz]
set -e
A=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
tests=$(cd "$(dirname "$0")" && pwd)
if [ "$2" = "no-extxyz" ]; then
    echo "built without Extended XYZ support, skipping"
    exit 77
fi
out=$(mktemp -d)
# on failure, say what was produced
trap 'st=$?; if [ $st -ne 0 ] && [ $st -ne 77 ]; then ls -l "$out"; for f in "$out"/*.png; do echo "$f $(size "$f")"; done; cat "$out/help.log"; fi; rm -rf "$out"' EXIT
cd "$out"
cp "$tests/si.xyz" .

# PNG files have their width and height at bytes 16 to 23
size() { od -A n -t u1 -j 16 -N 8 "$1" | awk 'NF {print $1*16777216+$2*65536+$3*256+$4 "x" $5*16777216+$6*65536+$7*256+$8}'; }

cat > help.script <<'SCRIPT'
resize 300 280
capture_png 0_before.png
toggle_help
capture_png 1_help.png
key F1
capture_png 2_closed.png
key question
capture_png 3_help_again.png
toggle_help
resize 1400 900
capture_png 4_large.png
toggle_help
capture_png 5_help_large.png
toggle_help
capture_png 6_large_closed.png
quit
SCRIPT
"$A" -nowindow -f=help.script si.xyz < /dev/null > help.log 2>&1 || { cat help.log; exit 1; }
for f in 0_before 1_help 2_closed 3_help_again 4_large 5_help_large 6_large_closed; do
    test -s $f.png
done
test "$(size 0_before.png)" = 300x280
# the window grows to hold the list ...
w=$(size 1_help.png | cut -dx -f1); h=$(size 1_help.png | cut -dx -f2)
test "$w" -gt 900 && test "$h" -gt 400 || { echo "the window did not grow: ${w}x$h"; exit 1; }
# ... and gets its size and its picture back
test "$(size 2_closed.png)" = 300x280
cmp -s 0_before.png 2_closed.png || { echo "the scene changed"; exit 1; }
cmp -s 1_help.png 3_help_again.png || { echo "the list differs the second time"; exit 1; }
# a window that is large enough stays as it is
test "$(size 5_help_large.png)" = 1400x900
if cmp -s 4_large.png 5_help_large.png; then echo "the list was not drawn"; exit 1; fi
cmp -s 4_large.png 6_large_closed.png || { echo "the scene changed"; exit 1; }
echo "keyboard shortcuts test passed"
