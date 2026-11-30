#!/bin/sh
# Colour patch files (*.usr): atom colours and radii, and user-defined
# bonds; and typing in colour thresholds.
#
# usage: usr.sh <path to A binary> [extxyz|no-extxyz]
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
cp "$tests/si.xyz" .

# three atoms by index (index r g b radius), five bonds (i j r g b radius)
cat > bonds.usr <<'USR'
0 1 0 0 1.6
1 0 0.8 0 1.6
2 0 0 1 1.6
0 1 1 0.5 0 0.25
0 2 1 0.5 0 0.25
1 3 1 0.5 0 0.25
2 3 1 0.5 0 0.25
4 5 1 0.5 0 0.25
USR
# one row per atom, in order (r g b radius), and no bonds
i=0; while [ $i -lt 64 ]; do echo "0.2 0.6 0.9 1.0"; i=$((i+1)); done > plain.usr
printf 'not numbers here at all\n99 1 0 0 1\n0 77 1 0 0 0.2\n\n' > bad.usr

cat > usr.script <<'SCRIPT'
resize 300 300
change_atom_r_ratio -1
change_atom_r_ratio -1
capture_png 0_before.png
load_atom_color bonds.usr
capture_png 1_bonds.png
change_bond_radius 1
capture_png 2_thicker.png
load_config_forward
capture_png 3_next_frame.png
toggle_bond_mode
capture_png 4_bonds_off.png
toggle_bond_mode
capture_png 5_bonds_on.png
shift_xtal 0 0.3
load_atom_color plain.usr
capture_png 6_plain.png
load_atom_color bad.usr
capture_png 7_after_bad.png
load_atom_color no_such_file.usr
aux_property_coloring 0
capture_png 8_aux.png
typein_auxiliary_threshold -0.05 0.05
capture_png 9_thresholds.png
quit
SCRIPT
"$A" -nowindow -f=usr.script si.xyz < /dev/null > usr.log 2>&1 || { cat usr.log; exit 1; }

differ() { if cmp -s "$1" "$2"; then echo "$1 and $2 should differ"; exit 1; fi; }
same() { cmp -s "$1" "$2" || { echo "$1 and $2 should be the same"; exit 1; }; }
for f in 0_before 1_bonds 2_thicker 3_next_frame 4_bonds_off 5_bonds_on 6_plain 7_after_bad 8_aux 9_thresholds; do
    test -s $f.png
done
differ 0_before.png 1_bonds.png        # the patch is applied, bonds appear
differ 1_bonds.png 2_thicker.png       # user bonds change radius
differ 2_thicker.png 3_next_frame.png  # and follow the atoms to the next frame
differ 3_next_frame.png 4_bonds_off.png
same 3_next_frame.png 5_bonds_on.png   # hiding and showing keeps them
differ 5_bonds_on.png 6_plain.png      # a patch without bonds
same 6_plain.png 7_after_bad.png       # a bad patch changes nothing
differ 8_aux.png 9_thresholds.png
test "$(grep -c 'Reading user-defined color patch' usr.log)" = 3
grep -q 'is not numbers' usr.log
test "$(grep -c 'out of range (0, 63)' usr.log)" = 2

# a patch named after the configuration is applied when it is loaded
cp bonds.usr si.usr
printf 'resize 300 300\nchange_atom_r_ratio -1\nchange_atom_r_ratio -1\ncapture_png auto.png\nquit\n' > auto.script
"$A" -nowindow -f=auto.script si.xyz:0 < /dev/null > auto.log 2>&1 || { cat auto.log; exit 1; }
grep -q 'Reading user-defined color patch from "si.usr"' auto.log
same 1_bonds.png auto.png
echo "colour patch test passed"
