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
# started without a file: the built-in example (there is no /dev/null to
# stand for it on Windows)
printf 'capture_png nofile.png\nquit\n' > nofile.script
"$A" -nowindow -f=nofile.script < /dev/null > nofile.log 2>&1 || { cat nofile.log; exit 1; }
test -s nofile.png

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

# ".extxyz" is Extended XYZ too: a frame by number, and stepping frames
cp si.xyz traj.extxyz
printf 'load_config_backward\ncapture_png ext0.png\nload_config_last\nquit\n' > ext.script
"$A" -nowindow -f=ext.script traj.extxyz:1 < /dev/null > ext.log 2>&1 || { cat ext.log; exit 1; }
grep -q 'reading from "traj.extxyz" frame 1 of 2' ext.log
grep -q 'reading from "traj.extxyz" frame 0 of 2' ext.log
test "$(grep -c 'reading from "traj.extxyz" frame 1 of 2' ext.log)" = 2
test -s ext0.png
# and opened without a frame, the next one can be stepped to
printf 'load_config_forward\nquit\n' > ext2.script
"$A" -nowindow -f=ext2.script traj.extxyz < /dev/null > ext2.log 2>&1 || { cat ext2.log; exit 1; }
grep -q 'reading from "traj.extxyz" frame 1 of 2' ext2.log

# Thick bonds all through a crystal, seen from inside it: the viewpoint is
# in one bond or another wherever it is moved to, which used to go on for
# ever (the test then fails by running out of time).
awk 'BEGIN { n = 16; a = 2.87; print 2*n*n*n
    printf "Lattice=\"%g 0 0 0 %g 0 0 0 %g\" Properties=species:S:1:pos:R:3\n", n*a, n*a, n*a
    for (i = 0; i < n; i++) for (j = 0; j < n; j++) for (k = 0; k < n; k++) {
        printf "Fe %g %g %g\n", i*a, j*a, k*a
        printf "Fe %g %g %g\n", (i+.5)*a, (j+.5)*a, (k+.5)*a } }' > bcc.xyz
printf 'resize 200 150\ntoggle_bond_mode\nadvance 0.6\nrotate 0 0.21\nrotate 1 0.13\nadvance 0.5\nchange_atom_r_ratio -2\nchange_bond_radius 2\nobserver_goto 0.5 0.5 0.5\ncapture_png inside.png\nquit\n' > inside.script
"$A" -nowindow -f=inside.script bcc.xyz < /dev/null > inside.log 2>&1 || { cat inside.log; exit 1; }
grep -q 'got 8192 atoms' inside.log
test -s inside.png

# A cell too small for its atoms (a third of its height here): they come
# to lie on top of each other, with several times the neighbours that
# were allowed for. Listing those used to take a time that went as the
# square of the number of atoms, so the viewer never came up (the test
# then fails by running out of time). It says what is wrong now, and
# ends.
awk 'BEGIN { n = 24; a = 2.87; print 2*n*n*n
    printf "Lattice=\"%g 0 0 0 %g 0 0 0 %g\" Properties=species:S:1:pos:R:3\n", n*a, n*a, n*a/3
    for (i = 0; i < n; i++) for (j = 0; j < n; j++) for (k = 0; k < n; k++) {
        printf "Fe %g %g %g\n", i*a + 0.3*sin(k), j*a + 0.3*cos(k), k*a
        printf "Fe %g %g %g\n", (i+.5)*a + 0.3*cos(k), (j+.5)*a + 0.3*sin(k), (k+.5)*a } }' > dense.xyz
printf 'resize 200 150\ncapture_png dense.png\nquit\n' > dense.script
if "$A" -nowindow -f=dense.script dense.xyz < /dev/null > dense.log 2>&1; then
    echo "a configuration with atoms on top of each other was shown"; exit 1
fi
grep -q 'Is the cell of this configuration right' dense.log || { cat dense.log; exit 1; }
grep -q 'more neighbours than expected' dense.log || { cat dense.log; exit 1; }

# Bonds drawn on one thread and on several (bands of the picture, one to
# a thread) are the same pictures, byte for byte.
printf 'resize 320 240\nchange_atom_r_ratio -2\ntoggle_bond_mode\nrotate 1 0.3\nrotate 0 0.17\ncapture_png NAME1.png\nchange_bond_radius 2\nadvance 0.5\ncapture_png NAME2.png\nresize 333 101\ncapture_png NAME3.png\nquit\n' > threads.script
for threads in 1 2 5; do
    sed -e "s/NAME/t$threads-/" threads.script > t$threads.script
    ATOMEYE_THREADS=$threads "$A" -nowindow -f=t$threads.script bcc.xyz < /dev/null > t$threads.log 2>&1 || { cat t$threads.log; exit 1; }
done
for picture in 1 2 3; do
    test -s t1-$picture.png
    cmp t1-$picture.png t2-$picture.png
    cmp t1-$picture.png t5-$picture.png
done
# AtomEye arrays (Atoms/Shared.c): the frames of traj.aeb, made from
# traj.xyz by make_aeb.py, are the pictures of traj.xyz's, byte for byte,
# whether asked for by number or stepped to
cp "$tests/traj.xyz" "$tests/traj.aeb" .
for f in traj.xyz traj.aeb; do
    printf 'capture_png %s-0.png\nload_config_forward\ncapture_png %s-1.png\nload_config %s:2\ncapture_png %s-2.png\nquit\n' $f $f $f $f > aeb.script
    "$A" -nowindow -f=aeb.script $f:0 < /dev/null > aeb.log 2>&1 || { cat aeb.log; exit 1; }
done
grep -q 'reading from "traj.aeb" frame 2 of 3' aeb.log || { cat aeb.log; exit 1; }
for k in 0 1 2; do cmp traj.xyz-$k.png traj.aeb-$k.png; done
# A compressed CFG is opened through gzip or bzip2, run without a shell:
# nothing in the file's name is a command.
case "$(uname -s)" in
    MINGW*|MSYS*|CYGWIN*) ;;
    *)
    for z in gzip bzip2; do
        command -v $z > /dev/null || continue
        $z -c "$tests/fe.cfg" > "-a;touch pwned-$z;b.cfg"
        printf 'quit\n' > z.script
        "$A" -nowindow -f=z.script "./-a;touch pwned-$z;b.cfg" < /dev/null > $z.log 2>&1 || { cat $z.log; exit 1; }
        grep -q '54 atoms found' $z.log || { cat $z.log; exit 1; }
        test ! -e pwned-$z
    done
    ;;
esac
# LAMMPS dumps: the pictures, coloured by a column, are those of the same
# atoms written as Extended XYZ (tests/*_lammps_ref.xyz). fecr has its ids
# shuffled, its cell's corner away from 0 and its types named by
# ATOMEYE_LAMMPS_TYPES; sio a tilted cell, scaled positions and elements.
cp "$tests/fecr.lammpstrj" "$tests/fecr_lammps_ref.xyz" "$tests/sio.lammpstrj" "$tests/sio_lammps_ref.xyz" .
for case in "fecr c_pe" "sio q"; do
    set -- $case
    for f in $1.lammpstrj $1_lammps_ref.xyz; do
        printf 'resize 200 160\nrotate 1 0.3\ncapture_png %s-plain.png\naux_property_coloring %s\ncapture_png %s-col.png\nquit\n' "$f" "$2" "$f" > lmp.script
        ATOMEYE_LAMMPS_TYPES="Fe Cr" "$A" -nowindow -f=lmp.script $f:last < /dev/null > lmp.log 2>&1 || { cat lmp.log; exit 1; }
    done
    cmp $1.lammpstrj-plain.png $1_lammps_ref.xyz-plain.png
    cmp $1.lammpstrj-col.png $1_lammps_ref.xyz-col.png
done
printf 'load_config_first\nquit\n' > lmp.script
"$A" -nowindow -f=lmp.script fecr.lammpstrj:1 < /dev/null > lmp.log 2>&1 || { cat lmp.log; exit 1; }
grep -q 'reading from "fecr.lammpstrj" frame 0 of 2' lmp.log || { cat lmp.log; exit 1; }
grep -q 'type t is shown as element t' lmp.log || { cat lmp.log; exit 1; }
echo "smoke test passed"
