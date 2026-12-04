#!/usr/bin/env python3
"""Run a corpus of viewer scripts, and compare two builds of the viewer.

    regress.py NEW [REF]        (or ATOMEYE_REF=REF in the environment)

Each case is a script of viewer commands run offscreen on one of the test
configurations. With NEW alone, every case has to run to its end and write
each picture it asks for: that exercises the commands, also under a
sanitizer. With REF, a viewer built from another commit, the pictures have to
be the same byte for byte and so does what the two print: a change that is
not meant to alter what the viewer does (a refactoring, an optimisation) can
be checked against the commit it started from, with no pictures kept in the
repository that would differ from one platform to the next.

    regress.py --list           the names of the cases
    regress.py NEW REF -k NAME  only the cases with NAME in their name
    regress.py NEW -x NAME      all but the cases with NAME in their name
    regress.py NEW --keep DIR   leave the files of each case in DIR

"sdl3" as a further argument (meson passes the window system) leaves out the
case that needs a second window. A viewer still running after
ATOMEYE_REGRESS_TIMEOUT seconds (120) has failed; gdb, if there is one, is
asked what its threads were doing.
"""
import filecmp
import os
import re
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
TIMEOUT = int(os.environ.get("ATOMEYE_REGRESS_TIMEOUT", "120"))


def bcc(n, a=2.87, frames=1):
    """Extended XYZ text of n x n x n cells of bcc iron, strained a little
    more in each frame"""
    out = []
    for f in range(frames):
        e = 0.01 * f
        out.append("%d" % (2 * n ** 3))
        out.append('Lattice="%g 0 0 %g %g 0 0 0 %g" '
                   'Properties=species:S:1:pos:R:3:tag:I:1:w:R:1 pbc="T T T"'
                   % (n * a, e * n * a, n * a, n * a))
        for i in range(n):
            for j in range(n):
                for k in range(n):
                    for d in (0.0, 0.5):
                        x, y, z = (i + d) * a, (j + d) * a, (k + d) * a
                        out.append("Fe %.6f %.6f %.6f %d %.4f"
                                   % (x + e * y, y, z, (i + j + k) % 3,
                                      0.1 * i - 0.05 * k + f))
    return "\n".join(out) + "\n"


# name: (files copied from tests/, files made here {name: text},
#        what the viewer is started on, the script)
CASES = {
    "view": (["si.xyz"], {}, "si.xyz", """
resize 320 240
capture_png a.png
rotate 0 0.21
rotate 1 0.13
rotate 2 -0.4
capture_png b.png
advance 0.6
translate 0 0.2
translate 1 -0.1
capture_png c.png
toggle_parallel_projection
capture_png d.png
toggle_parallel_projection
change_view_angle_amplification 1.5
viewframe_upright
capture_png e.png
change_bgcolor 0.1 0.1 0.3
change_atom_r_ratio 2
capture_png f.png
observer_goto 0.5 0.5 0.5
capture_png g.png
resize 200 300
capture_png h.png
"""),
    "frames": (["si.xyz"], {}, "si.xyz", """
resize 240 180
capture_png a.png
load_config_forward
capture_png b.png
load_config_forward
capture_png c.png
load_config_backward
capture_png d.png
load_config_last
capture_png e.png
load_config_first
capture_png f.png
load_config si.xyz:1
capture_png g.png
reload_config
capture_png h.png
"""),
    "trajectory": ([], {"t.xyz": bcc(5, frames=6)}, "t.xyz", """
resize 240 180
load_config_forward
load_config_forward
capture_png a.png
load_config_forward
load_config_backward
load_config_backward
capture_png b.png
load_config t.xyz:5
capture_png c.png
load_config_forward
capture_png d.png
load_config_backward
capture_png e.png
load_config_advance 2
capture_png f.png
"""),
    # stepping, where the next frame is built before it is asked for with
    # the settings of the moment: a setting changed in between means that
    # frame is not the one to show
    "ahead": ([], {"t.xyz": bcc(4, frames=12)}, "t.xyz", """
resize 240 180
shear_strain_coloring
load_config_forward
load_config_forward
capture_png a.png
central_symmetry_coloring
load_config_forward
capture_png b.png
load_config_forward
print_atom_info 5
capture_png c.png
toggle_bond_mode
rcut_patch start Fe Fe
rcut_patch 0.5
rcut_patch finish
load_config_forward
capture_png d.png
load_config_forward
capture_png e.png
load_config_backward
load_config_backward
capture_png f.png
change_shear_strain_subtract_mean
load_config_backward
load_config_backward
shear_strain_coloring
capture_png g.png
aux_property_coloring w
load_config_forward
load_config_forward
capture_png h.png
load_config t.xyz:9
load_config_forward
load_config_forward
load_config_forward
capture_png i.png
set n->glob_advance 2
load_config_forward
load_config_forward
load_config_forward
load_config_backward
load_config_backward
capture_png j.png
"""),
    # the same with a cell so small that it is repeated, or not checked
    # frames that have been shown are kept: going back to one gives what
    # loading it would, whatever was done to the one on show meanwhile
    "kept": ([], {"t.xyz": bcc(4, frames=12)}, "t.xyz", """
resize 240 180
load_config_forward
load_config_forward
load_config_forward
shift_xtal 0 0.2
aux_property_coloring w
capture_png a.png
load_config_backward
load_config_backward
print_atom_info 5
capture_png b.png
load_config_forward
load_config_forward
capture_png c.png
load_config t.xyz:1
toggle_bond_mode
capture_png d.png
load_config t.xyz:7
load_config t.xyz:3
shear_strain_coloring
capture_png e.png
load_config_backward
load_config_forward
reload_config
capture_png f.png
load_config_last
load_config_forward
load_config_backward
capture_png g.png
"""),

    "ahead_small": ([], {"t.xyz": bcc(1, frames=8)}, "t.xyz", """
resize 240 180
toggle_bond_mode
load_config_forward
load_config_forward
capture_png a.png
toggle_small_cell_mode
capture_png b.png
load_config_forward
load_config_forward
capture_png c.png
toggle_small_cell_mode
load_config_backward
load_config_backward
aux_property_coloring w
capture_png d.png
"""),
    "other_file": (["si.xyz", "fe.cfg", "water.pdb"], {}, "si.xyz", """
resize 240 180
load_config fe.cfg
capture_png a.png
load_config water.pdb
capture_png b.png
load_config si.xyz:1
capture_png d.png
toggle_bond_mode
load_config fe.cfg
capture_png e.png
"""),
    "bonds": (["fe.cfg"], {}, "fe.cfg", """
resize 320 240
toggle_bond_mode
capture_png a.png
change_bond_radius 2
capture_png b.png
change_atom_r_ratio -2
rotate 0 0.3
capture_png c.png
change_bond_color 3 1 0 0 0.3
change_atom_color 5 0 1 0 1.5
capture_png d.png
toggle_bond_mode
capture_png e.png
toggle_bond_mode
advance 0.8
capture_png f.png
"""),
    "inside": ([], {"bcc.xyz": bcc(8)}, "bcc.xyz", """
resize 200 150
toggle_bond_mode
advance 0.6
rotate 0 0.21
rotate 1 0.13
advance 0.5
change_atom_r_ratio -2
change_bond_radius 2
observer_goto 0.5 0.5 0.5
capture_png a.png
rotate 2 0.4
advance -1.5
capture_png b.png
"""),
    # the bonds are not made until they are wanted: by a command that is
    # about one of them, or by being switched on some frames later
    "bonds_late": ([], {"t.xyz": bcc(3, frames=4)}, "t.xyz", """
resize 240 180
change_bond_color 3 1 0 0 0.3
toggle_bond_mode
capture_png a.png
toggle_bond_mode
load_config_forward
load_config_forward
aux_property_coloring w
toggle_bond_mode
capture_png b.png
toggle_bond_mode
load_config_forward
shift_xtal 0 0.2
normal_coloring
change_bond_color 5 0 1 0 0.2
toggle_bond_mode
capture_png c.png
"""),
    "water": (["water.pdb"], {}, "water.pdb", """
resize 320 240
toggle_bond_mode
capture_png a.png
rotate 1 0.4
toggle_coordination_coloring
capture_png b.png
normal_coloring
change_normal_color O 0.2 0.2 1 1.2
capture_png c.png
original_normal_coloring
capture_png d.png
"""),
    "auxiliary": ([], {"t.xyz": bcc(4, frames=2)}, "t.xyz", """
resize 240 180
aux_property_coloring 0
capture_png a.png
aux_property_coloring w
capture_png b.png
change_aux_colormap next
capture_png c.png
typein_auxiliary_threshold 0.05 0.2
capture_png d.png
toggle_aux_property_thresholds_saturation
capture_png e.png
toggle_aux_property_thresholds_rigid
load_config_forward
capture_png f.png
reset_aux_property_thresholds
capture_png g.png
aux_property_coloring 7
normal_coloring
capture_png h.png
"""),
    "measures": ([], {"t.xyz": bcc(4, frames=3)}, "t.xyz", """
resize 240 180
find_atom 3
shear_strain_coloring
capture_png a.png
load_config_forward
capture_png b.png
central_symmetry_coloring
capture_png c.png
change_shear_strain_subtract_mean
capture_png d.png
change_central_symm_neighbormax 8
capture_png e.png
toggle_coordination_coloring
capture_png f.png
change_coordination_color 14 1 0 1
capture_png g.png
load_config_forward
print_atom_info 5
capture_png h.png
"""),
    "strain_first": ([], {"t.xyz": bcc(4, frames=2)}, "t.xyz", """
resize 240 180
change_shear_strain_subtract_mean
capture_png a.png
load_config_forward
capture_png b.png
"""),
    "crystal": (["fe.cfg"], {}, "fe.cfg", """
resize 240 180
toggle_bond_mode
shift_xtal 0 0.13
capture_png a.png
shift_xtal 1 -0.2
shift_xtal 2 0.31
capture_png b.png
xtal_origin_half
capture_png c.png
xtal_origin_zero
capture_png d.png
xtal_origin_goto 0.2 0.3 0.4
capture_png e.png
toggle_xtal_mode
capture_png f.png
change_wireframe_mode
capture_png g.png
"""),
    "cut": (["fe.cfg"], {}, "fe.cfg", """
resize 240 180
cutting_plane 0 1 1 0 0.5 0.5 0.5
capture_png a.png
shift_cutting_plane 0.15
capture_png b.png
toggle_bond_mode
capture_png c.png
flip_cutting_plane 0
capture_png d.png
change_cutting_plane_wireframe_mode
capture_png e.png
cutting_plane 1 0 0 1 0.5 0.5 0.4
capture_png f.png
delete_cutting_plane 0
capture_png g.png
"""),
    "patch": (["fe.cfg"], {}, "fe.cfg", """
resize 240 180
toggle_bond_mode
capture_png a.png
rcut_patch start Fe Fe
rcut_patch 0.5
rcut_patch finish
capture_png b.png
toggle_coordination_coloring
capture_png c.png
"""),
    "colours": (["si.xyz"], {"si.usr": "".join(
        "%d %g %g %g %g\n" % (i, i % 2, (i % 3) / 2.0, (i % 5) / 4.0,
                              1.0 + 0.1 * (i % 4)) for i in range(64))},
                "si.xyz", """
resize 240 180
capture_png a.png
toggle_bond_mode
capture_png b.png
load_config_forward
capture_png c.png
normal_coloring
capture_png d.png
load_atom_color si.usr
capture_png e.png
scratch_coloring
capture_png f.png
reset_scratch
free_scratch
capture_png g.png
"""),
    "capture": (["si.xyz"], {}, "si.xyz", """
resize 200 160
capture_png a.png
capture_png big.png 500
capture_jpg a.jpg
capture_eps a.eps
draw_arrows force
capture_png arrows.png
draw_arrows off
toggle_help
capture_png help.png
toggle_help
save saved.script
"""),
    # two windows show the one configuration
    "windows": (["si.xyz"], {}, "si.xyz", """
resize 200 150
clone
rotate 0 0.4
capture_png a.png
next
rotate 1 0.4
toggle_bond_mode
capture_png b.png
load_config_forward
capture_png c.png
next
redraw
capture_png d.png
aux_property_coloring 1
capture_png e.png
next
capture_png f.png
close
capture_png g.png
"""),
    # one window shows bonds and the other, which does not, loads
    "windows_bonds": (["si.xyz"], {}, "si.xyz", """
resize 200 150
clone
next
toggle_bond_mode
capture_png a.png
next
load_config_forward
capture_png b.png
next
redraw
capture_png c.png
"""),
    # a copy of a window is there by the next command, and carries on
    # when the window it was copied from closes
    "windows_close": (["si.xyz"], {}, "si.xyz", """
resize 200 150
rotate 0 0.3
clone
close
rotate 1 0.4
capture_png a.png
"""),
    # the least-square strain is relative to a configuration kept aside
    "reference": ([], {"t.xyz": bcc(4, frames=3)}, "t.xyz", """
resize 240 180
isoatomic_reference_imprint
load_config_forward
capture_png a.png
shear_strain_coloring
capture_png b.png
load_config_forward
capture_png c.png
isoatomic_reference_imprint
capture_png d.png
load_config_backward
capture_png e.png
"""),
    "settings": (["fe.cfg"], {}, "fe.cfg", """
resize 240 180
set n->bgcolor 0.2 0 0
set n->atom_r_ratio 1.2
redraw
capture_png a.png
select_gear 3
rotate 0 1
advance 1
capture_png b.png
toggle_shell_viewer_mode
rotate 1 1
capture_png c.png
toggle_small_cell_mode
reload_config
capture_png d.png
find_atom 3
find_atom 7
print_atom_info pair
look_at_the_anchor
capture_png e.png
reset_anchor
timer
"""),
    # the picture streamed to a file, and events sent as commands: a drag,
    # the wheel, keys, a double click on an atom and one on nothing
    "stream": (["si.xyz"], {}, "si.xyz", """
resize 320 240
stream out.bin raw
event mouse 1 100 100 1 1 0 1000
event mouse 0 140 110 1 1 0 1010
event mouse 2 140 110 1 0 0 1020
capture_png a.png
event mouse 1 100 100 1 1 1 2000
event mouse 0 120 90 1 1 1 2010
event mouse 2 120 90 1 0 1 2020
event wheel 100 100 1 0
event wheel 100 100 -1 2
capture_png b.png
event key Tab 0
event key b 0
event key F1 0
stream now png
stream now jpg=70
event key F1 0
event mouse 1 160 120 1 1 0 3000
event mouse 2 160 120 1 0 0 3040
event mouse 1 160 120 1 1 0 3080
event mouse 1 2 2 3 2 0 4000
event key nonsense 0
event nonsense
stream out2.bin png
stream off
capture_png c.png
"""),
    # a view of many atoms dragged (drawn from those known to be seen)
    # and let go (whole again); and the names of the commands
    "draft": ([], {"t.xyz": bcc(37)}, "t.xyz", """
resize 240 180
event mouse 1 80 80 1 1 0
event mouse 0 90 84 1 1 0
event mouse 0 100 88 1 1 0
event mouse 0 110 92 1 1 0
event mouse 0 120 96 1 1 0
event mouse 0 130 100 1 1 0
event mouse 0 140 104 1 1 0
event mouse 0 150 108 1 1 0
event mouse 2 150 108 1 0 0
capture_png a.png
draft off
event mouse 1 80 80 1 1 0
event mouse 0 100 100 1 1 0
event mouse 2 100 100 1 0 0
capture_png b.png
draft on
commands load_
"""),
}

# what a run prints that is not the same from one run to the next
VOLATILE = re.compile(
    r"used up to|^config_load:|^neighborlist:|^config_to_3D:|^\s*$")


def run(viewer, case, where):
    files, made, start, script = CASES[case]
    os.makedirs(where)
    for name in files:
        shutil.copy(os.path.join(HERE, name), where)
    for name, text in made.items():
        with open(os.path.join(where, name), "w", newline="\n") as f:
            f.write(text)
    with open(os.path.join(where, "case.script"), "w", newline="\n") as f:
        f.write(script.strip() + "\nquit\n")
    with open(os.path.join(where, "output.txt"), "wb") as out:
        process = subprocess.Popen(
            [viewer, "-nowindow", "-f=case.script", start], cwd=where,
            stdin=subprocess.DEVNULL, stdout=out, stderr=subprocess.STDOUT)
        try:
            code = process.wait(timeout=TIMEOUT)
        except subprocess.TimeoutExpired:
            code = "none: still running after %d s" % TIMEOUT
            where_stuck(process.pid)
            process.kill()
            process.wait()
    pictures = re.findall(r"^capture_(?:png|jpg|eps) (\S+)", script, re.M)
    return code, pictures


def where_stuck(pid):
    """Print what each thread of a viewer that has not finished is doing,
    if there is a gdb to ask"""
    gdb = shutil.which("gdb")
    if gdb is None:
        return
    try:
        out = subprocess.run(
            [gdb, "-q", "-batch", "-p", str(pid), "-ex",
             "thread apply all bt 12"], stdin=subprocess.DEVNULL,
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            timeout=60).stdout.decode(errors="replace")
    except (OSError, subprocess.TimeoutExpired):
        return
    print("     its threads:")
    for line in out.splitlines()[-80:]:
        if line.strip() and not line.startswith(("[New ", "Reading ")):
            print("       " + line[:150])


def printed(where):
    with open(os.path.join(where, "output.txt"), errors="replace") as f:
        return [line.rstrip() for line in f if not VOLATILE.search(line)]


def main(argv):
    args = [a for a in argv if not a.startswith("-")]
    only = keep = skip = None
    if "--list" in argv:
        print("\n".join(CASES))
        return 0
    if "-k" in argv:
        only = argv[argv.index("-k") + 1]
        args.remove(only)
    if "-x" in argv:
        skip = argv[argv.index("-x") + 1]
        args.remove(skip)
    if "--keep" in argv:
        keep = os.path.abspath(argv[argv.index("--keep") + 1])
        args.remove(argv[argv.index("--keep") + 1])
    if not args:
        print(__doc__)
        return 2
    if "no-extxyz" in args:
        print("built without Extended XYZ support, skipping")
        return 77
    # SDL's windows belong to the main thread, so there is no second one
    # (this leaves out every case with "windows" in its name)
    if "sdl3" in args:
        skip = "windows"
    args = [a for a in args if a not in ("extxyz", "sdl3", "x11", "none")]
    new = os.path.abspath(args[0])
    ref = args[1] if len(args) > 1 else os.environ.get("ATOMEYE_REF")
    ref = os.path.abspath(ref) if ref else None

    top = keep or tempfile.mkdtemp(prefix="atomeye-regress-")
    failures = ran = 0
    try:
        for case in CASES:
            if (only and only not in case) or (skip and skip in case):
                continue
            ran += 1
            problems = []
            dirs = {}
            for which, viewer in (("new", new), ("ref", ref)):
                if viewer is None:
                    continue
                dirs[which] = os.path.join(top, case, which)
                shutil.rmtree(dirs[which], ignore_errors=True)
                code, pictures = run(viewer, case, dirs[which])
                if code != 0:
                    problems.append("%s viewer: exit status %s" % (which, code))
                for p in pictures:
                    path = os.path.join(dirs[which], p)
                    if not os.path.isfile(path) or os.path.getsize(path) == 0:
                        problems.append("%s viewer: %s was not written"
                                        % (which, p))
            if ref and not problems:
                for p in pictures:
                    if not filecmp.cmp(os.path.join(dirs["new"], p),
                                       os.path.join(dirs["ref"], p),
                                       shallow=False):
                        problems.append("%s differs" % p)
                a, b = printed(dirs["new"]), printed(dirs["ref"])
                if a != b:
                    for i, (x, y) in enumerate(zip(a, b)):
                        if x != y:
                            problems.append(
                                "output differs at line %d:\n    new: %s\n"
                                "    ref: %s" % (i + 1, x, y))
                            break
                    else:
                        problems.append("output differs in length: %d and %d "
                                        "lines" % (len(a), len(b)))
            print("%s %s" % ("FAIL" if problems else "ok  ", case))
            for problem in problems:
                print("     " + problem)
            if problems and "new" in dirs:
                with open(os.path.join(dirs["new"], "output.txt"),
                          errors="replace") as f:
                    print("     the new viewer's last lines:")
                    for line in f.read().splitlines()[-8:]:
                        print("       " + line)
            failures += bool(problems)
    finally:
        if not keep:
            shutil.rmtree(top, ignore_errors=True)
    print("%d of %d cases failed" % (failures, ran) if failures
          else "all %d cases passed" % ran + (" (compared with %s)" % ref if ref else ""))
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
