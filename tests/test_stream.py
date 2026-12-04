#!/usr/bin/env python3
"""The picture streamed to a file ("stream") and events sent as commands
("event"): what a program showing the viewer somewhere else relies on.

    test_stream.py <path to A> <tests directory>

The stream is a plain file here, read when the viewer has ended, so the
same test runs on Windows.
"""
import os
import struct
import subprocess
import sys
import tempfile
import zlib

viewer, tests = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
where = tempfile.mkdtemp()
os.chdir(where)
SI = os.path.join(tests, "si.xyz")


def records(name):
    """[(line, bytes)] of a stream file"""
    with open(name, "rb") as f:
        data = f.read()
    out, at = [], 0
    while at < len(data):
        end = data.index(b"\n", at)
        line = data[at:end].decode()
        at = end + 1
        body = b""
        if line.startswith("F "):
            size = int(line.split()[4])
            body = data[at:at + size]
            assert len(body) == size, line
            at += size
        out.append((line, body))
    return out


def png_rgb(data):
    """The R, G, B bytes of an 8-bit RGB PNG that is not interlaced"""
    assert data[:8] == b"\x89PNG\r\n\x1a\n"
    at, packed = 8, b""
    while at < len(data):
        size, kind = struct.unpack(">I4s", data[at:at + 8])
        chunk = data[at + 8:at + 8 + size]
        if kind == b"IHDR":
            width, height, depth, colour = struct.unpack(">IIBB", chunk[:10])
            assert (depth, colour) == (8, 2), (depth, colour)
        elif kind == b"IDAT":
            packed += chunk
        at += size + 12
    raw = zlib.decompress(packed)
    stride, out, before = 3 * width, bytearray(), bytearray(3 * width)
    for j in range(height):
        kind = raw[j * (stride + 1)]
        row = bytearray(raw[j * (stride + 1) + 1:(j + 1) * (stride + 1)])
        for i in range(stride):
            a = row[i - 3] if i >= 3 else 0
            b = before[i]
            c = before[i - 3] if i >= 3 else 0
            if kind == 1:
                row[i] = (row[i] + a) & 255
            elif kind == 2:
                row[i] = (row[i] + b) & 255
            elif kind == 3:
                row[i] = (row[i] + (a + b) // 2) & 255
            elif kind == 4:
                p = a + b - c
                pa, pb, pc = abs(p - a), abs(p - b), abs(p - c)
                row[i] = (row[i] + (a if pa <= pb and pa <= pc
                                    else b if pb <= pc else c)) & 255
        out += row
        before = row
    return bytes(out)


def run(script, name):
    with open(name + ".script", "w", newline="\n") as f:
        f.write(script)
    try:
        done = subprocess.run([viewer, "-nowindow", "-f=" + name + ".script", SI],
                              stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT, universal_newlines=True,
                              timeout=120)
    except subprocess.TimeoutExpired as stuck:
        # (say where: the last of what it printed, and what it streamed)
        said = stuck.stdout or ""
        if isinstance(said, bytes):
            said = said.decode("utf-8", "replace")
        print("case %s did not end; it had printed:\n%s" % (name, said[-1500:]))
        for made in sorted(os.listdir(".")):
            print("   %s %d bytes" % (made, os.path.getsize(made)))
        raise
    assert done.returncode == 0, done.stdout
    return done.stdout


# every redraw is a record, and an event that changes nothing says so
printed = run("""resize 320 240
stream a.bin raw
event mouse 1 100 100 1 1 0 1000
event mouse 0 140 110 1 1 0 1010
event mouse 0 150 110 1 0 0 1015
event mouse 2 140 110 1 0 0 1020
event key Tab 0
stream now png
stream now jpg=60
event wheel 100 100 1 0
event key 0xff09 0
stream off
event key Tab 0
quit
""", "a")
got = records("a.bin")
lines = [line for line, _ in got]
raw = "F raw 320 240 %d" % (320 * 240 * 3)
assert lines[:5] == [raw, "N", raw, "N", "N"], lines
assert lines[5] == raw and lines[6].startswith("F png 320 240 "), lines
assert lines[7].startswith("F jpg 320 240 ") and lines[8:] == [raw, raw], lines
start, dragged, flat, still, jpg, nearer, back = [body for line, body in got
                                                 if line.startswith("F")]
assert dragged != start, "dragging with the left button turns the view"
assert flat != dragged, "a key does what it does in a window"
assert png_rgb(still) == flat, "the still is the picture, losing nothing"
assert jpg[:3] == b"\xff\xd8\xff" and len(jpg) < len(still)
assert nearer != flat, "the wheel moves the viewpoint"
assert back != nearer and back != flat

# a key sent as an event is the command it is bound to
run("""resize 320 240
toggle_parallel_projection
stream b.bin raw
quit
""", "b")
run("""resize 320 240
event key Tab 0
stream c.bin raw
quit
""", "c")
assert records("b.bin")[0][1] == records("c.bin")[0][1]
assert records("b.bin")[0][1] != start

# a double click on an atom says what it is; on nothing, nothing
x = y = None
for j in range(0, 240, 4):
    for i in range(0, 320, 4):
        if x is None and start[3 * (j * 320 + i):][:3] != start[:3]:
            x, y = i, j
assert x is not None
script = """resize 320 240
event mouse 1 %d %d 1 1 0 1000
event mouse 2 %d %d 1 0 0 1050
event mouse 1 %d %d 1 1 0 1100
quit
"""
assert "coordination number" in run(script % (x, y, x, y, x, y), "d")
assert "coordination number" not in run(script % (1, 1, 1, 1, 1, 1), "e")

# a key that needs an argument asks through the stream and waits for
# "answer", passing over what was sent before it
proc = subprocess.Popen([viewer, "-nowindow", SI], stdin=subprocess.PIPE,
                        stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                        universal_newlines=True)
out, _ = proc.communicate("""resize 320 240
stream f.bin raw
event key s 2
event key Tab 0
answer 200 150
event key s 2
answer
event bad
quit
""", timeout=120)
assert proc.returncode == 0, out
lines = [line for line, _ in records("f.bin")]
assert lines == [raw, "P Input new window width height\t320 240",
                 "F raw 200 150 %d" % (200 * 150 * 3),
                 "P Input new window width height\t200 150", "N"], lines
assert "syntax: event" in out, out

# the names of the commands, for whoever completes one being typed
# (the line may have something before it: where commands are typed with
# no line editor, as on Windows, the prompt, which ends no line)
printed = run("commands\nquit\n", "g")
listed = [line[line.index("commands:"):] for line in printed.split("\n")
          if "commands:" in line]
assert len(listed) == 1 and len(listed[0].split()) > 100, printed[-600:]
assert {"stream", "event", "draft", "commands", "rotate", "load_config",
        "load_config_last"} <= set(listed[0].split())

# Of a large configuration a dragged view is drawn from the atoms known
# to be seen only, and whole again when the button is let go: that
# picture is the one drawn with "draft off", byte for byte.
cells = 37                               # 101,306 atoms: drafts from 100,000
with open("big.xyz", "w", newline="\n") as f:
    f.write('%d\nLattice="%g 0 0 0 %g 0 0 0 %g" Properties=species:S:1:pos:R:3\n'
            % (2 * cells ** 3, 2.87 * cells, 2.87 * cells, 2.87 * cells))
    for i in range(cells):
        for j in range(cells):
            f.write("".join("Fe %.3f %.3f %.3f\nFe %.3f %.3f %.3f\n"
                            % (2.87 * i, 2.87 * j, 2.87 * k, 2.87 * (i + .5),
                               2.87 * (j + .5), 2.87 * (k + .5)) for k in range(cells)))
drag = "".join("event mouse 0 %d %d 1 1 0\n" % (100 + 4 * i, 100 + i) for i in range(1, 13))
SI = "big.xyz"
for name, first in (("on", ""), ("off", "draft off\n")):
    run("resize 320 240\n" + first + "stream %s.bin raw\nevent mouse 1 100 100 1 1 0\n" % name
        + drag + "event mouse 2 148 112 1 0 0\nquit\n", name)
on, off = records("on.bin"), records("off.bin")
kinds = lambda got: "".join(line[0] for line, _ in got)
assert kinds(off) == "FN" + "F" * 12 + "N", kinds(off)
assert kinds(on) == "FN" + "F" * 12 + "F", kinds(on)
assert on[-1][1] == off[-2][1], "let go, the picture is the whole one"
assert on[2][1] != on[0][1]

# The wheel and the commands that turn the view (the keys for them too)
# give drafts as well; there is no button to let go, so the whole
# picture follows by itself once the view has rested.
moves = ("event wheel 160 120 1 0\nevent wheel 160 120 1 0\nrotate 1 0.05\n"
         "event key Left 0\ntranslate 0 0.01\nadvance 0.01\n")
for name, first in (("won", ""), ("woff", "draft off\n")):
    run("resize 320 240\n" + first + "stream %s.bin raw\n" % name + moves
        + "pause 1.5\nstream off\nquit\n", name)
won, woff = records("won.bin"), records("woff.bin")
assert kinds(woff) == "F" * 7, kinds(woff)
assert kinds(won) == "F" * 8, kinds(won)
assert won[-1][1] == woff[-1][1], "at rest, the picture is the whole one"

# While there is nothing to do, the viewer looks from the other sides
# (for the drafts of the drag that may come). An atom picked after that
# is the one under the pointer in the picture on show, as without drafts.
click = ("event mouse 1 160 120 1 1 0 1000\nevent mouse 2 160 120 1 0 0 1050\n"
         "event mouse 1 160 120 1 1 0 1100\nevent mouse 2 160 120 1 0 0 1150\n")
picked = []
for name, first in (("pon", ""), ("poff", "draft off\n")):
    said = run("resize 320 240\n" + first + "pause 2.5\n" + click + "quit\n", name)
    picked.append([line for line in said.split("\n") if " atom (0-" in line])
assert picked[0] and picked[0] == picked[1], picked

# "u" sets the view upright again from as far off as it was: after any
# turning, in perspective or not, zoomed or not, the picture is the one
# before the turning (it used to jump nearer or further).
SI = os.path.join(tests, "si.xyz")
for name, first in (("u1", ""), ("u2", "toggle_parallel_projection\n"),
                    ("u3", "toggle_parallel_projection\nevent wheel 160 120 1 0\n"
                           "event wheel 160 120 1 0\n")):
    run("resize 320 240\n" + first + "stream %s.bin raw\nrotate 1 0.3\nrotate 0 0.2\n"
        "event key u 0\nrotate 2 0.4\nrotate 1 -0.7\nviewframe_upright\nquit\n" % name, name)
    got = [body for line, body in records(name + ".bin") if line.startswith("F")]
    assert len(got) == 7, len(got)
    assert got[1] != got[0] and got[5] != got[0]
    assert got[3] == got[0], name + ": upright after turning is the view before it"
    assert got[6] == got[0], name

print("stream test passed")
