#!/usr/bin/env python3
"""The viewer in a text terminal (atomeye --tty), through a
pseudo-terminal: the picture as half blocks, by the kitty graphics
protocol and as an iTerm2 inline image; the mouse and keys of the
terminal; a question asked at the foot of the screen.

    test_tty.py <source directory>

with the package on PYTHONPATH and the viewer named by ATOMEYE_BINARY.
"""
import base64
import os
import re
import select
import struct
import sys
import time

try:
    import fcntl
    import pty
    import termios
except ImportError:
    print("no pseudo-terminals on this platform, skipping")
    sys.exit(77)

from atomeye import terminal

source = os.path.abspath(sys.argv[1])
# (the viewer is also run from another directory further down)
for name in ("PYTHONPATH", "ATOMEYE_BINARY"):
    if os.environ.get(name):
        os.environ[name] = os.pathsep.join(os.path.abspath(p)
                                           for p in os.environ[name].split(os.pathsep))
SI = os.path.join(source, "tests", "si.xyz")

# -- what the terminal sends, read
got, rest = terminal.parse(b"a" b"B" b"?" b"\t" b"\x1b[A" b"\x1b[1;5C" b"\x1b[5~"
                           b"\x1bOP" b"\x13" b"\x1bx" b"\x1b[<0;10;5M" b"\x1b[<32;12;6M"
                           b"\x1b[<0;12;6m" b"\x1b[<2;3;4M" b"\x1b[<16;3;4M"
                           b"\x1b[<64;7;8M" b"\x1b[<65;7;8M" b"\x03" b"\x1b[<0;1")
assert got == [
    ("key", 97, 0), ("key", 98, terminal.SHIFT), ("key", ord("/"), terminal.SHIFT),
    ("key", "Tab", 0), ("key", "Up", 0), ("key", "Right", terminal.CONTROL),
    ("key", "Prior", 0), ("key", "F1", 0), ("key", 115, terminal.CONTROL),
    ("key", 120, terminal.ALT),
    ("mouse", 1, 10, 5, 1, 1, 0), ("mouse", 0, 12, 6, 1, 1, 0), ("mouse", 2, 12, 6, 1, 0, 0),
    ("mouse", 1, 3, 4, 3, 2, 0), ("mouse", 1, 3, 4, 1, 1, terminal.CONTROL),
    ("wheel", 7, 8, 1, 0, False), ("wheel", 7, 8, -1, 0, False), ("quit",)], got
assert terminal.parse(b"\x1b[<66;7;8M\x1b[<67;7;8M")[0] == [
    ("wheel", 7, 8, 1, 0, True), ("wheel", 7, 8, -1, 0, True)]
assert rest == b"\x1b[<0;1", rest
assert terminal.parse(b"\x1b") == ([], b"\x1b")

# -- half blocks: each the mean of what it covers; unchanged lines left
fine = terminal.FINE
picture = bytearray(3 * (2 * fine) * (4 * fine))        # 2 columns, 2 rows
for j in range(fine):                                   # the first cell's top: red
    for i in range(fine):
        picture[3 * (j * 2 * fine + i)] = 200
BLOCK = "\u2580".encode()
text, cells = terminal.blocks(bytes(picture), 2, 2)
# (of a colour that is the last cell's, nothing is said again, and no
# noughts before a number)
assert text.startswith(b"\x1b[1;1H\x1b[38;2;200;0;0m\x1b[48;2;0;0;0m" + BLOCK
                       + b"\x1b[38;2;0;0;0m" + BLOCK + b"\x1b[0m\x1b[2;1H"), text
assert text.count(BLOCK) == 4
again, _ = terminal.blocks(bytes(picture), 2, 2, before=cells)
assert again == b""
picture[-1] = 160                                        # one pixel of the last cell
changed, _ = terminal.blocks(bytes(picture), 2, 2, before=cells)
assert changed.startswith(b"\x1b[2;1H") and b"\x1b[48;2;0;0;%dm" % (160 // fine ** 2) in changed
assert changed.count(BLOCK) == 2
few = terminal.blocks(bytes(picture), 2, 2, depth=8)[0]
assert b"48;5;" in few and few.count(BLOCK) == 4
# the same picture cell by cell and all at once
import random
random.seed(1)
noise = bytes(random.choice((0, 7, 99, 100, 255)) for _ in range(3 * (5 * fine) * (2 * 3 * fine)))
fast = terminal.blocks(noise, 5, 3)[0].decode()
for row in range(3):
    for column in range(5):
        for half in (0, 1):
            mean = [sum(noise[3 * ((fine * (2 * row + half) + j) * 5 * fine + fine * column + i) + c]
                        for j in range(fine) for i in range(fine)) // fine ** 2 for c in range(3)]
            assert ("%d;2;%d;%d;%d" % ((38, 48)[half], *mean)) in fast, (row, column, half, mean)

# -- Alt with the left button is the viewer's Shift (terminals keep Shift
# with the mouse for selecting text)
assert terminal.for_viewer(1, terminal.ALT) == terminal.SHIFT
assert terminal.for_viewer(1, terminal.ALT | terminal.CONTROL) == terminal.SHIFT | terminal.CONTROL
assert terminal.for_viewer(3, terminal.ALT) == terminal.ALT
assert terminal.for_viewer(1, 0) == 0

# -- a command completed
names = ["load_config", "load_config_first", "load_script", "rotate", "resize"]
assert terminal.complete("rot", names) == ("rotate ", [])
assert terminal.complete("load_c", names) == ("load_config", ["load_config", "load_config_first"])
assert terminal.complete("r", names) == ("r", ["resize", "rotate"])
assert terminal.complete("x", names) == ("x", [])
assert terminal.complete("rotate 1", names) == ("rotate 1", [])
assert terminal.as_typed(terminal.parse(b"Load_c 1?\t\x1b[A\r")[0]) == b"Load_c 1?\t\r"

# -- which way a terminal is drawn in
assert terminal.how_to_show(None, {"TERM": "xterm-256color"}) == "blocks"
assert terminal.how_to_show(None, {"TERM": "xterm-kitty"}) == "kitty"
assert terminal.how_to_show(None, {"LC_TERMINAL": "iTerm2"}) == "iterm"
assert terminal.how_to_show(None, {"LC_TERMINAL": "iTerm2", "TMUX": "x"}) == "blocks"
assert terminal.how_to_show("kitty", {"TMUX": "x"}) == "kitty"


def session(how, columns=60, rows=20, path=SI + ":1", locale="en_GB.UTF-8"):
    pid, fd = pty.fork()
    if pid == 0:
        # (LC_ALL: with LANG alone, where the machine has no such locale,
        # Python makes LC_CTYPE C.UTF-8 for itself)
        os.environ.update(TERM="xterm-256color", COLORTERM="truecolor", LC_ALL=locale)
        for name in ("TMUX", "STY", "KITTY_WINDOW_ID", "TERM_PROGRAM", "LC_TERMINAL"):
            os.environ.pop(name, None)
        os.execv(sys.executable, [sys.executable, "-c", "import atomeye; atomeye.main()",
                                  "--tty" + ("=" + how if how else ""), path])
    fcntl.ioctl(fd, termios.TIOCSWINSZ, struct.pack("HHHH", rows, columns, 0, 0))

    def until(pattern, seconds=30):
        """What it writes up to a match, and a moment more"""
        out, end, seen = b"", time.time() + seconds, None
        while time.time() < end:
            ready, _, _ = select.select([fd], [], [], 0.05)
            if ready:
                # (when the program has ended, reading fails on Linux
                # and reads nothing on macOS)
                try:
                    more = os.read(fd, 1 << 16)
                except OSError:
                    break
                if not more:
                    break
                out += more
            elif seen and time.time() > seen:
                return out
            if not seen and re.search(pattern, out):
                seen = time.time() + 0.6
        if seen:
            return out
        raise AssertionError("%s: no %r in %r" % (how, pattern, out[-300:]))
    return pid, fd, until


for how in (None, "kitty", "iterm"):
    pid, fd, until = session(how)
    name = how or "blocks"
    picture = {"blocks": BLOCK, "kitty": rb"\x1b_Ga=T,f=24", "iterm": rb"\]1337;File=inline=1"}[name]
    first = until(picture)
    assert b"\x1b[?1049h" in first and b"\x1b[?1006h" in first, name
    if name == "blocks":
        # (the window was 80x24 when it started, 60x20 by the time it looked)
        assert first.count(BLOCK) % (60 * 19) == 0 or first.count(BLOCK) >= 60 * 19, first.count(BLOCK)
        assert len(set(re.findall(rb"\x1b\[38;2;[0-9;]*m", first))) > 20
    elif name == "kitty":
        # raw pixels, deflated, in pieces: of the size it says
        head = re.search(rb"\x1b_Ga=T,f=24,o=z,s=(\d+),v=(\d+),[^;]*c=60,r=19,m=[01];", first)
        assert head, first[:200]
        rest = first[head.start():]
        last = re.search(rb"m=0;[A-Za-z0-9+/=]*\x1b\\", rest)
        pieces = re.findall(rb"\x1b_G[^;]*;([A-Za-z0-9+/=]*)\x1b\\", rest[:last.end()])
        import zlib
        pixels = zlib.decompress(base64.b64decode(b"".join(pieces)))
        assert len(pixels) == 3 * int(head.group(1)) * int(head.group(2)), len(pixels)
    else:
        data = re.search(rb"File=inline=1;size=(\d+);width=60;height=19;[^:]*:([A-Za-z0-9+/=]*)\x07", first)
        assert data and len(base64.b64decode(data.group(2))) == int(data.group(1))
        assert base64.b64decode(data.group(2))[:3] in (b"\xff\xd8\xff", b"\x89PN")
    # a drag with the left button turns the view: it is drawn again
    os.write(fd, b"\x1b[<0;20;8M\x1b[<32;26;10M\x1b[<0;26;10m")
    until(picture)
    # a key
    os.write(fd, b"\t")
    until(picture)
    # a key that needs an argument asks at the foot of the screen, and
    # what is typed there can be corrected
    if name == "blocks":
        os.write(fd, b"\x13")
        until(rb"Input new window width height \[\d+ \d+\]: ")
        os.write(fd, b"12x\x7f")
        typed = until(rb"\]: 12x")
        assert typed.rsplit(b"]: ", 1)[1] == b"12", typed[-80:]
        os.write(fd, b"\x1b")
        # the backtick asks for a command; what the viewer says to it, an
        # atom's properties here, is shown over the foot of the picture,
        # every line of it, until the next key
        os.write(fd, b"`")
        until(rb"command: $")
        os.write(fd, b"find_atom 3\r")
        said = until(rb"force2 +=")
        lines = re.findall(rb"\x1b\[(\d+);1H\x1b\[0;38;5;255;48;5;236m ([^\x1b]*)\x1b\[0m", said)
        text = [t.decode().rstrip() for _, t in lines]
        assert any(t.startswith("3 atom (0-63): 0/Si") for t in text), text
        assert any("coordination number = 4" in t for t in text), text
        assert text[-1].startswith("( 2) force2") and int(lines[-1][0]) == 19, lines[-3:]
        assert len(text) >= 6 and [int(r) for r, _ in lines[-6:]] == list(range(14, 20))
        os.write(fd, b"\t")
        back = until(BLOCK)
        assert all(b"\x1b[%d;1H" % row in back for row in range(14, 20)), "the rows of the picture are drawn again"
        os.write(fd, b"`")
        until(rb"command: $")
        os.write(fd, b"nonsense\r")
        until(rb"unknown command")
        # Tab completes the name of a command, and shows those it could
        # be when that is more than one
        os.write(fd, b"`")
        until(rb"command: $")
        os.write(fd, b"toggle_par\t")
        until(rb"command: toggle_parallel_projection $")
        os.write(fd, b"\x1b")
        until(rb"\x1b\[20;1H")
        # (typed in one go with the backtick, as when pasted)
        os.write(fd, b"`load_c\t")
        listed = until(rb"command: load_config$")
        assert b"load_config_forward" in listed and b"load_config_last" in listed, listed[-400:]
        # the backtick again closes the command line, and the names are
        # gone: every row of the picture is drawn again
        os.write(fd, b"`")
        back = until(BLOCK)
        assert all(b"\x1b[%d;1H" % row in back for row in range(1, 20)), "all rows drawn again"
        assert b"load_config_forward" not in back.split(b"\x1b[1;1H")[-1]
        # and puts away what the viewer has said, without asking for a command
        os.write(fd, b"`find_atom 5\r")
        until(rb"force2 +=")
        os.write(fd, b"`")
        back = until(BLOCK)
        assert b"command: " not in back, back[-200:]
        # given up with Esc, nothing is sent
        os.write(fd, b"`")
        until(rb"command: $")
        os.write(fd, b"quit\x1b")
        until(rb"\x1b\[20;1H")
    if name != "blocks":
        # names written over a picture that is shown as itself are cleared
        # away before the picture is sent again
        os.write(fd, b"`load_c\t")
        until(rb"load_config_forward")
        os.write(fd, b"`")
        back = until(picture)
        cleared = back.rfind(b"\x1b[19;1H\x1b[0m\x1b[2K")
        assert cleared >= 0 and re.search(picture, back[cleared:]), back[-300:]
    if name == "blocks":
        # the backslash has swipes (the wheel, up and down and sideways)
        # turn the view; again, they move in and out
        os.write(fd, b"\\")
        until(rb"swipes turn the view")
        os.write(fd, b"\x1b[<64;20;8M\x1b[<64;20;8M\x1b[<66;20;8M")
        turned = until(BLOCK)
        os.write(fd, b"\\")
        until(rb"swipes move in and out")
    # q is the viewer's key for closing: the terminal is put back
    os.write(fd, b"q")
    last = until(rb"\x1b\[\?1049l")
    assert b"\x1b[?25h" in last and b"\x1b[?1006l" in last, name
    _, status = os.waitpid(pid, 0)
    assert status == 0, (name, status)
    os.close(fd)

# A locale that is not UTF-8: the terminal is asked whether it reads it
# all the same (where the cursor is after an e with an accent). One that
# does not, and is not made to by "ESC % G", gets spaces and no blocks;
# one that is made to gets blocks, and is put back at the end.
assert terminal.says_utf8({"LANG": "en_GB.UTF-8"}) and terminal.says_utf8({"LC_ALL": "C.utf8"})
assert not terminal.says_utf8({"LANG": "en_GB"}) and not terminal.says_utf8({})
assert not terminal.says_utf8({"LC_ALL": "en_GB", "LANG": "en_GB.UTF-8"})
for answers, plain in ((b"3", b"3"), True), ((b"3", b"2"), False), ((b"2",), False):
    pid, fd, until = session("blocks", locale="en_GB")
    out, left, end = b"", list(answers), time.time() + 20
    while left and time.time() < end:
        # (answered at once, as a terminal does: it is not waited for long)
        if select.select([fd], [], [], 0.05)[0]:
            out += os.read(fd, 1 << 16)
            if out.count(b"\x1b[6n") > len(answers) - len(left):
                os.write(fd, b"\x1b[1;" + left.pop(0) + b"R")
    assert not left, (answers, out)
    out += until(rb"coarse" if plain else BLOCK)
    assert (BLOCK not in out and re.search(rb"\x1b\[48;2;\d+;\d+;\d+m +", out)) if plain \
        else b"coarse" not in out, (answers, out[-300:])
    assert (b"\x1b%G" in out) == (len(answers) == 2), answers
    os.write(fd, b"q")
    out = until(rb"\x1b\[\?1049l")
    assert (b"\x1b%@" in out) == (answers == (b"3", b"2")), (answers, out[-80:])
    assert os.waitpid(pid, 0)[1] == 0

# Ctrl-C leaves too
pid, fd, until = session("blocks")
until(BLOCK)
os.write(fd, b"\x03")
until(rb"\x1b\[\?1049l")
assert os.waitpid(pid, 0)[1] == 0

# a file that ASE reads, asked for as the viewer is asked: "ase:file"
try:
    import ase.build
    import ase.io
except ImportError:
    print("no ASE here: ase:file not tried")
else:
    import tempfile
    where = tempfile.mkdtemp()
    ase.io.write(os.path.join(where, "POSCAR"), ase.build.bulk("Cu", cubic=True) * (2, 2, 2),
                 format="vasp")
    here = os.getcwd()
    os.chdir(where)
    pid, fd, until = session("blocks", path="ase:./POSCAR")
    # (ASE takes a moment to start: the picture of the atoms comes when
    # it has read them)
    first, tries = until(BLOCK), 0
    while len(set(re.findall(rb"\x1b\[38;2;[0-9;]*m", first))) <= 20:
        tries += 1
        assert tries < 30, "a picture of it"
        try:
            first += until(BLOCK, 2)
        except AssertionError:
            pass
    os.write(fd, b"q")
    until(rb"\x1b\[\?1049l")
    assert os.waitpid(pid, 0)[1] == 0
    os.chdir(here)

# A viewer that gives up (here the Python it converts with, which is not
# one with ASE) says why once the screen is put back, where it can be
# read, and the command fails; it had been a blank screen and status 0.
os.environ["ATOMEYE_PYTHON"] = "false"
pid, fd, until = session("blocks", path="ase:" + SI)
said = until(rb"\x1b\[\?1049l[\s\S]*conversion by ASE stopped")
assert b"the viewer has ended" in said, said[-300:]
status = os.waitpid(pid, 0)[1]
assert os.waitstatus_to_exitcode(status) == 1, status
del os.environ["ATOMEYE_PYTHON"]

print("tty test passed")
