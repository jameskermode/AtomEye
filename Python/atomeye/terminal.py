"""The viewer in a text terminal: ``atomeye --tty file``.

For a quick look where there is a terminal and nothing else, an ssh
session above all: the viewer draws offscreen (atomeye.viewport) and the
picture is shown in the terminal, with the mouse and the keyboard of the
terminal going back to it as events.

How the picture is shown (``--tty=<how>``; chosen by itself otherwise):

``blocks``  each character cell is two pixels, the upper half block in
            two colours. Works in any terminal with colours, and through
            tmux and screen.
``kitty``   the picture itself, by the kitty graphics protocol (kitty,
            Ghostty, WezTerm, Konsole).
``iterm``   the picture itself, as an iTerm2 inline image (iTerm2,
            WezTerm, VS Code's terminal).

Drag with the left button to turn the view, with the right to move in
and out, Ctrl-drag to shift it, Alt-drag to move the atoms through the
periodic cell (the viewer's Shift-drag: a terminal keeps Shift with the
mouse for selecting text); the wheel moves in and out; a double
click or a right click on an atom says what it is; the keys are
AtomEye's (F1 lists them in a window, not here). q or Ctrl-C leaves.

Where there is no dragging, on a screen that is touched (Blink on an
iPad sends a swipe as the wheel), the backslash has swipes turn the
view, up and down and sideways, and the backslash again has them move
in and out as before; with ATOMEYE_TTY_SWIPE set it starts that way.
The arrow keys turn the view too.

` (the backtick) asks for a command on the last line, as at AtomEye's
prompt: "load_config other.xyz", "rotate 1 0.2". Tab completes its
name, or shows the names it could be; Esc or the backtick again gives
it up, and the backtick also puts away what the viewer has said.

What the viewer says in answer (an atom's properties, a distance, an
error) is shown over the foot of the picture, as many lines as it is,
until the next key or click.
"""
import base64
import collections
import os
import re
import select
import shutil
import signal
import struct
import sys
import time
import zlib

from . import viewport

ESC = "\x1b"
# what the terminal sends for the keys that are not characters, as the
# names of X key symbols
KEYS = {
    "[A": "Up", "[B": "Down", "[C": "Right", "[D": "Left",
    "[H": "Home", "[F": "End", "OH": "Home", "OF": "End",
    "[1~": "Home", "[2~": "Insert", "[3~": "Delete", "[4~": "End",
    "[5~": "Prior", "[6~": "Next", "[7~": "Home", "[8~": "End",
    "OP": "F1", "OQ": "F2", "OR": "F3", "OS": "F4",
    "[11~": "F1", "[12~": "F2", "[13~": "F3", "[14~": "F4", "[15~": "F5",
    "[17~": "F6", "[18~": "F7", "[19~": "F8", "[20~": "F9", "[21~": "F10",
    "[23~": "F11", "[24~": "F12", "[Z": "Tab",
}
# the characters a US keyboard gives with Shift, and the key they are on
SHIFTED = dict(zip('~!@#$%^&*()_+{}|:"<>?', "`1234567890-=[]\\;',./"))
SHIFT, CONTROL, ALT = 1, 2, 4
# Small atoms and bonds, so that a structure can be made out in a
# picture this small, if there are not too many atoms: bonds take
# several times as long to draw as atoms, and of a large configuration
# small atoms show a haze of those behind (and twenty times as many are
# then in sight, which is what the drafts of a drag are drawn from).
STARTUP = ("change_atom_r_ratio -2", "toggle_bond_mode")
STARTUP_UP_TO = 20000
# a picture shown as itself (kitty, iTerm2) is at most this wide while the
# view moves, and of the terminal's own pixels once it has rested
# a step of the wheel turns the view this far (in units of pi) when
# swipes turn it
SWIPE_TURN = 0.02
MOVING_WIDTH = 800
RESTED = 0.4


def for_viewer(button, modifiers):
    """The modifiers the viewer is told for a mouse event. Terminals keep
    Shift with the mouse for themselves (it selects text, whatever the
    program in them has asked for), so the viewer's Shift-drag, which
    moves the atoms through the periodic cell, is done with Alt here:
    Alt with the left button is Shift to the viewer."""
    if button == 1 and modifiers & ALT:
        return (modifiers & ~ALT) | SHIFT
    return modifiers


def as_typed(events):
    """The characters of keys that were read as events, for a line that
    is being typed: what came in one piece with the key that began it."""
    unshifted = {v: k for k, v in SHIFTED.items()}
    named = {"Tab": "\t", "Return": "\r", "space": " ", "BackSpace": "\x7f",
             "Escape": "\x1b"}
    out = ""
    for event in events:
        if event[0] != "key" or event[2] & ~SHIFT:
            continue
        if event[1] in named:
            out += named[event[1]]
        elif isinstance(event[1], int):
            c = chr(event[1])
            out += c if not event[2] else unshifted.get(c, c.upper())
    return out.encode()


def complete(typed, names):
    """What a command being typed becomes when Tab is pressed, and the
    names it could still be if that is more than one."""
    if " " in typed.lstrip():
        return typed, []
    word = typed.strip()
    fits = sorted(n for n in names if n.startswith(word))
    if not fits:
        return typed, []
    if len(fits) == 1:
        return fits[0] + " ", []
    return os.path.commonprefix(fits), fits


def how_to_show(asked=None, environ=os.environ):
    """blocks, kitty or iterm: what was asked for, or what this terminal
    is known to do."""
    if asked:
        if asked not in ("blocks", "kitty", "iterm"):
            raise SystemExit("--tty=%s: blocks, kitty or iterm" % asked)
        return asked
    # (tmux and screen pass pictures on only if set up to: blocks there)
    if environ.get("TMUX") or environ.get("STY"):
        return "blocks"
    program = environ.get("TERM_PROGRAM", "")
    if environ.get("KITTY_WINDOW_ID") or environ.get("TERM") == "xterm-kitty" \
            or program in ("ghostty", "WezTerm"):
        return "kitty"
    # (LC_TERMINAL is what iTerm2 sets so as to be known through ssh)
    if program == "iTerm.app" or environ.get("LC_TERMINAL") == "iTerm2":
        return "iterm"
    return "blocks"


def colours(environ=os.environ):
    """24 if the terminal shows any colour, 8 for the 256 of xterm."""
    if environ.get("COLORTERM", "").lower() in ("truecolor", "24bit"):
        return 24
    return 8 if "256" in environ.get("TERM", "") else 24


def says_utf8(environ=os.environ):
    """Whether the locale says the terminal reads UTF-8 (the first of
    the three that is set, as the C library takes them)."""
    for name in ("LC_ALL", "LC_CTYPE", "LANG"):
        if environ.get(name):
            return "utf8" in environ[name].lower().replace("-", "")
    return False


def _code(r, g, b, depth):
    if depth == 24:
        return "2;%d;%d;%d" % (r, g, b)
    if r == g == b:
        # (the ramp of greys is finer than the cube's diagonal)
        return "5;%d" % (16 if r < 8 else 231 if r > 248 else 232 + (r - 8) * 24 // 240)
    return "5;%d" % (16 + 36 * (r * 6 // 256) + 6 * (g * 6 // 256) + b * 6 // 256)


# a half block is the mean of this many pixels each way: lines a pixel
# wide (the cell, the bonds) come out thin and grey, not thick and black
FINE = 4


# What is written for a cell in 24-bit colour, with every number three
# digits long: the colour of the upper half, of the lower, the block.
_CELL = b"\x1b[38;2;000;000;000m\x1b[48;2;000;000;000m\xe2\x96\x80"
_DIGITS = (7, 11, 15, 26, 30, 34)     # where the six numbers begin


def blocks(raw, columns, rows, depth=24, before=None, fine=FINE, plain=False):
    """What draws a raw picture (R, G, B a pixel) of fine * columns x
    2 * fine * rows pixels as half blocks, each the mean of the pixels
    it covers (bytes, to be written as they are), and those means, to
    pass as "before" with the next picture: rows that are the same are
    left as they are on the screen. "plain" is for a terminal that
    does not read UTF-8 and so has no half block: a space for a cell,
    of the colour of both its halves."""
    import numpy
    pixels = numpy.frombuffer(raw, numpy.uint8, 6 * fine * fine * columns * rows)
    # (the means as sums of slices: numpy's own sum over the two short
    # axes took seven times as long, 19 ms for 200x60 cells)
    wide = pixels.reshape(2 * fine * rows, columns, 3 * fine).astype(numpy.uint16)
    across = wide[:, :, 0:3].copy()
    for k in range(1, fine):
        across += wide[:, :, 3 * k:3 * k + 3]
    across = across.reshape(2 * rows, fine, columns, 3)
    down = across[:, 0].copy()
    for k in range(1, fine):
        down += across[:, k]
    cells = (down // (fine * fine)).astype(numpy.uint8).reshape(rows, 2, columns, 3)
    if before is not None and before.shape == cells.shape:
        changed = (cells != before).any(axis=(1, 2, 3)).nonzero()[0]
    else:
        changed = numpy.arange(rows)
    if not len(changed):
        return b"", cells
    if depth != 24 or plain:
        return _blocks_one_by_one(cells, changed.tolist(), columns, depth, plain), cells
    # All the cells of the rows that changed at once: the text of each
    # with its numbers put in, and of that only what is needed kept: a
    # colour that is not the last cell's, and no noughts before a number.
    # (Cell by cell in Python this took 30 ms for 200x60, as long as the
    # picture took to draw.)
    now = cells[changed]                               # (n, 2, columns, 3)
    colour = now.transpose(0, 2, 1, 3).reshape(len(changed), columns, 6)
    text = numpy.empty((len(changed), columns, len(_CELL)), numpy.uint8)
    text[:] = numpy.frombuffer(_CELL, numpy.uint8)
    keep = numpy.ones(text.shape, bool)
    for k, at in enumerate(_DIGITS):
        value = colour[:, :, k]
        text[:, :, at] = value // 100 + 48
        text[:, :, at + 1] = value // 10 % 10 + 48
        text[:, :, at + 2] = value % 10 + 48
        keep[:, :, at] = value >= 100
        keep[:, :, at + 1] = value >= 10
    same = numpy.zeros((len(changed), columns, 2), bool)
    same[:, 1:, 0] = (colour[:, 1:, :3] == colour[:, :-1, :3]).all(axis=2)
    same[:, 1:, 1] = (colour[:, 1:, 3:] == colour[:, :-1, 3:]).all(axis=2)
    keep[:, :, :19] &= ~same[:, :, :1]
    keep[:, :, 19:38] &= ~same[:, :, 1:]
    out = []
    for n, row in enumerate(changed.tolist()):
        out.append(b"\x1b[%d;1H" % (row + 1))
        out.append(text[n][keep[n]].tobytes())
        out.append(b"\x1b[0m")
    return b"".join(out), cells


def _blocks_one_by_one(cells, changed, columns, depth, plain=False):
    """The same for the 256 colours of xterm, or in spaces alone, a
    cell at a time."""
    text = []
    for row in changed:
        upper, lower = cells[row].tolist()
        out, ink, paper = ["%s[%d;1H" % (ESC, row + 1)], None, None
        for column in range(columns):
            top, bottom = upper[column], lower[column]
            if plain:
                both = tuple((a + b) // 2 for a, b in zip(top, bottom))
                if both != paper:
                    out.append("%s[48;%sm" % (ESC, _code(*both, depth)))
                paper = both
                out.append(" ")
                continue
            if top != ink:
                out.append("%s[38;%sm" % (ESC, _code(*top, depth)))
            if bottom != paper:
                out.append("%s[48;%sm" % (ESC, _code(*bottom, depth)))
            ink, paper = top, bottom
            out.append("\u2580")
        out.append("%s[0m" % ESC)
        text.append("".join(out))
    return "".join(text).encode("utf-8")


def panel(lines, columns, rows):
    """The text that writes lines over the foot of the picture's rows,
    the last of them on the last row, each across the whole width."""
    out = []
    for i, line in enumerate(lines):
        line = line.replace("\t", " ")[:columns - 2]
        out.append("%s[%d;1H%s[0;38;5;255;48;5;236m %s%s[0m" % (
            ESC, rows - len(lines) + 1 + i, ESC, line.ljust(columns - 1), ESC))
    return "".join(out).encode("utf-8")


def kitty(raw, width, height, columns, rows, image=1, drop=0):
    """What shows a raw picture (R, G, B a pixel) over columns x rows
    cells by the kitty graphics protocol, as the image numbered
    "image", in place of the one that had that number. The pixels are
    sent deflated, quickly: making a PNG of them took five times as
    long as drawing them.

    Each picture is given the other number of two than the last, and
    the last is taken away ("drop") when the new one is there: sent
    under the same number, the terminal takes the old picture away
    when the new one begins to arrive and shows nothing until all of
    it has, which on a slow line or a busy machine is a flash of blank
    now and then."""
    data = base64.b64encode(zlib.compress(raw, 1))
    out = [b"\x1b[H"]
    for at in range(0, max(1, len(data)), 4096):
        # (z: under what is written over it, the background of that too)
        control = (b"a=T,f=24,o=z,s=%d,v=%d,i=%d,p=1,q=2,C=1,z=-1073741825,c=%d,r=%d,"
                   % (width, height, image, columns, rows) if at == 0 else b"")
        out.append(b"\x1b_G%sm=%d;%s\x1b\\" % (control, at + 4096 < len(data),
                                                 data[at:at + 4096]))
    if drop:
        out.append(b"\x1b_Ga=d,d=I,i=%d,q=2\x1b\\" % drop)
    return b"".join(out)


def iterm(picture, columns, rows):
    """What shows a PNG or JPEG over columns x rows cells as an iTerm2
    inline image."""
    return b"\x1b[H\x1b]1337;File=inline=1;size=%d;width=%d;height=%d;preserveAspectRatio=0:%s\a" % (
        len(picture), columns, rows, base64.b64encode(picture))


def parse(data):
    """What the terminal sent, as [(kind, ...)] and the bytes left over
    (the start of something not all here yet):

    ("key", name or number of the key symbol, modifiers)
    ("mouse", kind, column, row, button, buttons, modifiers)   from 1
    ("wheel", column, row, direction, modifiers, sideways)
    ("quit",)
    """
    out, at = [], 0
    while at < len(data):
        c = data[at]
        if c == 3:
            out.append(("quit",))
            at += 1
        elif c == 27 and data[at + 1:at + 3] == b"[<":
            # the mouse, as xterm's SGR mode reports it
            end = at + 3
            while end < len(data) and data[end] not in b"Mm":
                end += 1
            if end == len(data):
                break
            try:
                b, x, y = (int(v) for v in data[at + 3:end].split(b";"))
            except ValueError:
                at = end + 1
                continue
            modifiers = (SHIFT if b & 4 else 0) | (ALT if b & 8 else 0) | \
                (CONTROL if b & 16 else 0)
            if b & 64:
                # (up, down; and sideways, which a finger on a screen
                # sends too: left, right)
                out.append(("wheel", x, y, 1 if not b & 1 else -1, modifiers,
                            bool(b & 2)))
            else:
                button = (1, 2, 3)[b & 3] if b & 3 < 3 else 1
                held = {1: 1, 2: 4, 3: 2}[button]
                if b & 32:
                    out.append(("mouse", 0, x, y, button, held, modifiers))
                elif data[end:end + 1] == b"M":
                    out.append(("mouse", 1, x, y, button, held, modifiers))
                else:
                    out.append(("mouse", 2, x, y, button, 0, modifiers))
            at = end + 1
        elif c == 27 and data[at + 1:at + 2] in (b"[", b"O"):
            end = at + 2
            while end < len(data) and not 64 <= data[end] <= 126:
                end += 1
            if end == len(data):
                break
            text = data[at + 1:end + 1].decode("ascii", "replace")
            modifiers = 0
            if ";" in text:
                # ("1;5A": the arrow with Control)
                head, tail = text[:-1].split(";", 1)
                try:
                    held = int(tail) - 1
                except ValueError:
                    held = 0
                modifiers = (SHIFT if held & 1 else 0) | (ALT if held & 2 else 0) | \
                    (CONTROL if held & 4 else 0)
                text = (head if head not in ("[1", "O1") else head[0]) + text[-1]
            if text == "[Z":
                modifiers |= SHIFT
            if text in KEYS:
                out.append(("key", KEYS[text], modifiers))
            at = end + 1
        elif c == 27 and at + 1 < len(data) and data[at + 1] != 27:
            # Alt and a character
            for kind, key, modifiers in _character(data[at + 1]):
                out.append((kind, key, modifiers | ALT))
            at += 2
        elif c == 27:
            if at + 1 == len(data):
                # (by itself, or the start of something: the caller
                # knows by whether more comes)
                break
            out.append(("key", "Escape", 0))
            at += 1
        else:
            out.extend(_character(c))
            at += 1
    return out, data[at:]


def _character(c):
    if c in (9, 13, 10):
        return [("key", "Tab" if c == 9 else "Return", 0)]
    if c in (8, 127):
        return [("key", "BackSpace", 0)]
    if c == 32:
        return [("key", "space", 0)]
    if 1 <= c <= 26:
        return [("key", 96 + c, CONTROL)]
    if 33 <= c <= 126:
        text = chr(c)
        if text.isalpha() and text.isupper():
            return [("key", ord(text.lower()), SHIFT)]
        if text in SHIFTED:
            return [("key", ord(SHIFTED[text]), SHIFT)]
        return [("key", c, 0)]
    return []


class Terminal:
    """The terminal put into the state the viewer needs, and back."""

    def __init__(self, fd_in, out):
        import termios
        import tty
        self.fd, self.out = fd_in, out
        self._saved = termios.tcgetattr(fd_in)
        tty.setraw(fd_in)
        # the other screen, no cursor, the mouse reported while a button
        # is down and in the form that has no limit on the column
        self.write("%s[?1049h%s[?25l" % (ESC, ESC))
        # Half blocks are UTF-8. Where the locale does not say that the
        # terminal reads it (it may all the same: the locale of another
        # machine), the terminal is asked, then asked to (xterm and the
        # Linux console do, for "ESC % G"), and failing that the picture
        # is made of spaces.
        self.utf8, self._asked = True, False
        if not says_utf8():
            self.utf8 = self.reads_utf8()
            if self.utf8 is False:
                self.write(ESC + "%G")
                self.utf8 = self._asked = bool(self.reads_utf8())
            self.utf8 = self.utf8 is not False
        self.write("%s[?1000h%s[?1002h%s[?1006h%s[2J" % ((ESC,) * 4))

    def reads_utf8(self, wait=0.3):
        """Whether an e with an acute accent in UTF-8 moves the cursor
        on by one column (not two: one for each byte); None if the
        terminal does not say where its cursor is."""
        self.write("\r\u00e9%s[6n\r%s[K" % (ESC, ESC))
        reply, end = b"", time.monotonic() + wait
        while time.monotonic() < end:
            if select.select([self.fd], [], [], max(0, end - time.monotonic()))[0]:
                reply += os.read(self.fd, 64)
                found = re.search(rb"\x1b\[\d+;(\d+)R", reply)
                if found:
                    return int(found.group(1)) == 2
        return None

    def write(self, text):
        self.out.write(text.encode("utf-8") if isinstance(text, str) else text)
        self.out.flush()

    def size(self):
        """columns, rows, and the pixels of the whole if it says"""
        import fcntl
        import termios
        try:
            rows, columns, x, y = struct.unpack(
                "HHHH", fcntl.ioctl(self.fd, termios.TIOCGWINSZ, b"\0" * 8))
        except OSError:
            rows = columns = x = y = 0
        if not rows or not columns:
            columns, rows = shutil.get_terminal_size((80, 24))
        return columns, rows, x, y

    def close(self):
        import termios
        self.write("%s[?1006l%s[?1002l%s[?1000l%s[0m%s[?25h%s[?1049l%s"
                   % ((ESC,) * 6 + (ESC + "%@" if self._asked else "",)))
        termios.tcsetattr(self.fd, termios.TCSADRAIN, self._saved)


def run(path, how=None, stdin=None, stdout=None):
    """Show the file in the terminal until q or Ctrl-C; returns the
    status to leave with."""
    why = viewport.available()
    if why:
        print("atomeye --tty: " + why, file=sys.stderr)
        return 1
    stdin = stdin or sys.stdin
    stdout = stdout or sys.stdout.buffer
    if not stdin.isatty():
        print("atomeye --tty: this needs a terminal", file=sys.stderr)
        return 1
    how = how_to_show(how)
    depth = colours()
    frame = 0
    # ("ase:file" and "ase+format:file" are read with ASE, as by the viewer)
    reader, name = viewport.through_ase(path)
    if not os.path.exists(name) and ":" in name:
        name, _, number = name.rpartition(":")
        frame = int(number) if number.isdigit() else 0
    if not os.path.isfile(name):
        print("atomeye --tty: %s: no such file" % name, file=sys.stderr)
        return 1

    terminal = Terminal(stdin.fileno(), stdout)
    session = None
    resized = [False]
    previous = signal.signal(signal.SIGWINCH, lambda *_: resized.__setitem__(0, True))
    status, said = "", ""
    # (the last things the viewer said: if it ends by itself, they say
    # why, and the screen they were shown on is gone)
    lately = collections.deque(maxlen=12)
    try:
        def layout():
            """columns and rows of the picture, its size in pixels, and
            the size it is drawn at while the view moves: a picture of
            the terminal's own pixels takes four times as long to draw
            and to send as one of half as many each way, which the
            terminal spreads over the same cells"""
            columns, rows, x, y = terminal.size()
            rows = max(2, rows - 1)   # (the last line says things)
            if how == "blocks":
                size = (FINE * columns, 2 * FINE * rows)
                return columns, rows, size, size
            if x and y:
                width, height = x, y * rows // (rows + 1)
            else:
                width, height = 10 * columns, 20 * rows
            scale = min(1.0, 1600.0 / width, 1200.0 / height)
            whole = (int(width * scale) & ~1, int(height * scale) & ~1)
            scale = min(1.0, MOVING_WIDTH / whole[0])
            return columns, rows, whole, (int(whole[0] * scale) & ~1,
                                          int(whole[1] * scale) & ~1)

        columns, rows, whole, moving = layout()
        width, height = whole
        touched = time.monotonic()
        session = viewport.Session(
            name, width, height,
            format={"blocks": "raw", "kitty": "raw", "iterm": "jpg=85"}[how],
            reader=reader)
        # (the names of the commands, for Tab at the command prompt)
        session.send("commands")
        bonds, names = None, []
        if frame:
            session.send("load_config %s%s:%d" % (reader, os.path.basename(name), frame))
        shown, held, last_line = None, b"", None
        pending_escape = 0.0

        def say(text):
            nonlocal last_line
            text = text.replace("\t", " ")[:max(1, columns - 1)]
            if text != last_line:
                terminal.write("%s[%d;1H%s[0m%s[K%s" % (ESC, rows + 1, ESC, ESC, text))
                last_line = text

        def ask(question, offered, ahead=b""):
            """A line typed at the foot of the screen: the answer to a
            question, or with no question a command; "ahead" is what
            of it has been read already"""
            nonlocal last_line
            typed = ""
            offered_names = [False]
            while True:
                last_line = None
                say(("%s [%s]: %s" % (question, offered, typed)) if question
                    else "command: " + typed)
                if ahead:
                    c, ahead = ahead[:1], ahead[1:]
                else:
                    c = os.read(terminal.fd, 1)
                if c in (b"\r", b"\n", b""):
                    return typed or offered
                if c in (b"\x03", b"\x1b") or (c == b"`" and not question):
                    # (the backtick that opened the command line closes it)
                    return offered
                if c == b"\t" and not question:
                    # (the names it could be, over the foot of the picture)
                    typed, fits = complete(typed, names)
                    if fits:
                        wide = max(len(n) for n in fits) + 2
                        across = max(1, (columns - 2) // wide)
                        table = ["".join(n.ljust(wide) for n in fits[i:i + across])
                                 for i in range(0, len(fits), across)]
                        terminal.write(panel(table[:max(1, rows - 2)], columns, rows))
                        offered_names[0] = True
                elif c in (b"\x7f", b"\x08"):
                    typed = typed[:-1]
                elif 32 <= c[0] < 127:
                    typed += c.decode()

        def cell(column, row):
            return (min(width - 1, int((column - 0.5) * width / columns)),
                    min(height - 1, int((row - 0.5) * height / rows)))

        # What the viewer says in one go (the lines of an answer come
        # together), and whether it is on show over the picture
        burst, burst_at, over, picture, loaded = [], 0.0, [], None, False
        frame_log = (open(os.environ["ATOMEYE_TTY_LOG"], "a")
                     if os.environ.get("ATOMEYE_TTY_LOG") else None)
        move, awaiting = None, 0.0
        # (a screen that is touched, as of Blink on an iPad, sends a swipe
        # as the wheel and has no drag: the backslash has swipes turn
        # the view, and ATOMEYE_TTY_SWIPE starts that way)
        swipes, turn = bool(os.environ.get("ATOMEYE_TTY_SWIPE")), [0.0, 0.0]
        wipe = False
        image, image_size = 1, None     # (of the kitty protocol: see kitty())
        starting = time.monotonic() + 60     # until the atoms are counted
        settled = True

        def paint():
            """The picture that came last, and what is written over it"""
            nonlocal shown, last_line, wipe, image, image_size
            if picture is None:
                return
            body, wide, high = picture
            clear = b""
            if wipe and how != "blocks":
                # (what was written over a picture shown as itself stays
                # when the picture is sent again: the lines are cleared)
                clear = b"".join(b"\x1b[%d;1H\x1b[0m\x1b[2K" % (row + 1)
                                 for row in range(rows))
            wipe = False
            if how == "blocks":
                text, shown = blocks(body, columns, rows, depth, shown,
                                     plain=not terminal.utf8)
            elif how == "kitty":
                drop, image = (image if image_size else 0), 3 - image
                image_size = (wide, high)
                text = kitty(body, wide, high, columns, rows, image, drop)
            else:
                text = iterm(body, columns, rows)
            terminal.write(clear + text + panel(over, columns, rows))
            if frame_log:
                # (for tools/bench_frames.py: when, and how much was written)
                frame_log.write("%.6f %d\n" % (time.monotonic(), len(text)))
                frame_log.flush()
            if over:
                shown = None    # (those rows are not the picture's now)
            if how != "blocks":
                last_line = None
                say(said or hint)

        def heard(text):
            """A line the viewer printed"""
            nonlocal burst, burst_at, settled, said, bonds, names, starting
            if "commands:" in text:
                names = text[text.index("commands:"):].split()[1:]
                return
            if bonds is None and "atom-atom list:" in text:
                count = re.search(r"atom-atom list: (\d+) entries", text)
                if count:
                    bonds = int(count.group(1)) <= STARTUP_UP_TO
                    if bonds:
                        session.send(*STARTUP)
                    # (what the viewer says to that is not for showing)
                    starting = time.monotonic() + 1.5
            now = time.monotonic()
            if now - burst_at > 0.4:
                burst = []
            burst_at = now
            if text.strip() in ("error", "quit"):
                return
            if text.strip():
                lately.append(text.rstrip())
            burst.append(text.rstrip())
            settled = False
            if text.strip() and now > starting:
                said = text.strip()
                say(said)

        def settle():
            """The viewer has said its piece: more than a line of it is
            shown over the foot of the picture"""
            nonlocal over, settled
            settled = True
            tail = burst[:]
            while tail and not tail[-1].strip():
                tail.pop()
            while tail and not tail[0].strip():
                tail.pop(0)
            # (reading a configuration says a page of things: not those,
            # nor the last line of them, which says nothing of use)
            if len(tail) > 30 or burst_at < starting:
                say(hint)
            if not loaded or len(tail) < 2 or len(tail) > 30 or burst_at < starting:
                return
            if len(tail) < len(over):
                shown_all()
            over = tail[-max(2, min(rows - 2, 16)):]
            paint()

        def shown_all():
            """What is on the screen is not the picture any more: all of
            it is to be drawn again, over whatever was written there"""
            nonlocal shown, wipe
            shown = None
            wipe = True

        hint = ("%s   drag: turn   wheel: in and out   `: command   q: leave"
                % os.path.basename(name))
        if how == "blocks" and not terminal.utf8:
            hint = "coarse (the terminal does not read UTF-8)   %s" % hint
        say(hint)
        running = True
        while running:
            if resized[0]:
                resized[0] = False
                columns, rows, whole, moving = layout()
                width, height = whole
                shown = last_line = picture = None
                over = []
                terminal.write("%s[2J" % ESC)
                session.send("resize %d %d" % (width, height))
            ready, _, _ = select.select([terminal.fd], [], [], 0.02)
            if ready:
                held += os.read(terminal.fd, 4096)
                pending_escape = time.monotonic()
            events, held = parse(held)
            if held == b"\x1b" and time.monotonic() - pending_escape > 0.05:
                events, held = [("key", "Escape", 0)], b""
            lines = []
            if events:
                touched = time.monotonic()
                if (width, height) != moving:
                    # the view is about to move: the smaller picture
                    width, height = moving
                    lines.append("resize %d %d" % moving)
            elif ((width, height) != whole and not move and not awaiting
                  and time.monotonic() - touched > RESTED):
                # it has rested: the terminal's own pixels
                width, height = whole
                session.send("resize %d %d" % whole)
            hidden = False
            if over and any(e[0] == "key" or (e[0] == "mouse" and e[1] == 1) for e in events):
                # read: the picture has its foot back
                over, burst = [], []
                shown_all()
                paint()
                hidden = events[0] == ("key", 96, 0)
            for number, event in enumerate(events):
                ms = int(time.monotonic() * 1000)
                if event[0] == "quit":
                    running = False
                elif event == ("key", 96, 0) and hidden:
                    # (the backtick that put away what the viewer had
                    # said does not ask for a command as well)
                    hidden = False
                elif event == ("key", 96, 0):
                    # (what was typed straight after it is of the command)
                    typed = ask("", "", as_typed(events[number + 1:]))
                    del events[number + 1:]
                    last_line = None
                    say(said)
                    shown_all()     # (names may have been written over it)
                    paint()
                    if typed.strip():
                        lines.append(typed.strip())
                elif event == ("key", 92, 0):
                    # the backslash: whether swipes turn the view
                    swipes = not swipes
                    last_line = None
                    say("swipes turn the view (\\ again: they move in and out)" if swipes
                        else "swipes move in and out (\\ again: they turn the view)")
                elif event[0] == "key":
                    lines.append("event key %s %d %d" % (event[1], event[2], ms))
                elif event[0] == "wheel" and swipes:
                    # (how far, kept until the viewer has drawn the last)
                    turn[0 if not event[5] else 1] += SWIPE_TURN * event[3]
                elif event[0] == "wheel" and not event[5]:
                    x, y = cell(event[1], event[2])
                    lines.append("event wheel %d %d %d %d %d" % (x, y, event[3], event[4], ms))
                elif event[0] == "mouse":
                    x, y = cell(event[2], event[3])
                    line = "event mouse %d %d %d %d %d %d %d" % (
                        event[1], x, y, event[4], event[5],
                        for_viewer(event[4], event[6]), ms)
                    # (of positions passed through, only the last matters)
                    if event[1] == 0 and lines and lines[-1].startswith("event mouse 0 "):
                        lines[-1] = line
                    else:
                        lines.append(line)
            # While dragging, a new position waits until the viewer has
            # answered the last one, and only the latest is kept: the
            # view then follows the hand at whatever speed it can be
            # drawn, with nothing drawn that is never seen.
            if lines and lines[-1].startswith("event mouse 0 "):
                move = lines.pop()
            if lines:
                if move and not lines[-1].startswith("event mouse 0 "):
                    lines.insert(0, move)   # (where it had got to, first)
                    move = None
                session.send(*lines)
            if move and (not awaiting or time.monotonic() - awaiting > 10):
                session.send(move)
                move, awaiting = None, time.monotonic()
            if (turn[0] or turn[1]) and (not awaiting or time.monotonic() - awaiting > 10):
                session.send(*["rotate %d %.4f" % (axis, turn[axis])
                               for axis in (0, 1) if turn[axis]])
                turn, awaiting = [0.0, 0.0], time.monotonic()
            for line, body in session.read(0 if ready else 0.02):
                kind = line[:1]
                if kind in ("F", "N"):
                    awaiting = 0.0
                if kind == "F":
                    _, format, w, h = line.split()[:4]
                    if (int(w), int(h)) != (width, height):
                        continue   # (of before the window changed)
                    picture, loaded = (body, int(w), int(h)), True
                    paint()
                elif kind == "O":
                    heard(line[2:])
                elif kind == "P":
                    question, _, offered = line[2:].partition("\t")
                    session.send("answer " + ask(question, offered))
                elif kind == "X":
                    status = line[2:]
                    running = False
            if not settled and time.monotonic() - burst_at > 0.15:
                settle()
    finally:
        signal.signal(signal.SIGWINCH, previous)
        if session:
            session.close()
        terminal.close()
    if status and session and session.returncode:
        # the viewer gave up (a file it could not read, ASE missing, ...)
        print("atomeye --tty: %s:" % status, file=sys.stderr)
        for line in lately:
            print("  " + line, file=sys.stderr)
        return 1
    return 0


def main(arguments):
    """``atomeye --tty[=blocks|kitty|iterm] [ase:]file[:frame]``"""
    how = None
    if arguments and arguments[0].startswith("--tty="):
        how = arguments[0][6:]
    files = [a for a in arguments[1:] if not a.startswith("-")]
    if len(files) != 1:
        print(__doc__.strip().split("\n\n")[0] + "\n\nusage: atomeye --tty[=blocks|kitty|iterm] file[:frame]",
              file=sys.stderr)
        return 2
    return run(files[0], how)
