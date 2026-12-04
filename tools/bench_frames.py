#!/usr/bin/env python3
"""How many pictures a second a dragged view reaches, by the number of
atoms and by where it is shown: an X11 window, and a text terminal as
half blocks and by the kitty graphics protocol.

    bench_frames.py <viewer A> <file.xyz> ... [--seconds 4] [--modes x11,blocks,kitty]

The view is dragged round a circle for the given time. For each file and
mode it prints the pictures a second (from the median time between two),
the times within which 95% and all of them came, and for the terminal
what was written for a picture.

- x11 needs a display (xvfb-run for one in memory) and a viewer built
  for X11. A position is sent when the one before has been answered, as
  the browser and terminal clients do; the answer is read from the
  viewer's "stream", raw, which costs about a millisecond a picture.
- blocks and kitty run "atomeye --tty" (this source tree's, with the
  viewer given) in a pseudo-terminal of 200x60 cells and 1600x1200
  pixels, send the mouse reports of a terminal 200 times a second, and
  read everything it writes at once. What a real terminal then takes to
  draw it, and the line to it, are not in the figures.
"""
import fcntl
import math
import os
import pty
import select
import struct
import subprocess
import sys
import tempfile
import termios
import threading
import time

HERE = os.path.dirname(os.path.abspath(__file__))
COLUMNS, ROWS, WIDTH, HEIGHT = 200, 60, 1600, 1200


def circle(step, cx, cy, r):
    a = 0.12 * step
    return int(cx + r * math.cos(a)), int(cy + r * math.sin(a))


def summary(times, sizes=None):
    gaps = sorted(b - a for a, b in zip(times, times[1:]))
    if len(gaps) < 3:
        return "too few pictures (%d)" % len(times)
    median = gaps[len(gaps) // 2]
    text = "%6.1f a second   95%% within %4.0f ms   all within %4.0f ms" % (
        1 / median, 1e3 * gaps[int(0.95 * (len(gaps) - 1))], 1e3 * gaps[-1])
    if sizes:
        text += "   %5.0f kB a picture" % (sum(sizes) / len(sizes) / 1e3)
    return text


def wait_quiet(read, quiet, most=120):
    """Until nothing has come for `quiet` seconds"""
    last = start = time.time()
    while time.time() - last < quiet and time.time() - start < most:
        if read(0.1):
            last = time.time()


def x11(viewer, path, seconds):
    where = tempfile.mkdtemp(prefix="bench-")
    pipe = os.path.join(where, "pictures")
    os.mkfifo(pipe)
    fd = os.open(pipe, os.O_RDONLY | os.O_NONBLOCK)
    keep = os.open(pipe, os.O_WRONLY)
    proc = subprocess.Popen([viewer, path], stdin=subprocess.PIPE,
                            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, bufsize=0)
    held = b""

    def records(timeout):
        """The kinds of the records that have come, [F or N]"""
        nonlocal held
        got = []
        if select.select([fd], [], [], timeout)[0]:
            held += os.read(fd, 1 << 22)
        while True:
            end = held.find(b"\n")
            if end < 0:
                break
            line = held[:end].split()
            size = int(line[4]) if line and line[0] == b"F" else 0
            if len(held) < end + 1 + size:
                break
            got.append(line[0].decode() if line else "")
            held = held[end + 1 + size:]
        return got

    proc.stdin.write(b"resize 800 600\nstream %s raw\n" % pipe.encode())
    wait_quiet(records, 1.5)
    proc.stdin.write(b"event mouse 1 520 300 1 1 0\n")
    wait_quiet(records, 0.3, 5)
    times, step, end = [], 0, time.time() + seconds
    while time.time() < end:
        step += 1
        proc.stdin.write(b"event mouse 0 %d %d 1 1 0\n" % circle(step, 400, 300, 120))
        answered = []
        while not answered and time.time() < end + 20:
            answered = records(1)
        if "F" in answered:
            times.append(time.time())
    proc.stdin.write(b"quit\n")
    try:
        proc.wait(timeout=20)
    except subprocess.TimeoutExpired:
        proc.kill()
    os.close(fd)
    os.close(keep)
    os.remove(pipe)
    os.rmdir(where)
    return summary(times)


def tty(viewer, path, seconds, how):
    log = tempfile.NamedTemporaryFile(prefix="bench-", suffix=".log", delete=False)
    log.close()
    pid, fd = pty.fork()
    if pid == 0:
        os.environ.update(TERM="xterm-256color", COLORTERM="truecolor",
                          ATOMEYE_BINARY=viewer, ATOMEYE_TTY_LOG=log.name,
                          PYTHONPATH=os.path.join(HERE, "..", "Python"))
        for name in ("TMUX", "STY", "KITTY_WINDOW_ID", "TERM_PROGRAM", "LC_TERMINAL"):
            os.environ.pop(name, None)
        os.execv(sys.executable, [sys.executable, "-c", "import atomeye; atomeye.main()",
                                  "--tty=" + how, path])
    fcntl.ioctl(fd, termios.TIOCSWINSZ, struct.pack("HHHH", ROWS, COLUMNS, WIDTH, HEIGHT))
    seen = [time.time()]
    running = [True]

    def drain():
        while running[0]:
            try:
                if select.select([fd], [], [], 0.1)[0] and os.read(fd, 1 << 20):
                    seen[0] = time.time()
            except OSError:
                return
    reader = threading.Thread(target=drain, daemon=True)
    reader.start()
    start = time.time()
    while time.time() - seen[0] < 2.0 and time.time() - start < 120:
        time.sleep(0.1)
    os.write(fd, b"\x1b[<0;130;30M")
    time.sleep(0.5)
    begun = time.monotonic()
    step, end = 0, time.time() + seconds
    while time.time() < end:
        step += 1
        x, y = circle(step / 4.0, 100, 30, 16)
        os.write(fd, b"\x1b[<32;%d;%dM" % (x, y))
        time.sleep(0.005)
    ended = time.monotonic()
    os.write(fd, b"\x1b[<0;100;30m")
    time.sleep(1.0)
    os.write(fd, b"\x03")
    time.sleep(0.5)
    running[0] = False
    try:
        os.waitpid(pid, 0)
    except ChildProcessError:
        pass
    times, sizes = [], []
    with open(log.name) as f:
        for line in f:
            when, size = line.split()
            if begun <= float(when) <= ended:
                times.append(float(when))
                sizes.append(int(size))
    os.remove(log.name)
    return summary(times, sizes)


def main():
    args = sys.argv[1:]
    seconds, modes = 4.0, ["x11", "blocks", "kitty"]
    if "--seconds" in args:
        at = args.index("--seconds")
        seconds = float(args[at + 1])
        del args[at:at + 2]
    if "--modes" in args:
        at = args.index("--modes")
        modes = args[at + 1].split(",")
        del args[at:at + 2]
    if len(args) < 2:
        sys.exit(__doc__)
    viewer = os.path.abspath(args[0])
    for path in args[1:]:
        with open(path) as f:
            atoms = int(f.readline())
        for mode in modes:
            if mode == "x11" and not os.environ.get("DISPLAY"):
                result = "no display (run under xvfb-run)"
            elif mode == "x11":
                result = x11(viewer, os.path.abspath(path), seconds)
            else:
                result = tty(viewer, os.path.abspath(path), seconds, mode)
            print("%9d atoms  %-6s %s" % (atoms, mode, result), flush=True)


if __name__ == "__main__":
    main()
