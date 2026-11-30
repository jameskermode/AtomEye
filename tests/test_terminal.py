"""Test the viewer's interactive command prompt through a pseudo-terminal:
running commands, tab completion and history, with whichever line-editing
library (libedit or GNU readline) the viewer was built with.

usage: test_terminal.py <path to A binary> [libedit|readline|none]

With "none" (plain line input) completion and history are not tested.

Rendering is offscreen, so no display is needed.
"""
import os
import re
import select
import sys
import tempfile
import time

try:
    import pty
except ImportError:
    print('no pseudo-terminals on this platform, skipping')
    sys.exit(77)

binary = os.path.abspath(sys.argv[1])
line_editor = sys.argv[2] if len(sys.argv) > 2 else 'readline'
config = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'si.xyz')
out = os.path.join(tempfile.mkdtemp(), 'terminal.png')

pid, fd = pty.fork()
if pid == 0:
    os.environ['TERM'] = 'xterm'
    os.execv(binary, [binary, '-nowindow', config])

buf = b''


def read_until(pattern, timeout=20):
    """Read terminal output until it matches `pattern`."""
    global buf
    end = time.time() + timeout
    while time.time() < end:
        if re.search(pattern, buf):
            return True
        ready, _, _ = select.select([fd], [], [], 0.2)
        if ready:
            try:
                buf += os.read(fd, 65536)
            except OSError:
                break
    return bool(re.search(pattern, buf))


def send(text):
    global buf
    buf = b''
    os.write(fd, text.encode())
    time.sleep(0.3)


assert read_until(rb'> $'), 'no prompt at start: %r' % buf[-200:]

send('resize 300 200\n')
assert read_until(rb'> $'), 'no prompt after a command: %r' % buf[-200:]

send('capture_png %s\n' % out)
assert read_until(rb'image saved'), buf[-200:]
assert os.path.getsize(out) > 0
assert read_until(rb'> $')

if line_editor != 'none':
    # tab completion of a command name; libedit prints only the completed part
    send('toggle_coord\t')
    assert read_until(rb'ination_coloring', 5), 'no tab completion: %r' % buf[-200:]
    os.write(fd, b'\n')
    assert read_until(rb'> $')

    # history: the up arrow brings the last command back
    send('\x1b[A')
    assert read_until(rb'toggle_coordination_coloring', 5), 'no history: %r' % buf[-200:]
    os.write(fd, b'\x15')      # ctrl-u clears the line again

send('no_such_command\n')
assert read_until(rb'unknown command'), buf[-200:]

os.write(fd, b'quit\n')
end = time.time() + 20
status = None
while time.time() < end:
    done, status = os.waitpid(pid, os.WNOHANG)
    if done:
        break
    # keep reading: on macOS a process cannot exit until what it wrote to
    # its terminal has been read
    ready, _, _ = select.select([fd], [], [], 0.1)
    if ready:
        try:
            os.read(fd, 65536)
        except OSError:
            pass
else:
    raise AssertionError('the viewer did not exit')
assert status == 0, status
print('terminal test passed')
