"""Showing a viewer that runs here somewhere else, as pictures.

The viewer draws offscreen and writes each picture it draws to a pipe
(its ``stream`` command); mouse and key events come back as commands
(``event``). What crosses the network is a picture for each change of
view, which costs the same whatever the number of atoms: the alternative
to sending the configuration and drawing it at the other end.

:class:`Session` runs one viewer and hands on what it writes;
``tools/atomeye-serve`` (``atomeye --serve``) offers sessions over HTTP,
and :class:`Client` is the other end of that in Python. Only the standard
library is used.

What is handed on is a sequence of records, each a line of text and, for
a picture, its bytes after it::

    F <format> <width> <height> <bytes>   a picture (jpg or png)
    N                                     an event changed nothing
    P <question>\\t<default>               a key needs an argument: answer
                                          with the command "answer ..."
    O <text>                              a line the viewer printed
    X <text>                              the viewer has ended
"""
import collections
import http.client
import json
import os
import shutil
import subprocess
import tempfile
import threading
import time
import urllib.parse

# a picture that loses nothing is sent when the view has been still so long
STILL_AFTER = 0.35
# a session nobody reads from is ended after this long
UNREAD_FOR = 30.0


def available():
    """None if sessions can be run here, or why not."""
    if not hasattr(os, "mkfifo"):
        return "streaming the view needs named pipes, which Windows lacks"
    try:
        _binary()
    except Exception as error:
        return str(error)
    return None


def _binary():
    from . import find_binary
    return find_binary()


class Session:
    """One offscreen viewer on a file, and the records it writes.

    ``send()`` gives it commands; ``read()`` returns the records since
    the last call, waiting for one. A picture not yet read is dropped
    when a later one arrives, so a reader on a slow line gets the latest
    view and not a queue of old ones.
    """

    def __init__(self, path, width=800, height=600, format="jpg=80", binary=None):
        self.format = format
        self.lossy = not format.startswith(("png", "raw"))
        where = tempfile.mkdtemp(prefix="atomeye-view-")
        if any(c.isspace() for c in where):
            # (the name is an argument of a command: no spaces)
            shutil.rmtree(where)
            where = tempfile.mkdtemp(prefix="atomeye-view-", dir="/tmp")
        self._where = where
        pipe = os.path.join(where, "pictures")
        os.mkfifo(pipe, 0o600)
        # opened for reading before the viewer opens it for writing,
        # without waiting for that
        fd = os.open(pipe, os.O_RDONLY | os.O_NONBLOCK)
        os.set_blocking(fd, True)
        self._pictures = os.fdopen(fd, "rb")
        # (a pipe that nobody has open for writing reads as ended: this
        # keeps it from doing so before the viewer has opened it)
        self._keep = os.open(pipe, os.O_WRONLY)
        path = os.path.abspath(path)
        self._proc = subprocess.Popen(
            [binary or _binary(), "-nowindow", os.path.basename(path)],
            cwd=os.path.dirname(path), stdin=subprocess.PIPE,
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        self._lock = threading.Condition()
        self._records = collections.deque()
        self._closed = False
        self._sharp = True
        self._changed = self.read_at = time.monotonic()
        self.send("resize %d %d" % (width, height), "stream %s %s" % (pipe, format))
        for work in (self._read_pictures, self._read_output, self._watch):
            threading.Thread(target=work, daemon=True).start()

    # -- to the viewer

    def send(self, *commands):
        """Commands for the viewer, a line each."""
        text = "".join(c.replace("\r", " ").replace("\n", " ").strip() + "\n"
                       for c in commands if c.strip())
        with self._lock:
            if self._closed or not text:
                return
            self._changed = time.monotonic()
            try:
                self._proc.stdin.write(text.encode())
                self._proc.stdin.flush()
            except OSError:
                pass

    # -- from the viewer

    def _add(self, line, body=b""):
        with self._lock:
            if line.startswith("F "):
                # a picture nobody has taken yet is out of date now
                for old in [r for r in self._records if r[0].startswith("F ")]:
                    self._records.remove(old)
                self._changed = time.monotonic()
                self._sharp = not line.startswith("F jpg")
            self._records.append((line, body))
            self._lock.notify_all()

    def _read_pictures(self):
        source = self._pictures
        try:
            while True:
                line = source.readline()
                if not line:
                    break
                line = line.decode("utf-8", "replace").rstrip("\n")
                body = b""
                if line.startswith("F "):
                    size = int(line.split()[4])
                    body = source.read(size)
                    if len(body) < size:
                        break
                self._add(line, body)
        except (OSError, ValueError, IndexError):
            pass

    def _read_output(self):
        for line in self._proc.stdout:
            line = line.decode("utf-8", "replace").rstrip("\r\n")
            # ("ok" ends the viewer's answer to each command)
            if line and line != "ok":
                self._add("O " + line)
        self.close("the viewer has ended")

    def _watch(self):
        """Ask for a picture that loses nothing once the view is still,
        and end a session that nobody reads."""
        while not self._closed:
            time.sleep(0.1)
            now = time.monotonic()
            with self._lock:
                still = (self.lossy and not self._sharp
                         and now - self._changed > STILL_AFTER)
                if still:
                    self._sharp = True
                unread = now - self.read_at > UNREAD_FOR
            if unread:
                self.close("nobody was looking")
            elif still:
                self.send("stream now png")

    def read(self, timeout=None):
        """The records since the last call, [(line, bytes)], waiting up
        to timeout seconds for the first; [] if none came. The last
        record of a session that has ended starts with "X"."""
        with self._lock:
            self.read_at = time.monotonic()
            if not self._records and not self._closed:
                self._lock.wait(timeout)
            got = list(self._records)
            self._records.clear()
            self.read_at = time.monotonic()
            return got

    @property
    def closed(self):
        with self._lock:
            return self._closed and not self._records

    def close(self, why="closed"):
        with self._lock:
            if self._closed:
                return
            self._closed = True
            self._records.append(("X " + why, b""))
            self._lock.notify_all()
        try:
            self._proc.stdin.write(b"quit\n")
            self._proc.stdin.flush()
            self._proc.stdin.close()
        except OSError:
            pass
        try:
            self._proc.wait(timeout=2)
        except subprocess.TimeoutExpired:
            self._proc.kill()
            self._proc.wait()
        try:
            os.close(self._keep)
        except OSError:
            pass
        shutil.rmtree(self._where, ignore_errors=True)


class Sessions:
    """The sessions of a server, by the random word that names each."""

    def __init__(self, most=8):
        self.most = most
        self._all = {}
        self._lock = threading.Lock()

    def open(self, path, **options):
        import secrets
        with self._lock:
            for name in [n for n, s in self._all.items() if s.closed]:
                del self._all[name]
            if len(self._all) >= self.most:
                raise RuntimeError("%d views are open already: close one" % self.most)
            name = secrets.token_urlsafe(9)
            self._all[name] = Session(path, **options)
            return name

    def get(self, name):
        with self._lock:
            return self._all.get(name)

    def close(self, name=None):
        with self._lock:
            names = [name] if name else list(self._all)
            gone = [self._all.pop(n) for n in names if n in self._all]
        for session in gone:
            session.close()


class Client:
    """A view served by ``atomeye --serve``, from Python.

    base is the address the server printed (with its random word),
    file a path below the directory it serves::

        view = Client("http://localhost:8000/W0rd", "run/traj.xyz")
        for line, body in view.records():
            ...                       # ("F jpg 800 600 31234", b"...")
        view.send("event key Tab 0")
    """

    def __init__(self, base, file, width=800, height=600, format=None):
        self._url = urllib.parse.urlsplit(base.rstrip("/"))
        ask = {"file": file, "width": width, "height": height}
        if format:
            ask["format"] = format
        status, body = self._post("/view", json.dumps(ask).encode())
        if status != 200:
            raise RuntimeError(body.decode("utf-8", "replace").strip()
                               or "the server said %d" % status)
        self.name = json.loads(body)["id"]
        self._stream = self._connection()
        self._stream.request("GET", self._url.path + "/view/" + self.name)
        self._response = self._stream.getresponse()
        if self._response.status != 200:
            raise RuntimeError("the server said %d" % self._response.status)

    def _connection(self, timeout=None):
        kind = (http.client.HTTPSConnection if self._url.scheme == "https"
                else http.client.HTTPConnection)
        return kind(self._url.netloc, timeout=timeout)

    def _post(self, path, body, method="POST"):
        connection = self._connection(60)
        try:
            connection.request(method, self._url.path + path, body)
            response = connection.getresponse()
            return response.status, response.read()
        finally:
            connection.close()

    def send(self, *commands):
        self._post("/view/" + self.name, "\n".join(commands).encode())

    def records(self):
        """Each record as it comes, (line, bytes), until the view ends."""
        while True:
            line = self._response.readline()
            if not line:
                return
            line = line.decode("utf-8", "replace").rstrip("\n")
            if not line:
                # (sent to keep a quiet connection open)
                continue
            body = b""
            if line.startswith("F "):
                size = int(line.split()[4])
                body = self._response.read(size)
            yield line, body
            if line.startswith("X"):
                return

    def close(self):
        try:
            self._post("/view/" + self.name, b"", "DELETE")
        except OSError:
            pass
        self._stream.close()
