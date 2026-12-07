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

Asked for "h264", the pictures of a view that is moving are video: each
is encoded as the difference from the last by the ``ffmpeg`` of this
computer, run as a program, if it has one with an H.264 encoder (a tenth
of the bytes of JPEG, measured on a turning crystal); JPEG otherwise.

What is handed on is a sequence of records, each a line of text and, for
a picture, its bytes after it::

    F <format> <width> <height> <bytes>   a picture (jpg or png)
    C <codec> <width> <height> <bytes>    video follows: how to decode it
                                          (the avcC of H.264)
    V h264 <width> <height> <bytes> <key> a frame of video, 1 if it needs
                                          none before it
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
# more frames of video than this waiting to be read are dropped together
VIDEO_WAITING = 8


_encoder = []


def encoder():
    """The arguments that make this computer's ffmpeg encode H.264 with
    no delay, [program, ...], or None if it cannot. ATOMEYE_FFMPEG names
    the program ("none" for none)."""
    if not _encoder:
        found = None
        program = os.environ.get("ATOMEYE_FFMPEG") or shutil.which("ffmpeg")
        if program and program != "none":
            try:
                listed = subprocess.run(
                    [program, "-hide_banner", "-encoders"], stdin=subprocess.DEVNULL,
                    stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                    timeout=20).stdout.decode("utf-8", "replace")
            except (OSError, subprocess.SubprocessError):
                listed = ""
            if " libx264 " in listed:
                found = [program, "-c:v", "libx264", "-preset", "veryfast",
                         "-tune", "zerolatency", "-crf", "26"]
            elif " libopenh264 " in listed:
                found = [program, "-c:v", "libopenh264", "-b:v", "2M"]
        _encoder.append(found)
    return _encoder[0]


class Encoder:
    """ffmpeg turning raw pictures of one size into H.264, a frame out
    for each one in. emit(encoder, line, bytes) is given the records."""

    def __init__(self, width, height, emit):
        self.size = (width, height)
        self._emit = emit
        how = encoder()
        self._proc = subprocess.Popen(
            [how[0], "-hide_banner", "-loglevel", "error",
             "-f", "rawvideo", "-pixel_format", "rgb24",
             "-video_size", "%dx%d" % (width, height), "-framerate", "30",
             "-i", "pipe:0", *how[1:],
             # (the codec halves the colour's resolution: even sizes)
             "-vf", "pad=ceil(iw/2)*2:ceil(ih/2)*2", "-pix_fmt", "yuv420p",
             # FLV says where each frame ends, which bare H.264 does not
             "-flush_packets", "1", "-f", "flv", "pipe:1"],
            stdin=subprocess.PIPE, stdout=subprocess.PIPE,
            stderr=subprocess.DEVNULL, bufsize=0)
        threading.Thread(target=self._read, daemon=True).start()

    def _read(self):
        source = self._proc.stdout

        def take(count):
            data = b""
            while len(data) < count:
                more = source.read(count - len(data))
                if not more:
                    raise EOFError
                data += more
            return data
        try:
            take(13)
            while True:
                tag = take(11)
                body = take(int.from_bytes(tag[1:4], "big"))
                take(4)
                # video, AVC: its description, or a frame
                if tag[0] != 9 or len(body) < 5 or body[0] & 15 != 7:
                    continue
                data = body[5:]
                if body[1] == 0 and len(data) > 3:
                    self._emit(self, "C avc1.%02x%02x%02x %d %d %d"
                               % (data[1], data[2], data[3], *self.size, len(data)), data)
                elif body[1] == 1:
                    self._emit(self, "V h264 %d %d %d %d"
                               % (*self.size, len(data), body[0] >> 4 == 1), data)
        except (EOFError, OSError, ValueError):
            pass

    def feed(self, raw):
        try:
            self._proc.stdin.write(raw)
            return True
        except OSError:
            return False

    def close(self):
        for pipe in (self._proc.stdin, self._proc.stdout):
            try:
                pipe.close()
            except OSError:
                pass
        try:
            self._proc.wait(timeout=2)
        except subprocess.TimeoutExpired:
            self._proc.kill()
            self._proc.wait()


def through_ase(name):
    """("ase:" or "ase+<format>:", the rest) of a name that asks for a
    file to be read with ASE, as the viewer takes it; ("", name) of any
    other."""
    import re
    asked = re.match(r"ase(\+[A-Za-z0-9_.-]+)?:", name)
    return (asked.group(0), name[asked.end():]) if asked else ("", name)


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

    def __init__(self, path, width=800, height=600, format="jpg=80", binary=None,
                 reader=""):
        """reader is "ase:" or "ase+<format>:" for a file that ASE is to
        read (see through_ase()), and is put before its name."""
        # video if it was asked for and can be made here
        self._video = format == "h264" and encoder() is not None
        self._encoder = None
        self._stale = False
        if format == "h264":
            format = "raw" if self._video else "jpg=80"
        self.format = "h264" if self._video else format
        self.lossy = self._video or not format.startswith(("png", "raw"))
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
            [binary or _binary(), "-nowindow", reader + os.path.basename(path)],
            cwd=os.path.dirname(path), env=self._environment(),
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            # (nothing kept back to be written when the viewer has gone)
            bufsize=0)
        self._lock = threading.Condition()
        self._records = collections.deque()
        self._closed = False
        self._sharp = True
        self._changed = self.read_at = time.monotonic()
        # (first_view: the cell fitted into a picture of this shape, as
        # if the viewer had started with it)
        self.send("resize %d %d" % (width, height), "first_view",
                  "stream %s %s" % (pipe, format))
        for work in (self._read_pictures, self._read_output, self._watch):
            threading.Thread(target=work, daemon=True).start()

    @staticmethod
    def _environment():
        """The viewer converts what ASE reads with the Python it is told
        of: this one, if it has ASE and none was named."""
        env = dict(os.environ)
        try:
            from . import _own_python
            _own_python(env)
        except ImportError:
            pass
        return env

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
            except (OSError, ValueError):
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
            elif line.startswith("V "):
                self._changed = time.monotonic()
                self._sharp = False
                # frames of video cannot be left out one by one: when
                # too many are waiting, all go, and the encoder starts
                # again with a frame that needs none before it
                waiting = [r for r in self._records if r[0][:2] in ("V ", "C ")]
                if len(waiting) > VIDEO_WAITING:
                    for old in waiting:
                        self._records.remove(old)
                    self._stale = True
                    return
            self._records.append((line, body))
            self._lock.notify_all()

    def _encoded(self, encoder, line, body):
        """A record from an encoder: passed on unless it is of frames
        that were dropped, or of an encoder that has been replaced."""
        with self._lock:
            if encoder is not self._encoder or self._stale:
                return
        self._add(line, body)

    def _encode(self, line, body):
        """A raw picture from the viewer, as video."""
        size = tuple(int(x) for x in line.split()[2:4])
        old = None
        with self._lock:
            if self._encoder and (self._stale or self._encoder.size != size):
                old, self._encoder = self._encoder, None
            self._stale = False
            if self._encoder is None:
                self._encoder = Encoder(size[0], size[1], self._encoded)
            encoder = self._encoder
        if old:
            old.close()
        if not encoder.feed(body):
            with self._lock:
                if self._encoder is encoder:
                    self._encoder = None
            encoder.close()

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
                if self._video and line.startswith("F raw "):
                    self._encode(line, body)
                else:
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
    def returncode(self):
        """The viewer's exit status once it has ended, else None."""
        return self._proc.poll()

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
        for last in (lambda: self._proc.stdin.write(b"quit\n"), self._proc.stdin.close):
            try:
                last()
            except (OSError, ValueError):
                pass   # (it has ended already: q in the terminal, say)
        try:
            self._proc.wait(timeout=2)
        except subprocess.TimeoutExpired:
            self._proc.kill()
            self._proc.wait()
        try:
            os.close(self._keep)
        except OSError:
            pass
        if self._encoder:
            self._encoder.close()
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
            if line[:2] in ("F ", "V ", "C "):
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
