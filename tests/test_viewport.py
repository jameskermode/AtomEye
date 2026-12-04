#!/usr/bin/env python3
"""Views drawn by a viewer here and sent as pictures: atomeye.viewport
through "atomeye --serve" (tools/atomeye-serve).

    test_viewport.py <source directory>

with the package on PYTHONPATH and the viewer named by ATOMEYE_BINARY.
"""
import http.client
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
import urllib.parse

from atomeye import viewport

source = os.path.abspath(sys.argv[1])
assert viewport.available() is None, viewport.available()

root = tempfile.mkdtemp()
shutil.copy(os.path.join(source, "tests", "si.xyz"), root)
os.makedirs(os.path.join(root, "run"))
shutil.copy(os.path.join(source, "tests", "si.xyz"), os.path.join(root, "run", "a.xyz"))
os.makedirs(os.path.join(root, ".hidden"))
shutil.copy(os.path.join(source, "tests", "si.xyz"), os.path.join(root, ".hidden"))
# (the application is not looked at here: its files only have to exist,
app = tempfile.mkdtemp()
# and to be one that can show views, or the server does not offer them)
for name in ("index.html", "atomeye.js", "atomeye-core.mjs"):
    with open(os.path.join(app, name), "w") as f:
        f.write("// createRemoteViewer\n")

server = subprocess.Popen(
    [sys.executable, "-u", "-c", "import atomeye; atomeye.main()", "--serve",
     root, "--app", app, "--port", "8811", "--quiet"],
    stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
said = ""
for line in server.stdout:
    said += line
    if line.startswith("Ctrl-C"):
        break
base = re.search(r"(http://localhost:\d+\S*)/files", said)
assert base, said
base = base.group(1)
url = urllib.parse.urlsplit(base)


def ask(method, path, body=None):
    connection = http.client.HTTPConnection(url.netloc, timeout=30)
    connection.request(method, url.path + path, body)
    response = connection.getresponse()
    out = response.status, response.read()
    connection.close()
    return out


def until(view, wanted, most=200):
    """The records up to the first whose line starts with wanted"""
    got = []
    for line, body in view.records():
        got.append((line, body))
        if line.startswith(wanted):
            return got
        assert len(got) < most and not line.startswith("X"), [g[0] for g in got]
    raise AssertionError([g[0] for g in got])


try:
    # a view opens with what the viewer printed and its first picture
    view = viewport.Client(base, "data/si.xyz", 320, 240)
    got = until(view, "F ")
    first = got[-1]
    # (what it printed while loading comes by another pipe: before the
    # picture or just after)
    while not any(line.startswith("O ") and "coordination" in line.lower()
                  for line, _ in got):
        got += until(view, "O ")
    assert first[0].startswith("F jpg 320 240 ") and first[1][:3] == b"\xff\xd8\xff"

    # once it has been still for a while, a picture that loses nothing
    still = until(view, "F png")[-1]
    assert still[1][:4] == b"\x89PNG"

    # a drag: nothing for the press, a picture for the move
    view.send("event mouse 1 100 100 1 1 0", "event mouse 0 140 110 1 1 0",
              "event mouse 2 140 110 1 0 0")
    got = until(view, "F png")
    lines = [line.split()[0] + " " + (line.split()[1] if " " in line else "")
             for line, _ in got if not line.startswith("O")]
    assert lines == ["N ", "F jpg", "N ", "F png"], lines
    assert got[1][1] != first[1] and got[-1][1] != still[1]

    # a key that needs an argument asks, and takes the answer
    view.send("event key s 2")
    question = until(view, "P ")[-1][0]
    assert question == "P Input new window width height\t320 240", question
    view.send("answer 200 150")
    assert until(view, "F jpg")[-1][0].startswith("F jpg 200 150 ")

    # what is typed as a command is printed back
    view.send("nonsense")
    assert until(view, "O unknown command")

    # ended from here: the stream says so and the view is gone
    assert ask("DELETE", "/view/" + view.name)[0] == 204
    assert until(view, "X")[-1][0].startswith("X")
    assert ask("POST", "/view/" + view.name, b"resize 100 100")[0] == 404
    view.close()

    # a file in a directory, named without "data/"; the format asked for
    view = viewport.Client(base, "run/a.xyz", 160, 120, format="png")
    assert until(view, "F ")[-1][0].startswith("F png 160 120 ")
    # the viewer told to quit: the stream ends
    view.send("quit")
    assert until(view, "X")[-1][0] == "X the viewer has ended"
    view.close()

    # only files below the directory, and none that are hidden
    for bad in ("../si.xyz", ".hidden/si.xyz", "nothere.xyz", "run", "/etc/passwd"):
        status, _ = ask("POST", "/view", ('{"file": "%s"}' % bad).encode())
        assert status == 404, (bad, status)
    assert ask("POST", "/view", b"not json")[0] == 404
    assert ask("GET", "/view/nonesuch")[0] == 404
    assert ask("POST", "/files")[0] == 405
    # and the files are served as before
    status, body = ask("GET", "/data/si.xyz")
    assert status == 200 and body == open(os.path.join(root, "si.xyz"), "rb").read()

    # asked for as video: H.264 if this computer's ffmpeg can make it,
    # with a still that loses nothing when the view rests; JPEG if not
    view = viewport.Client(base, "si.xyz", 320, 240, format="h264")
    got = until(view, "F png")
    kinds = [line.split()[0] for line, _ in got if line[0] in "FVC"]
    if viewport.encoder():
        assert kinds[:2] == ["C", "V"] and "F" not in kinds[:-1], kinds
        described = [line for line, _ in got if line.startswith("C ")][0].split()
        assert described[1].startswith("avc1.") and described[2:4] == ["320", "240"]
        first = [(line, body) for line, body in got if line.startswith("V ")][0]
        assert first[0].split()[5] == "1" and len(first[1]) == int(first[0].split()[4])
        view.send("event mouse 1 100 100 1 1 0", "event mouse 0 140 110 1 1 0",
                  "event mouse 2 140 110 1 0 0")
        moved = [line for line, _ in until(view, "F png") if line.startswith("V ")]
        assert len(moved) == 1 and moved[0].split()[5] == "0", moved
        # another size: described again, from a frame that needs none before
        view.send("resize 200 150")
        again = [line.split() for line, _ in until(view, "V ") if line[0] in "VC"]
        assert again[0][0] == "C" and again[0][2:4] == ["200", "150"], again
        assert again[1][5] == "1", again
        print("video (H.264) tested")
    else:
        assert kinds[0] == "F" and "V" not in kinds, kinds
        print("no ffmpeg with an H.264 encoder here: JPEG instead, as it should be")
    view.close()

    if viewport.encoder():
        # frames nobody reads are dropped together, and what comes next
        # starts with one that needs none before it
        session = viewport.Session(os.path.join(root, "si.xyz"), 160, 120, format="h264")
        deadline = time.time() + 30
        while not any(l.startswith("V ") for l, _ in session.read(1)):
            assert time.time() < deadline
        session.send(*["rotate 1 0.02"] * (3 * viewport.VIDEO_WAITING))
        time.sleep(3)
        waiting = session.read(1)
        session.send("rotate 1 0.02")
        while not any(l.startswith("V ") for l, _ in waiting[-1:]):
            assert time.time() < deadline
            waiting += session.read(1)
        video = [l.split() for l, _ in waiting if l[0] in "VC"]
        assert len(video) <= viewport.VIDEO_WAITING + 4, len(video)
        assert video[0][0] == "C", video[0]
        for one, next_one in zip(video, video[1:]):
            assert one[0] != "C" or next_one[5] == "1", (one, next_one)
        session.close()

    # a file that ASE reads: listed, and drawn here when asked for as
    # the viewer is asked, "ase:file"
    try:
        import ase.build
        import ase.io
    except ImportError:
        print("no ASE here: ase:file not tried")
    else:
        ase.io.write(os.path.join(root, "run", "POSCAR"),
                     ase.build.bulk("Cu", cubic=True) * (2, 2, 2), format="vasp")
        page = ask("GET", "/files")[1].decode()
        assert "?view=ase%3Arun%2FPOSCAR" in page and "?url=data%2Frun%2FPOSCAR" in page, page[-600:]
        view = viewport.Client(base, "ase:run/POSCAR", 160, 120)
        got = until(view, "F ")
        assert got[-1][0].startswith("F jpg 160 120 "), got[-1][0]
        view.close()
        assert ask("POST", "/view", b'{"file": "ase:../si.xyz"}')[0] == 404

    # whoever was looking goes away: the viewer is ended
    view = viewport.Client(base, "si.xyz", 160, 120)
    until(view, "F ")
    view._stream.close()
    for _ in range(100):
        view.send("event key Tab 0")
        if ask("POST", "/view/" + view.name, b"")[0] == 404:
            break
        time.sleep(0.2)
    else:
        raise AssertionError("the view outlived its reader")
finally:
    server.terminate()
    server.wait()

print("viewport test passed")
