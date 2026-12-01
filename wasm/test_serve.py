#!/usr/bin/env python3
"""Test tools/atomeye-serve: the web application and a directory of
configurations served from one address.

    python wasm/test_serve.py <directory with the application> [--browser]

The directory is what the wasm workflow puts in site/app. With --browser,
the application is also opened in headless Chrome on a served file.
"""
import gzip, os, re, shutil, subprocess, sys, tempfile, urllib.error, urllib.request
here = os.path.dirname(os.path.abspath(__file__))
app = os.path.abspath(sys.argv[1])
script = os.path.join(here, "..", "tools", "atomeye-serve")
tests = os.path.join(here, "..", "tests")
failures = 0
def check(name, ok):
    global failures
    print("ok  " if ok else "FAIL", name)
    failures += not ok
def get(url):
    try:
        with urllib.request.build_opener(urllib.request.ProxyHandler({})).open(url, timeout=20) as r:
            return r.status, r.read(), r.headers
    except urllib.error.HTTPError as e:
        return e.code, e.read(), e.headers

root = tempfile.mkdtemp()
os.makedirs(os.path.join(root, "run 1", "deep"))
os.makedirs(os.path.join(root, ".hidden"))
shutil.copy(os.path.join(tests, "si.xyz"), os.path.join(root, "si.xyz"))
shutil.copy(os.path.join(tests, "fe.cfg"), os.path.join(root, "run 1", "00010.cfg"))
shutil.copy(os.path.join(tests, "fe.cfg"), os.path.join(root, "run 1", "00002.cfg"))
open(os.path.join(root, "run 1", "deep", "w.pdb.gz"), "wb").write(gzip.compress(open(os.path.join(tests, "water.pdb"), "rb").read()))
open(os.path.join(root, "notes.txt"), "w").write("not a configuration\n")
open(os.path.join(root, ".hidden", "secret.xyz"), "w").write("1\n\nH 0 0 0\n")
outside = tempfile.mkdtemp()
open(os.path.join(outside, "elsewhere.xyz"), "w").write("1\n\nH 0 0 0\n")
os.symlink(os.path.join(outside, "elsewhere.xyz"), os.path.join(root, "link.xyz"))

def start(*args):
    p = subprocess.Popen([sys.executable, "-u", script, *args, "--app", app, "--port", "8765", "--quiet"],
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    lines = []
    for line in p.stdout:
        lines.append(line)
        if line.startswith("Ctrl-C"): break
    text = "".join(lines)
    m = re.search(r"(http://localhost:\d+\S*)/files", text)
    return p, text, (m.group(1) if m else None)

p, text, base = start(os.path.join(root, "si.xyz"))
try:
    check("it says how to get there", base is not None and "ssh -N -L" in text and "tailscale serve" in text)
    token = base.rsplit("/", 1)[1]
    check("the address has a random word in it", len(token) >= 10 and ("?url=data%2Fsi.xyz" in text))
    status, body, headers = get(base + "/")
    check("the application", status == 200 and b"AtomEye" in body and headers["Content-Type"].startswith("text/html") and headers["Cache-Control"] == "no-store")
    check("its files", all(get(base + "/" + f)[0] == 200 for f in ("atomeye.js", "atomeye-core.mjs", "manifest.webmanifest", "sw.js")) and get(base + "/atomeye.js")[2]["Content-Type"] == "text/javascript")
    status, body, _ = get(base + "/data/si.xyz")
    check("a configuration", status == 200 and body == open(os.path.join(tests, "si.xyz"), "rb").read())
    check("in a directory with a space in its name", get(base + "/data/run%201/00010.cfg")[0] == 200)
    status, body, _ = get(base + "/files")
    page = body.decode()
    check("the list has the configurations, and only those", status == 200 and all(n in page for n in ("si.xyz", "00010.cfg", "w.pdb.gz", "run 1")) and "notes.txt" not in page and "secret" not in page)
    check("with links that open them", "/?url=data%2Fsi.xyz" in page and "/?url=data%2Frun+1%2F00002.cfg" in page and page.index("00002.cfg") < page.index("00010.cfg"))
    check("nothing without the random word", get("http://localhost:8765/")[0] == 404 and get("http://localhost:8765/data/si.xyz")[0] == 404 and get("http://localhost:8765/wrong/data/si.xyz")[0] == 404)
    check("nothing outside the directory", all(get(base + u)[0] == 404 for u in ("/data/../" + os.path.basename(outside) + "/elsewhere.xyz", "/data/%2e%2e/etc/passwd", "/data//etc/passwd", "/data/link.xyz", "/data/.hidden/secret.xyz", "/data/", "/data/run%201", "/../atomeye.js/../../etc/passwd", "/nonsense")))
    opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))
    r = opener.open(base, timeout=20)
    check("without the last slash, it is added", r.geturl() == base + "/" and r.status == 200)
    if "--browser" in sys.argv:
        from playwright.sync_api import sync_playwright
        with sync_playwright() as pw:
            chrome = os.environ.get("CHROME")
            b = pw.chromium.launch(args=["--no-sandbox", "--no-proxy-server"], **({"executable_path": chrome} if chrome else {"channel": "chrome"}))
            pg = b.new_page(viewport={"width": 1024, "height": 768})
            errors = []
            pg.on("pageerror", lambda e: errors.append(str(e)))
            pg.goto(base + "/files")
            pg.click("text=00002.cfg")
            pg.wait_for_function("window.viewer && document.title !== 'AtomEye'", timeout=60000)
            pg.wait_for_timeout(500)
            check("a link of the list opens the file in the viewer", pg.title() == "00002.cfg - AtomEye" and not errors)
            pg.wait_for_function("!document.getElementById('files').hidden", timeout=10000)
            pg.click("#files"); pg.wait_for_url("**/files")
            check("and the viewer has a way back to the list", "Configurations in" in pg.content())
            pg.goto(base + "/?url=data/run%201/deep/w.pdb.gz")
            pg.wait_for_function("window.viewer && document.title !== 'AtomEye'", timeout=60000)
            check("a gzipped file further down", pg.title() == "w.pdb - AtomEye" and not errors)
            pg.goto(base + "/?url=data/si.xyz&frame=1")
            pg.wait_for_function("window.viewer && document.title !== 'AtomEye'", timeout=60000)
            pg.wait_for_timeout(300)
            check("a frame of a trajectory", pg.title() == "si.xyz - AtomEye" and pg.evaluate("document.getElementById('count').textContent") == "2/2")
            # a file that changes is read again on reload, not taken from a copy kept
            pg.wait_for_function("navigator.serviceWorker.controller !== null", timeout=30000)
            first_only = b"\n".join(open(os.path.join(tests, "si.xyz"), "rb").read().split(b"\n")[:66]) + b"\n"
            open(os.path.join(root, "si.xyz"), "wb").write(first_only)
            pg.goto(base + "/?url=data/si.xyz")
            pg.wait_for_function("window.viewer && document.title !== 'AtomEye'", timeout=60000)
            pg.wait_for_timeout(300)
            check("a file that has changed is fetched again", pg.evaluate("document.getElementById('frames').hidden") and not errors)
            b.close()
finally:
    p.terminate(); p.wait()

p, text, base = start(root, "--no-token")
try:
    check("--no-token: a plain address", base == "http://localhost:8765" and get(base + "/data/si.xyz")[0] == 200 and get(base + "/files")[0] == 200)
finally:
    p.terminate(); p.wait()
shutil.rmtree(root); shutil.rmtree(outside)
print("all tests passed" if not failures else "%d FAILED" % failures)
sys.exit(1 if failures else 0)
