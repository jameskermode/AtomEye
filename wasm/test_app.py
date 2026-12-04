#!/usr/bin/env python3
"""Test the AtomEye application page (wasm/app) in headless Chrome, at the
size of a tablet with a touch screen.

    python wasm/test_app.py <directory> [screenshot.png]

The directory has what wasm/app has, with atomeye.js, atomeye-core.mjs and
demo.xyz (a two-frame Extended XYZ file) beside it, as put together by the
wasm workflow in site/app.
"""
import functools, http.server, json, os, sys, threading, time
from playwright.sync_api import sync_playwright
site = sys.argv[1]
shot = sys.argv[2] if len(sys.argv) > 2 else None

class Quiet(http.server.SimpleHTTPRequestHandler):
    def log_message(self, *a): pass
srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), functools.partial(Quiet, directory=site))
threading.Thread(target=srv.serve_forever, daemon=True).start()
base = "http://127.0.0.1:%d/" % srv.server_address[1]

# "another site", which lets its files be read from elsewhere, or not
class Other(Quiet):
    def end_headers(self):
        if "nocors" not in self.path:
            self.send_header("Access-Control-Allow-Origin", "*")
        super().end_headers()
    def do_GET(self):
        # a file that takes its time: a little more than its first half,
        # and the rest two seconds later
        if "slow" not in self.path: return super().do_GET()
        body = open(os.path.join(site, self.path.split("?")[0].lstrip("/")), "rb").read()
        self.send_response(200)
        self.send_header("Content-Type", "application/octet-stream")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        cut = len(body) // 2 + 100
        self.wfile.write(body[:cut]); self.wfile.flush()
        time.sleep(2)
        self.wfile.write(body[cut:])
other = http.server.ThreadingHTTPServer(("127.0.0.1", 0), functools.partial(Other, directory=site))
threading.Thread(target=other.serve_forever, daemon=True).start()
# (localhost and 127.0.0.1 are different origins)
elsewhere = "http://localhost:%d/" % other.server_address[1]

HASH = "() => { const c = document.getElementById('view'); const d = c.getContext('2d').getImageData(0,0,c.width,c.height).data; let h = 0; for (let i = 0; i < d.length; i += 4) h = (h*31 + d[i] + 3*d[i+1]) >>> 0; return h; }"
failures = 0
def check(name, ok):
    global failures
    print("ok  " if ok else "FAIL", name)
    failures += not ok

with sync_playwright() as p:
    kw = {"proxy": {"server": os.environ["HTTPS_PROXY"], "bypass": "127.0.0.1,localhost"}} if os.environ.get("HTTPS_PROXY") else {}
    chrome = os.environ.get("CHROME")
    # (BROWSER=webkit: the engine of Safari, as far as Playwright has it)
    if os.environ.get("BROWSER") == "webkit": b = p.webkit.launch(**kw)
    else: b = p.chromium.launch(args=["--no-sandbox"], **({"executable_path": chrome} if chrome else {"channel": "chrome"}), **kw)
    ctx = b.new_context(viewport={"width": 1180, "height": 820}, has_touch=True, accept_downloads=True)
    pg = ctx.new_page()
    errors = []
    # (WebKit reports the refused cross-site request of the CORS test here)
    pg.on("pageerror", lambda e: "access control checks" in str(e) or errors.append(str(e)))
    def started():
        pg.wait_for_function("window.viewer && window.viewer.width > 0 && document.title !== 'AtomEye'", timeout=60000)
        pg.wait_for_timeout(300)

    pg.goto(base)
    started()
    check("the view fills the screen", pg.evaluate("[viewer.width, viewer.height, document.getElementById('view').clientWidth]") == [1180, 820, 1180])
    check("it shows the demo", pg.title() == "demo.xyz - AtomEye")
    check("no Files button where there is no list of files", pg.evaluate("document.getElementById('files').hidden"))
    hs = [pg.evaluate(HASH)]
    def changed(name, wait=300):
        pg.wait_for_timeout(wait); hs.append(pg.evaluate(HASH)); check(name, hs[-1] != hs[-2])

    pg.set_viewport_size({"width": 820, "height": 1180})
    pg.wait_for_timeout(500)
    check("turning the screen resizes the view", pg.evaluate("[viewer.width, viewer.height]") == [820, 1180])
    pg.set_viewport_size({"width": 3000, "height": 2000})
    pg.wait_for_timeout(500)
    check("a screen larger than the viewer can draw is filled by enlarging", pg.evaluate("[viewer.width, viewer.height, document.getElementById('view').clientWidth]") == [2560, 1707, 3000])
    pg.set_viewport_size({"width": 1180, "height": 820})
    pg.wait_for_timeout(500)
    hs = [pg.evaluate(HASH)]

    # the cheat sheet as a keyboard
    pg.tap("#help")
    check("the ? button shows the cheat sheet", pg.evaluate("viewer.helpShown"))
    pg.tap(".atomeye-help kbd[data-key='PgUp']")
    check("tapping a key closes it", not pg.evaluate("viewer.helpShown"))
    changed("and presses the key (larger atoms)")
    check("the key stays within reach", pg.evaluate("[...document.querySelectorAll('#recent button')].map(b => b.textContent)") == ["PgUp"])
    pg.tap("#recent button")
    changed("where it can be pressed again")
    pg.tap("#help"); pg.tap(".atomeye-help kbd[data-key='Shift+↑']")
    changed("a key with a modifier (rotate in the plane of the screen)")
    pg.tap("#help"); pg.tap(".atomeye-help kbd[data-key='B']")
    changed("a letter (bonds)")
    check("the last keys come first", pg.evaluate("[...document.querySelectorAll('#recent button')].map(b => b.textContent)") == ["B", "Shift+↑", "PgUp"])
    pg.once("dialog", lambda d: d.accept("3"))
    pg.tap("#help"); pg.tap(".atomeye-help [data-held='Alt'][data-range]")
    pg.wait_for_timeout(300)
    check("a key out of a range is asked for (Alt+3)", pg.evaluate("[...document.querySelectorAll('#recent button')].map(b => b.textContent)")[0] == "Alt+3")
    pg.tap("#help"); pg.tap(".atomeye-help kbd[data-key='L']"); pg.wait_for_timeout(200)
    hs = [pg.evaluate(HASH)]

    # frames, commands, output
    count = lambda: pg.evaluate("document.getElementById('count').textContent")
    check("the frames of the file are counted", count() == "1/2" and not pg.evaluate("document.getElementById('frames').hidden"))
    pg.tap("#next"); changed("next frame"); check("is the second of two", count() == "2/2")
    pg.tap("#next"); pg.wait_for_timeout(200); check("which is the last", count() == "2/2" and pg.evaluate(HASH) == hs[-1])
    pg.tap("#previous"); changed("previous frame")
    pg.evaluate("() => { const s = document.getElementById('slider'); s.value = 1; s.dispatchEvent(new Event('input', {bubbles: true})); }")
    changed("the slider"); check("goes to a frame", count() == "2/2")
    pg.tap("#play"); pg.wait_for_timeout(700)
    seen = set()
    for i in range(8): seen.add(count()); pg.wait_for_timeout(70)
    check("Play runs through the frames, round and round", seen == {"1/2", "2/2"} and pg.evaluate("document.getElementById('play').textContent") == "Stop")
    pg.tap("#play"); pg.wait_for_timeout(300); before = count(); pg.wait_for_timeout(400)
    check("until stopped", count() == before)
    pg.tap("#previous"); pg.tap("#previous"); pg.wait_for_timeout(300); hs = [pg.evaluate(HASH)]
    pg.tap("#next"); changed("next frame again")
    pg.tap("#console")
    pg.fill("#command", "rotate 0 0.2"); pg.press("#command", "Enter")
    changed("a typed command")
    pg.press("#command", "`")
    check("the backtick closes the console", not pg.evaluate("document.getElementById('panel').classList.contains('open')") and pg.evaluate("document.activeElement.id") == "view")
    before_key = pg.evaluate(HASH)
    pg.keyboard.press("`"); pg.wait_for_timeout(200)
    check("and opens it from the view, to type a command", pg.evaluate("document.getElementById('panel').classList.contains('open')") and pg.evaluate("document.activeElement.id") == "command" and pg.input_value("#command").count("`") == 0)
    pg.keyboard.press("Escape")
    check("Esc closes it too", not pg.evaluate("document.getElementById('panel').classList.contains('open')"))
    pg.keyboard.press("`")
    pg.fill("#command", "toggle_par"); pg.press("#command", "Tab")
    check("Tab completes a command in the console", pg.input_value("#command") == "toggle_parallel_projection " and pg.evaluate("document.activeElement.id") == "command")
    pg.fill("#command", "load_c"); pg.press("#command", "Tab")
    check("and lists the commands it could be", pg.input_value("#command") == "load_config" and "load_config_forward" in pg.evaluate("document.getElementById('log').textContent"))
    pg.fill("#command", "nonsense"); pg.press("#command", "Enter"); pg.wait_for_timeout(200)
    check("a wrong command is reported", "nonsense: unknown command" in pg.evaluate("document.getElementById('toast').textContent"))
    check("the output of the viewer is kept", "Chemical Species Report" in pg.evaluate("document.getElementById('log').textContent"))
    pg.tap("#console")
    pg.evaluate("""() => { const c = document.getElementById('view'), r = c.getBoundingClientRect();
      const ev = (t, b, bs) => c.dispatchEvent(new PointerEvent(t, {pointerId: 1, pointerType: 'mouse', clientX: r.left + r.width/2, clientY: r.top + r.height/2, button: b, buttons: bs, bubbles: true, cancelable: true}));
      ev('pointerdown', 2, 2); ev('pointerup', 2, 0); }""")
    pg.wait_for_timeout(400)
    check("information about an atom is shown for a moment", "show" in pg.evaluate("document.getElementById('toast').className") and len(pg.evaluate("document.getElementById('toast').textContent")) > 20)

    # pictures
    with pg.expect_download() as d:
        pg.tap("#image")
    path = d.value.path()
    head = open(path, "rb").read(24)
    check("the Image button gives a PNG of the view", d.value.suggested_filename.startswith("atomeye-") and head[:8] == b"\x89PNG\r\n\x1a\n" and int.from_bytes(head[16:20], "big") == 1180)
    pg.evaluate("""() => { window.shared = []; navigator.canShare = (d) => !!(d && d.files); navigator.share = async (d) => { window.shared.push(d.files[0].name + ' ' + d.files[0].type + ' ' + d.files[0].size); }; }""")
    pg.tap("#image"); pg.wait_for_timeout(500)
    shared = pg.evaluate("window.shared")
    check("where files can be shared, it goes to the share sheet", len(shared) == 1 and " image/png " in shared[0] and int(shared[0].split()[-1]) > 1000)

    # files from this device
    pg.set_input_files("#file", {"name": "one.xyz", "mimeType": "text/plain", "buffer": open(os.path.join(site, "demo.xyz"), "rb").read()})
    pg.wait_for_timeout(500)
    check("opening a file", pg.title() == "one.xyz - AtomEye" and not errors)
    pg.set_input_files("#file", {"name": "bad.xyz", "mimeType": "text/plain", "buffer": b"this is not a configuration\n"})
    pg.wait_for_timeout(500)
    check("a file that cannot be read is reported", "bad.xyz" in pg.evaluate("document.getElementById('toast').textContent") and "error" in pg.evaluate("document.getElementById('toast').className"))
    check("and the viewer carries on", pg.evaluate("viewer.command('rotate 0 0.1')") == "")

    # other formats, packed files, and a file per frame
    import gzip
    tests = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tests")
    data = lambda name: open(os.path.join(tests, name), "rb").read()
    upload = lambda *files: (pg.set_input_files("#file", [{"name": n, "mimeType": "application/octet-stream", "buffer": b_} for n, b_ in files]), pg.wait_for_timeout(600))
    log = lambda: pg.evaluate("document.getElementById('log').textContent")
    upload(("fe.cfg", data("fe.cfg")))
    check("a CFG file", pg.title() == "fe.cfg - AtomEye" and "Ju Li's CFG format" in log() and pg.evaluate("document.getElementById('frames').hidden"))
    upload(("water.pdb", data("water.pdb")))
    check("a PDB file", pg.title() == "water.pdb - AtomEye" and "Protein Data Bank" in log())
    upload(("si.xyz.gz", gzip.compress(data("si.xyz"))))
    check("a gzipped file", pg.title() == "si.xyz - AtomEye" and count() == "1/2")
    upload(("a.cfg.bz2", b"BZh9"))
    check("other packing is explained", "unpack it first" in pg.evaluate("document.getElementById('toast').textContent") and pg.title() == "si.xyz - AtomEye")
    upload(("traj.nc", data("traj.nc")))
    check("a NetCDF trajectory, with its frames", pg.title() == "traj.nc - AtomEye" and count() == "1/3")
    nc0 = pg.evaluate(HASH)
    pg.tap("#next"); pg.wait_for_timeout(300)
    check("which can be stepped through", count() == "2/3" and pg.evaluate(HASH) != nc0)
    # what the viewer does not read is given to ASE, which is fetched
    # from the network for that (so this needs one)
    poscar = b"Si2\n1.0\n5.43 0 0\n0 5.43 0\n0 0 5.43\nSi\n2\nDirect\n0 0 0\n0.25 0.25 0.25\n"
    pg.set_input_files("#file", {"name": "POSCAR", "mimeType": "application/octet-stream", "buffer": poscar})
    try:
        pg.wait_for_function("document.title === 'POSCAR - AtomEye' || /could not/.test(document.getElementById('toast').textContent)", timeout=180000)
    except Exception:
        pass
    if "could not be fetched" in pg.evaluate("document.getElementById('toast').textContent"):
        print("skip a file in another format (no network to fetch ASE from)")
    else:
        pg.wait_for_timeout(300)
        check("a file in another format is read with ASE", pg.title() == "POSCAR - AtomEye" and "got 2 atoms" in log())
        upload(("rubbish.vasp", b"this is not a configuration\n"))
        check("and one that ASE cannot read is reported", "ASE could not read it" in pg.evaluate("document.getElementById('toast').textContent") and pg.title() == "POSCAR - AtomEye")
    frames = data("si.xyz").split(b"\n"); half = len(frames) // 2
    one, two = b"\n".join(frames[:half]) + b"\n", b"\n".join(frames[half:])
    upload(("run10.xyz", two), ("run9.xyz", one), ("run100.cfg", data("fe.cfg")))
    check("several files are a sequence, in the order of their numbers", pg.title() == "run9.xyz + 2 - AtomEye" and count() == "1/3")
    first = pg.evaluate(HASH)
    pg.tap("#next"); pg.wait_for_timeout(300); second = pg.evaluate(HASH)
    pg.tap("#next"); pg.wait_for_timeout(300)
    check("of which each is a frame", count() == "3/3" and len({first, second, pg.evaluate(HASH)}) == 3 and "Ju Li's CFG format" in log().split("run")[-1][-3000:])

    # a file shared to the installed application (Android)
    pg.goto(base); started()
    pg.wait_for_function("navigator.serviceWorker.controller !== null", timeout=30000)
    pg.evaluate("""async (text) => { const form = new FormData(); form.append('file', new File([text], 'shared.pdb'));
      const r = await fetch('./share', { method: 'POST', body: form, redirect: 'manual' }); return r.type; }""", data("water.pdb").decode())
    pg.goto(base + "?shared"); started()
    check("a shared file is shown", pg.title() == "shared.pdb - AtomEye" and pg.evaluate("location.search") == "")
    pg.goto(base + "?shared"); started()
    check("once", pg.title() == "demo.xyz - AtomEye")

    # files from elsewhere
    pg.goto(base + "?url=" + elsewhere + "demo.xyz&frame=1&commands=toggle_bond_mode;rotate%200%200.3")
    started()
    check("?url= shows a file from another site", pg.title() == "demo.xyz - AtomEye" and not pg.evaluate("document.getElementById('link').hidden"))
    with_commands = pg.evaluate(HASH)
    pg.goto(base + "?url=" + elsewhere + "demo.xyz&frame=1")
    started()
    frame1 = pg.evaluate(HASH)
    pg.goto(base + "?url=" + elsewhere + "demo.xyz")
    started()
    frame0 = pg.evaluate(HASH)
    check("&frame= and &commands= are followed", len({with_commands, frame1, frame0}) == 3)
    # an Extended XYZ file is shown while the rest of it is on its way
    pg.goto(base + "?url=" + elsewhere + "demo.xyz%3Fslow")
    started()
    check("the first frame of a file that is still arriving", count() == "1/1+")
    pg.wait_for_function("document.getElementById('count').textContent === '1/2'", timeout=20000)
    check("is the frame it was", pg.evaluate(HASH) == frame0)
    pg.tap("#next"); pg.wait_for_timeout(300)
    check("and the rest when it has come", count() == "2/2" and pg.evaluate(HASH) == frame1)
    pg.goto(base + "?url=" + elsewhere + "demo.xyz%3Fslow&frame=1")
    started()
    check("a later frame is waited for", count() == "2/2+" or count() == "2/2")
    pg.wait_for_timeout(2500)
    check("and shown", count() == "2/2" and pg.evaluate(HASH) == frame1)
    pg.goto(base + "?url=" + elsewhere + "demo.xyz%3Fnocors")
    started()
    check("a site that does not allow it: the reason is given and the demo shown", "CORS" in pg.evaluate("document.getElementById('toast').textContent") and pg.title() == "demo.xyz - AtomEye" and pg.evaluate("document.getElementById('link').hidden"))
    pg.once("dialog", lambda d: d.accept(elsewhere + "demo.xyz"))
    pg.tap("#url"); pg.wait_for_timeout(800)
    check("the URL button opens an address, which becomes the link to share", pg.evaluate("location.search") == "?url=" + (elsewhere + "demo.xyz").replace(":", "%3A").replace("/", "%2F") and not pg.evaluate("document.getElementById('link').hidden"))
    pg.once("dialog", lambda d: d.accept("https://github.com/someone/thing/blob/main/dir/a.xyz"))
    asked = pg.evaluate("""async () => { let asked = null; const f = window.fetch; window.fetch = async (u) => { asked = String(u); throw new Error('x'); };
      document.getElementById('url').click(); await new Promise(r => setTimeout(r, 300)); window.fetch = f; return asked; }""")
    check("the address of a file's page on GitHub is turned into that of the file", asked == "https://raw.githubusercontent.com/someone/thing/main/dir/a.xyz")

    # installable, and there without a network
    manifest = json.load(open(os.path.join(site, "manifest.webmanifest")))
    check("the manifest and its icons are there", all(os.path.exists(os.path.join(site, i["src"])) for i in manifest["icons"]) and manifest["display"] == "standalone" and pg.evaluate("document.querySelector('link[rel=manifest]').href").endswith("manifest.webmanifest"))
    pg.goto(base)
    started()
    pg.wait_for_function("navigator.serviceWorker.controller !== null", timeout=30000)
    pg.wait_for_timeout(1000)
    kept = pg.evaluate("caches.open('atomeye-app-2').then(c => c.keys()).then(ks => ks.map(k => new URL(k.url).pathname).sort())")
    check("its files are kept for later", kept == sorted(["/", "/atomeye.js", "/atomeye-core.mjs", "/demo.xyz", "/manifest.webmanifest", "/icon-192.png", "/icon-512.png", "/icon-maskable-512.png", "/apple-touch-icon.png"]))
    if os.environ.get("BROWSER") != "webkit":  # (Playwright's WebKit cannot go offline with a service worker)
        ctx.set_offline(True)
        srv.shutdown()
        pg.goto(base + "?frame=1")
        try:
            started()
            check("it starts without a network", pg.evaluate("viewer.command('rotate 0 0.1')") == "")
        except Exception as e:
            check("it starts without a network (%s)" % str(e).split("\n")[0], False)
    if shot: pg.screenshot(path=shot)
    if os.environ.get("BROWSER") != "webkit":
        srv2 = http.server.ThreadingHTTPServer(("127.0.0.1", 0), functools.partial(Quiet, directory=site))
        threading.Thread(target=srv2.serve_forever, daemon=True).start()
        hi = b.new_context(viewport={"width": 1024, "height": 768}, device_scale_factor=2, has_touch=True)
        pg2 = hi.new_page()
        pg2.goto("http://127.0.0.1:%d/" % srv2.server_address[1])
        pg2.wait_for_function("window.viewer && window.viewer.width > 0 && document.title !== 'AtomEye'", timeout=60000)
        pg2.wait_for_timeout(500)
        check("on a screen with two pixels to the point, the view is drawn with all of them", pg2.evaluate("[viewer.width, viewer.height, document.getElementById('view').clientWidth]") == [2048, 1536, 1024])
        if shot: pg2.screenshot(path=shot.replace(".png", "-2x.png"))
    check("no errors on the page", not errors)
    if errors: print(errors)
    b.close()
print("all tests passed" if not failures else "%d FAILED" % failures)
sys.exit(1 if failures else 0)
