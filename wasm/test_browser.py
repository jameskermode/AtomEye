#!/usr/bin/env python3
"""Test the viewer in a real (headless) browser, with real mouse, wheel
and key events on the canvas.

    python wasm/test_browser.py <directory with atomeye-core.mjs>

Needs the `playwright` Python package and Chrome (the installed one is
used; set CHROME to the path of another Chromium-based browser).
"""
import functools
import hashlib
import http.server
import os
import shutil
import sys
import tempfile
import threading

from playwright.sync_api import sync_playwright

here = os.path.dirname(os.path.abspath(__file__))
build = os.path.abspath(sys.argv[1])

PAGE = """<!doctype html>
<html><body style="margin: 20px">
<canvas id="view"></canvas>
<script type="module">
import { createViewer } from "./atomeye.js";
window.lines = [];
window.questions = [];
try {
  const xyz = await (await fetch("si.xyz")).text();
  window.viewer = await createViewer({
    canvas: document.getElementById("view"), xyz, width: 500, height: 400,
    onPrint: (line) => window.lines.push(line),
    prompt: (question, answer) => { window.questions.push(question); return "0.2 0.2 0.3"; },
  });
  window.ready = true;
} catch (e) {
  window.failed = String(e);
}
</script></body></html>
"""

# The notebook widget (the bundle in atomeye_widget/static), with a model
# that does what anywidget's does: Python's numbers arrive as the bytes of
# a DataView, beside the commands they go with. Three views: one given
# the numbers after it is shown, one made afterwards (which does what the
# first did, from the model), and one of a file that has the property.
WIDGET_PAGE = """<!doctype html>
<html><body><div id="live"></div><div id="later"></div><div id="file"></div>
<script type="module">
import widget from "./widget.js";
function model(state) {
  const handlers = {};
  return {
    get: (k) => state[k],
    set: (k, v) => { state[k] = v; },
    save_changes() {},
    send() {},
    on: (e, f) => { (handlers[e] = handlers[e] || []).push(f); },
    off() {},
    change(values) {   // what Python's hold_sync() sends, then the events
      Object.assign(state, values);
      for (const k of Object.keys(values)) (handlers["change:" + k] || []).forEach((f) => f());
    },
  };
}
const pixels = (id) => {
  const c = document.querySelector("#" + id + " canvas");
  return Array.from(c.getContext("2d").getImageData(0, 0, c.width, c.height).data);
};
const same = (a, b) => a.length === b.length && a.every((x, i) => x === b[i]);
try {
  const lines = (await (await fetch("si.xyz")).text()).split("\\n");
  const n = Number(lines[0]);
  const q = Float64Array.from({ length: n }, (_, i) => Math.sin(1.7 * i));
  const plain = lines.slice(0, n + 2).join("\\n") + "\\n";
  const withQ = [lines[0], lines[1].replace("force:R:3", "force:R:3:q:R:1"),
                 ...lines.slice(2, n + 2).map((l, i) => l + " " + q[i])].join("\\n") + "\\n";
  const base = { frame: 0, width: 300, height: 220, startup: null, png: null };
  const m = model({ ...base, xyz: plain, commands: [], values: {} });
  await widget.render({ model: m, el: document.getElementById("live") });
  const before = pixels("live");
  m.change({ values: { "set_aux q": { data: new DataView(q.buffer), cols: 1 } },
             commands: ["set_aux q", "aux_property_coloring q"] });
  await new Promise((r) => requestAnimationFrame(() => requestAnimationFrame(r)));
  await widget.render({ model: m, el: document.getElementById("later") });
  const f = model({ ...base, xyz: withQ, commands: ["aux_property_coloring q"], values: {} });
  await widget.render({ model: f, el: document.getElementById("file") });
  await new Promise((r) => setTimeout(r, 300));
  // a trajectory as AtomEye arrays (what show() sends of ASE Atoms) is
  // shown as the Extended XYZ file it was made from, frame by frame
  const aeb = new DataView(await (await fetch("traj.aeb")).arrayBuffer());
  const trajText = await (await fetch("traj.xyz")).text();
  const ta = model({ ...base, data: aeb, xyz: "", frame: 1, commands: [], values: {} });
  const tx = model({ ...base, data: new DataView(new ArrayBuffer(0)), xyz: trajText, frame: 1,
                     commands: [], values: {} });
  const div = (id) => { const d = document.createElement("div"); d.id = id; document.body.append(d); return d; };
  await widget.render({ model: ta, el: div("ta") });
  await widget.render({ model: tx, el: div("tx") });
  await new Promise((r) => setTimeout(r, 300));
  const binary = [same(pixels("ta"), pixels("tx"))];
  ta.change({ frame: 2 });
  tx.change({ frame: 2 });
  await new Promise((r) => setTimeout(r, 300));
  binary.push(same(pixels("ta"), pixels("tx")));
  window.result = {
    binary,
    changed: !same(before, pixels("live")),
    live: same(pixels("live"), pixels("file")),
    later: same(pixels("later"), pixels("file")),
    log: Array.from(document.querySelectorAll("pre")).map((p) => p.textContent).join("|"),
  };
} catch (e) {
  window.result = { error: String(e && e.stack || e) };
}
</script></body></html>
"""

failures = 0


def check(name, ok, detail=""):
    global failures
    print("%s %s%s" % ("ok  " if ok else "FAIL", name,
                       "  (%s)" % detail if detail else ""))
    failures += not ok


with tempfile.TemporaryDirectory() as root:
    shutil.copy(os.path.join(here, "atomeye.js"), root)
    shutil.copy(os.path.join(build, "atomeye-core.mjs"), root)
    shutil.copy(os.path.join(here, "..", "tests", "si.xyz"), root)
    for name in ("traj.xyz", "traj.aeb"):
        shutil.copy(os.path.join(here, "..", "tests", name), root)
    with open(os.path.join(root, "index.html"), "w") as f:
        f.write(PAGE)
    bundle = os.path.join(here, "python", "atomeye_widget", "static", "widget.js")
    if os.path.exists(bundle):
        shutil.copy(bundle, root)
        with open(os.path.join(root, "widget.html"), "w") as f:
            f.write(WIDGET_PAGE)

    class Quiet(http.server.SimpleHTTPRequestHandler):
        def log_message(self, *args):
            pass
    server = http.server.ThreadingHTTPServer(
        ("127.0.0.1", 0), functools.partial(Quiet, directory=root))
    threading.Thread(target=server.serve_forever, daemon=True).start()

    with sync_playwright() as p:
        chrome = os.environ.get("CHROME")
        browser = p.chromium.launch(
            args=["--no-sandbox"],
            **({"executable_path": chrome} if chrome else {"channel": "chrome"}))
        page = browser.new_page(viewport={"width": 700, "height": 600})
        errors = []
        page.on("pageerror", lambda e: errors.append(str(e)))
        page.goto("http://127.0.0.1:%d/index.html" % server.server_address[1])
        page.wait_for_function("window.ready || window.failed", timeout=60000)
        check("starts", page.evaluate("window.ready === true"),
              page.evaluate("window.failed || ''"))

        canvas = page.locator("#view")
        box = canvas.bounding_box()
        check("canvas has the size asked for",
              (box["width"], box["height"]) == (500, 400), str(box))
        x, y = box["x"] + 250, box["y"] + 200

        def look():
            page.wait_for_timeout(250)   # a few animation frames
            return hashlib.sha1(canvas.screenshot()).hexdigest()

        seen = [look()]

        def changed(name, detail=""):
            seen.append(look())
            check(name, seen[-1] != seen[-2], detail)

        page.mouse.move(x, y)
        page.mouse.down()
        page.mouse.move(x + 60, y + 30, steps=8)
        page.mouse.up()
        changed("dragging rotates")

        page.mouse.wheel(0, -300)
        changed("the wheel moves the viewpoint")

        page.mouse.click(x, y, button="right")
        page.wait_for_timeout(250)
        check("right-click prints information about an atom",
              page.evaluate("window.lines.some((l) => /coordination number/.test(l))"))

        # (the click above also gave the canvas the keyboard)
        page.keyboard.press("d")
        changed("d asks for and changes the background colour",
                str(page.evaluate("window.questions")))
        check("the page was asked for the colour",
              page.evaluate("window.questions.length") == 1)

        page.keyboard.press("Delete")
        changed("Delete shows the next frame")
        check("the next frame was read",
              page.evaluate("window.lines.some((l) => /frame 1 of 2/.test(l))"))

        # "?" shows the keyboard shortcuts instead of going to the viewer
        canvas.focus()
        before = look()
        page.keyboard.press("Shift+Slash")
        page.wait_for_timeout(250)
        check("? shows the keyboard shortcuts", page.evaluate(
            "window.viewer.helpShown && document.querySelectorAll('.atomeye-help kbd').length > 80"
            " && /keyboard shortcuts/.test(document.querySelector('.atomeye-help h2').textContent)"))
        page.keyboard.press("b")   # typed at the list, not at the viewer
        page.keyboard.press("Escape")
        page.wait_for_timeout(250)
        check("Esc closes them and gives the keyboard back",
              page.evaluate("!window.viewer.helpShown && document.activeElement.id === 'view'"))
        check("the view was left alone", look() == before)

        check("commands", page.evaluate(
            "window.viewer.command('no_such_command')") == "unknown command")
        page.evaluate("window.viewer.resize(360, 300)")
        page.wait_for_timeout(250)
        box = canvas.bounding_box()
        check("resize", (box["width"], box["height"]) == (360, 300), str(box))
        check("no JavaScript errors", not errors, "; ".join(errors))

        if os.path.exists(os.path.join(root, "widget.html")):
            page = browser.new_page()
            page.on("pageerror", lambda e: errors.append(str(e)))
            page.goto("http://127.0.0.1:%d/widget.html" % server.server_address[1])
            page.wait_for_function("window.result", timeout=60000)
            result = page.evaluate("window.result")
            shown = bool(result.get("changed") and result.get("live"))
            check("widget: values from Python are shown", shown,
                  "" if shown else str(result))
            check("widget: and by a view made later", bool(result.get("later")),
                  "" if result.get("later") else str(result))
            ok = result.get("binary") == [True, True]
            check("widget: Atoms sent as numbers, and their frames", ok,
                  "" if ok else str(result))
            check("widget: no JavaScript errors", not errors, "; ".join(errors))
        browser.close()
    server.shutdown()

print("%d test(s) failed" % failures if failures else "all tests passed")
sys.exit(1 if failures else 0)
