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
    with open(os.path.join(root, "index.html"), "w") as f:
        f.write(PAGE)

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
        browser.close()
    server.shutdown()

print("%d test(s) failed" % failures if failures else "all tests passed")
sys.exit(1 if failures else 0)
