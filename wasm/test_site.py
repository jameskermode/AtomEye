#!/usr/bin/env python3
"""Open the exported WASM notebook (see the "pages" job of the wasm
workflow) in headless Chrome and check that the AtomEye view appears and
responds: Python (Pyodide), ASE and the widget all run in the browser.

    python wasm/test_site.py <site directory> <screenshot.png>

Needs the `playwright` Python package, Chrome (set CHROME to use another
Chromium-based browser) and network access for Pyodide and its packages.
"""
import functools, hashlib, http.server, os, sys, threading, time
from playwright.sync_api import sync_playwright
site, shot = sys.argv[1], sys.argv[2]
class Quiet(http.server.SimpleHTTPRequestHandler):
    def log_message(self, *a): pass
server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), functools.partial(Quiet, directory=site))
threading.Thread(target=server.serve_forever, daemon=True).start()
FIND = """() => { const f = (r) => { let c = [...r.querySelectorAll('canvas')];
  for (const e of r.querySelectorAll('*')) if (e.shadowRoot) c = c.concat(f(e.shadowRoot)); return c; };
  const c = f(document)[0]; if (!c) return null; const r = c.getBoundingClientRect();
  const d = c.getContext('2d').getImageData(0, 0, c.width, c.height).data; let n = 0;
  for (let i = 0; i < d.length; i += 4) if (d[i] !== 255 || d[i+1] !== 255 || d[i+2] !== 255) n++;
  return {x: r.x, y: r.y, w: r.width, h: r.height, drawn: n}; }"""
with sync_playwright() as p:
    kw = {"proxy": {"server": os.environ["HTTPS_PROXY"]}} if os.environ.get("HTTPS_PROXY") else {}
    chrome = os.environ.get("CHROME")
    b = p.chromium.launch(args=["--no-sandbox", "--disable-dev-shm-usage", "--proxy-bypass-list=127.0.0.1;localhost"],
                          **({"executable_path": chrome} if chrome else {"channel": "chrome"}), **kw)
    pg = b.new_page(viewport={"width": 900, "height": 800})
    crashed = []
    pg.on("crash", lambda *_: crashed.append(1))
    pg.goto("http://127.0.0.1:%d/index.html" % server.server_address[1])
    box, t0 = None, time.time()
    while time.time() - t0 < 300 and not crashed:
        pg.wait_for_timeout(2000)
        box = pg.evaluate(FIND)
        if box and box["drawn"] > 1000: break
    print("after %.0f s:" % (time.time() - t0), box, "crashed" if crashed else "")
    if not box or box["drawn"] < 1000:
        pg.screenshot(path=shot); sys.exit("the viewer did not appear")
    cx, cy = box["x"] + box["w"]/2, box["y"] + box["h"]/2
    before = box["drawn"]
    pg.mouse.move(cx, cy); pg.mouse.down(); pg.mouse.move(cx+80, cy+40, steps=8); pg.mouse.up()
    s = pg.locator("[role=slider]").first
    if s.count():
        s.focus(); pg.keyboard.press("End"); pg.wait_for_timeout(3000)
        pg.locator("select").first.select_option("displacement"); pg.wait_for_timeout(3000)
    pg.screenshot(path=shot)
    print("after interaction:", pg.evaluate(FIND))
    # "?" on the view shows the keyboard shortcuts (inside the widget's
    # shadow root), covering the page; Esc closes them
    HELP = """() => { const f = (r) => { let c = [...r.querySelectorAll('.atomeye-help')];
      for (const e of r.querySelectorAll('*')) if (e.shadowRoot) c = c.concat(f(e.shadowRoot)); return c; };
      const h = f(document)[0]; if (!h) return null; const r = h.getBoundingClientRect();
      return {w: Math.round(r.width), h: Math.round(r.height), keys: h.querySelectorAll('kbd').length,
              color: getComputedStyle(h).backgroundColor}; }"""
    pg.mouse.click(cx, cy)
    pg.keyboard.press("Shift+Slash"); pg.wait_for_timeout(500)
    help_ = pg.evaluate(HELP)
    print("shortcuts:", help_)
    pg.screenshot(path=shot.replace(".png", "-shortcuts.png"))
    if not help_ or help_["keys"] < 80 or help_["w"] < 300 or help_["color"] != "rgb(17, 17, 17)":
        sys.exit("the keyboard shortcuts did not appear")
    pg.keyboard.press("Escape"); pg.wait_for_timeout(300)
    if pg.evaluate(HELP):
        sys.exit("the keyboard shortcuts did not close")
    b.close()
