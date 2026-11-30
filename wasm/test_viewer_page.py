#!/usr/bin/env python3
"""Test the plain viewer page (wasm/examples/viewer.html) in headless
Chrome, including the touch gestures, with synthetic touch pointers.

    python wasm/test_viewer_page.py <site directory>

The directory has viewer.html, atomeye.js, atomeye-core.mjs and demo.xyz
(a two-frame Extended XYZ file), as put together by the wasm workflow.
"""
import functools, http.server, os, sys, threading
from playwright.sync_api import sync_playwright
site = sys.argv[1]
class Quiet(http.server.SimpleHTTPRequestHandler):
    def log_message(self, *a): pass
srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), functools.partial(Quiet, directory=site))
threading.Thread(target=srv.serve_forever, daemon=True).start()
HASH = "() => { const c = document.getElementById('view'); const d = c.getContext('2d').getImageData(0,0,c.width,c.height).data; let h = 0; for (let i = 0; i < d.length; i += 4) h = (h*31 + d[i] + 3*d[i+1]) >>> 0; return h; }"
TOUCH = """async (moves) => { const c = document.getElementById('view'); const r = c.getBoundingClientRect();
  const ev = (t, id, x, y) => c.dispatchEvent(new PointerEvent(t, {pointerId: id, pointerType: 'touch', clientX: r.left + x, clientY: r.top + y, button: t === 'pointermove' ? -1 : 0, buttons: t === 'pointerup' ? 0 : 1, bubbles: true, cancelable: true}));
  for (const [t, id, x, y, wait] of moves) { ev(t, id, x, y); await new Promise(res => wait ? setTimeout(res, wait) : requestAnimationFrame(res)); }
  await new Promise(res => setTimeout(res, 200)); }"""
failures = 0
def check(name, ok):
    global failures
    print("ok  " if ok else "FAIL", name)
    failures += not ok

with sync_playwright() as p:
    kw = {"proxy": {"server": os.environ["HTTPS_PROXY"], "bypass": "127.0.0.1"}} if os.environ.get("HTTPS_PROXY") else {}
    chrome = os.environ.get("CHROME")
    b = p.chromium.launch(args=["--no-sandbox"], **({"executable_path": chrome} if chrome else {"channel": "chrome"}), **kw)
    ctx = b.new_context(viewport={"width": 800, "height": 1000}, has_touch=True)
    pg = ctx.new_page()
    pg.goto("http://127.0.0.1:%d/viewer.html" % srv.server_address[1])
    try: pg.wait_for_function("window.viewer", timeout=30000)
    except Exception: print("NOT STARTED; errors:", repr(pg.evaluate("document.getElementById('errors').textContent")), pg.evaluate("document.getElementById('diagnostics').innerText")); sys.exit(1)
    pg.wait_for_timeout(2500)
    print(pg.evaluate("[...document.querySelectorAll('#diagnostics tr')].map(r => r.cells[0].textContent + ': ' + r.cells[1].textContent + ' ' + r.cells[2].textContent.slice(0,60)).join('\\n')"))
    hs = [pg.evaluate(HASH)]
    def step(name, moves):
        pg.evaluate(TOUCH, moves); hs.append(pg.evaluate(HASH)); check(name, hs[-1] != hs[-2])
    step("one-finger drag", [["pointerdown",1,300,200]] + [["pointermove",1,300+8*i,200+4*i] for i in range(1,9)] + [["pointerup",1,364,232]])
    step("pinch out", [["pointerdown",1,250,200],["pointerdown",2,350,200]] + sum([[["pointermove",1,250-6*i,200],["pointermove",2,350+6*i,200]] for i in range(1,9)], []) + [["pointerup",1,202,200],["pointerup",2,398,200]])
    step("two-finger pan", [["pointerdown",1,250,200],["pointerdown",2,350,200]] + sum([[["pointermove",1,250+6*i,200+5*i],["pointermove",2,350+6*i,200+5*i]] for i in range(1,9)], []) + [["pointerup",1,298,240],["pointerup",2,398,240]])
    n0 = pg.evaluate("document.getElementById('log').textContent.length")
    pg.evaluate(TOUCH, [["pointerdown",1,300,225,900],["pointerup",1,300,225]])
    check("holding a finger still gives atom information", "coordination number" in pg.evaluate("document.getElementById('log').textContent")[n0:])
    pg.click("#next"); pg.wait_for_timeout(300); hs.append(pg.evaluate(HASH)); check("next frame button", hs[-1] != hs[-2])
    pg.fill("#command", "nonsense"); pg.click("#command-form button"); pg.wait_for_timeout(200)
    check("errors are shown on the page", pg.evaluate("document.getElementById('errors').textContent") == "nonsense: unknown command\n")
    pg.click("#help"); pg.wait_for_timeout(200)
    check("the shortcuts button shows the cheat sheet", pg.evaluate("window.viewer.helpShown && document.querySelectorAll('.atomeye-help section').length === 6"))
    pg.mouse.click(4, 4); pg.wait_for_timeout(200)
    check("clicking beside it closes it", not pg.evaluate("window.viewer.helpShown"))
    check("nothing failed in the diagnostics", pg.evaluate("document.querySelectorAll('#diagnostics .bad').length") == 0)
    b.close()
sys.exit(1 if failures else 0)
