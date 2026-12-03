# AtomEye in the browser

The viewer compiled to WebAssembly with Emscripten, a small JavaScript
module that connects it to a `<canvas>`, and a notebook widget for marimo
and Jupyter built on those.

| File | What it is |
| --- | --- |
| `emscripten.cross` | Meson cross file |
| `build.sh` | builds everything below |
| `atomeye.js` | `createViewer({canvas, xyz, ...})`: canvas, mouse, touch, keys, commands, and the keyboard shortcuts list shown by `?`, whose keys can be clicked or tapped |
| `widget.js` | [anywidget](https://anywidget.dev) front-end using `atomeye.js` |
| `python/` | the pure-Python package `atomeye-widget` |
| `test.mjs` | tests of the WebAssembly viewer, run under Node |
| `examples/marimo_demo.py` | a marimo app using the widget |
| `examples/viewer.html` | the viewer on a plain page, with diagnostics; [live](https://jameskermode.github.io/AtomEye/viewer.html) |
| `app/` | the viewer as an installable, full-screen web application for tablets: touch, files (Extended XYZ, CFG, PDB, NetCDF, and through ASE in Pyodide what ASE reads) from the device or a URL, frame slider, offline; [live](https://jameskermode.github.io/AtomEye/app/) |
| `test_app.py`, `test_viewer_page.py`, `test_browser.py`, `test_site.py` | tests of the pages in headless Chrome |
| `../tools/atomeye-serve` | serves `app/` together with a directory of configurations, for use through an ssh tunnel; tested by `test_serve.py` |
| `debug_overlay.html` | added to the published notebook: `?debug` shows errors on the page |

A live copy of the example, running entirely in the browser (Python
included, through Pyodide), is at
<https://jameskermode.github.io/AtomEye/>; it is published by the `wasm`
workflow from `examples/marimo_demo.py`.

## Building

With the [Emscripten SDK](https://emscripten.org) activated (`emcc` on the
`PATH`), Meson, Ninja, Python with `pyleri`, and Node.js:

```sh
git submodule update --init --recursive
wasm/build.sh                      # build directory: build-wasm
node wasm/test.mjs build-wasm
pip install wasm/python            # the widget, with the bundle just built
marimo run wasm/examples/marimo_demo.py
```

This gives `build-wasm/atomeye-core.mjs`, an ES module with the
WebAssembly embedded, and `python/atomeye_widget/static/widget.js`, the
single file anywidget loads. zlib, libpng and libjpeg come from Emscripten's
ports and PCRE2 (for Extended XYZ) from a Meson wrap; GSL, LAPACK, a line
editor and threads are not needed.

## How it works

It is the ordinary viewer, built with `-Dwindow_system=wasm`. That selects
a fourth window backend, `AX/AXwasm.c`, beside X11, SDL3 and none: the
"window" is a framebuffer the page reads, and events are put into its queue
by exported functions rather than read from a window system.

A browser cannot run the viewer's endless event loop, so under this backend
`main()` returns once the first configuration is loaded and the page drives
it instead (`A3/cui.c`):

- `atomeye_wasm_step()`, called on every animation frame, handles queued
  events and repaints if anything changed;
- `atomeye_wasm_command(line)` runs a command as if typed at the prompt;
- `atomeye_wasm_mouse/wheel/key/resize()` queue events;
- `atomeye_wasm_pixels/width/height/frame()` describe the current frame;
- `atomeye_wasm_frames()` says how many frames the trajectory read last has.

Everything else - rendering, key bindings, commands, Extended XYZ reading,
captures (to Emscripten's in-memory filesystem) - is the same code as on
the desktop, and the frames are pixel for pixel the same as the native
viewer's.

Differences from the desktop: one view per viewer (no `clone`/`new`; create
another widget), `close`/`quit` are refused, commands that ask for an
argument when started from the keyboard ask with a browser prompt, and
captures that run external programs (EPS conversion, shell viewers) do not
work.
