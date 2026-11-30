// AtomEye in the browser: glue between a <canvas> and the WebAssembly
// build of the viewer (atomeye-core.mjs, built with Meson; see README.md).
//
//   import { createViewer } from "./atomeye.js";
//   const viewer = await createViewer({ canvas, xyz: extendedXyzText });
//   viewer.command("aux_property_coloring 0");
//
// The viewer draws into its own framebuffer, which is copied to the
// canvas whenever it changes; mouse and key events on the canvas are
// passed on with the meaning they have in AtomEye on the desktop.

import createAtomEyeCore from "./atomeye-core.mjs";

// X key symbols (AX/AXkeysym.h) of the keys without modifiers, by
// KeyboardEvent.code. Letters, digits and function keys are added below.
const KEYSYMS = {
  Space: 0x20, Quote: 0x27, Comma: 0x2c, Minus: 0x2d, Period: 0x2e,
  Slash: 0x2f, Semicolon: 0x3b, Equal: 0x3d, BracketLeft: 0x5b,
  Backslash: 0x5c, BracketRight: 0x5d, Backquote: 0x60,
  Backspace: 0xff08, Tab: 0xff09, Enter: 0xff0d, Pause: 0xff13,
  ScrollLock: 0xff14, Escape: 0xff1b, Home: 0xff50, ArrowLeft: 0xff51,
  ArrowUp: 0xff52, ArrowRight: 0xff53, ArrowDown: 0xff54, PageUp: 0xff55,
  PageDown: 0xff56, End: 0xff57, Insert: 0xff63, Delete: 0xffff,
  NumpadEnter: 0xff8d, NumpadMultiply: 0xffaa, NumpadAdd: 0xffab,
  NumpadSubtract: 0xffad, NumpadDecimal: 0xffae, NumpadDivide: 0xffaf,
};
for (let i = 0; i < 26; i++)
  KEYSYMS["Key" + String.fromCharCode(65 + i)] = 0x61 + i;
for (let i = 0; i < 10; i++) {
  KEYSYMS["Digit" + i] = 0x30 + i;
  KEYSYMS["Numpad" + i] = 0xffb0 + i;
}
for (let i = 1; i <= 12; i++) KEYSYMS["F" + i] = 0xffbd + i;

export function keysym(code) {
  return KEYSYMS[code] || 0;
}

function modifiers(e) {
  return (
    (e.shiftKey ? 1 : 0) | (e.ctrlKey ? 2 : 0) | (e.altKey ? 4 : 0) |
    (e.metaKey ? 8 : 0) |
    (e.getModifierState && e.getModifierState("CapsLock") ? 16 : 0)
  );
}

const WORK = "/work";

// Options:
//   canvas    where to draw; without one nothing is shown, but everything
//             else works (pixels(), command(), ...), e.g. under Node
//   xyz       extended XYZ text of one or more frames to start with
//   frame     which frame to show first (default 0)
//   width, height   size in pixels (default 600 x 450)
//   onPrint   called with each line the viewer prints (default console.log)
//   prompt    (question, default) => answer, for commands that ask for
//             an argument when started from the keyboard (default
//             window.prompt)
//   animate   run the frame loop with requestAnimationFrame (default: yes
//             if there is a canvas); otherwise call step() yourself
export async function createViewer(options = {}) {
  const canvas = options.canvas || null;
  const onPrint = options.onPrint || ((line) => console.log(line));
  let width = options.width || 600;
  let height = options.height || 450;

  const core = await createAtomEyeCore({
    print: onPrint,
    printErr: onPrint,
    atomeyePrompt:
      options.prompt ||
      ((question, answer) =>
        typeof window !== "undefined" && window.prompt
          ? window.prompt(question, answer)
          : answer),
  });
  const runCommand = core.cwrap("atomeye_wasm_command", "string", ["string"]);
  core.FS.mkdir(WORK);
  core.FS.chdir(WORK);

  let started = false, destroyed = false, serial = 0, current = null;
  let shown = -1, raf = 0, context = null, image = null;
  const listeners = [];

  function writeConfig(xyz) {
    const path = `${WORK}/config${serial++}.xyz`;
    core.FS.writeFile(path, xyz);
    if (current) {
      try { core.FS.unlink(current); } catch (e) { /* already gone */ }
    }
    current = path;
    return path;
  }

  // Copy the framebuffer to the canvas if it has changed.
  function draw() {
    const frame = core._atomeye_wasm_frame();
    if (!canvas || frame === shown) return;
    shown = frame;
    const w = core._atomeye_wasm_width(), h = core._atomeye_wasm_height();
    if (!w || !h) return;
    if (canvas.width !== w || canvas.height !== h) {
      canvas.width = w;
      canvas.height = h;
      image = null;
    }
    if (!context) context = canvas.getContext("2d");
    if (!image) image = context.createImageData(w, h);
    const p = core._atomeye_wasm_pixels();
    // (the heap may have been replaced if the memory has grown)
    image.data.set(core.HEAPU8.subarray(p, p + 4 * w * h));
    context.putImageData(image, 0, 0);
  }

  const viewer = {
    core,

    // Show (a frame of) new extended XYZ text. Returns "" or an error.
    load(xyz, frame = 0) {
      const path = writeConfig(xyz);
      if (!started) {
        core._atomeye_wasm_resize(width, height);
        try {
          core.callMain(["-nostdin", `${path}:${frame}`]);
        } catch (e) {
          return `AtomEye could not start: ${e.message || e}`;
        }
        if (core._atomeye_wasm_step() < 0)
          return "AtomEye could not read the configuration";
        started = true;
        draw();
        return "";
      }
      return viewer.command(`load_config ${path}:${frame}`);
    },

    // Show another frame of the text passed to load().
    frame(index) {
      if (!started) return "nothing is loaded";
      return viewer.command(`load_config ${current}:${index}`);
    },

    // Run a command as if typed at AtomEye's prompt; returns "" or the
    // viewer's message (usually an error).
    command(line) {
      if (!started) return "nothing is loaded";
      const message = runCommand(line);
      viewer.step();
      return message;
    },

    // Handle pending events and repaint if needed; returns whether a new
    // frame was shown. Called for you on every animation frame.
    step() {
      if (!started || destroyed) return false;
      const before = core._atomeye_wasm_frame();
      core._atomeye_wasm_step();
      draw();
      return core._atomeye_wasm_frame() !== before;
    },

    resize(w, h) {
      width = w;
      height = h;
      if (started) {
        core._atomeye_wasm_resize(w, h);
        viewer.step();
      }
    },

    get width() { return started ? core._atomeye_wasm_width() : width; },
    get height() { return started ? core._atomeye_wasm_height() : height; },

    // The current frame as R,G,B,A bytes (a copy).
    pixels() {
      const p = core._atomeye_wasm_pixels();
      const n = 4 * core._atomeye_wasm_width() * core._atomeye_wasm_height();
      return core.HEAPU8.slice(p, p + n);
    },

    // Files the viewer writes (capture_png and so on) land in an
    // in-memory filesystem; relative names are relative to /work.
    readFile(path) {
      return core.FS.readFile(path);
    },

    destroy() {
      destroyed = true;
      if (raf) cancelAnimationFrame(raf);
      for (const [target, type, handler] of listeners)
        target.removeEventListener(type, handler);
    },
  };

  if (canvas) {
    const listen = (target, type, handler, opts) => {
      target.addEventListener(type, handler, opts);
      listeners.push([target, type, handler]);
    };
    const position = (e) => {
      const r = canvas.getBoundingClientRect();
      return [
        Math.round(((e.clientX - r.left) * canvas.width) / (r.width || 1)),
        Math.round(((e.clientY - r.top) * canvas.height) / (r.height || 1)),
      ];
    };
    // DOM buttons 0, 1, 2 are left, middle, right: X buttons 1, 2, 3
    const mouse = (kind) => (e) => {
      if (!started) return;
      const [x, y] = position(e);
      core._atomeye_wasm_mouse(
        kind, x, y, e.button + 1, e.buttons, modifiers(e), e.timeStamp);
      if (kind === 1) {
        canvas.focus({ preventScroll: true });
        if (canvas.setPointerCapture && e.pointerId !== undefined)
          canvas.setPointerCapture(e.pointerId);
      }
      e.preventDefault();
    };
    canvas.tabIndex = canvas.tabIndex < 0 ? 0 : canvas.tabIndex;
    canvas.style.touchAction = "none";
    listen(canvas, "pointerdown", mouse(1));
    listen(canvas, "pointermove", mouse(0));
    listen(canvas, "pointerup", mouse(2));
    listen(canvas, "contextmenu", (e) => e.preventDefault());
    listen(canvas, "wheel", (e) => {
      if (!started || !e.deltaY) return;
      const [x, y] = position(e);
      core._atomeye_wasm_wheel(x, y, e.deltaY < 0 ? 1 : -1, modifiers(e),
                               e.timeStamp);
      e.preventDefault();
    }, { passive: false });
    listen(canvas, "keydown", (e) => {
      const sym = keysym(e.code);
      // leave the browser its own shortcuts (Cmd-R and the like)
      if (!started || !sym || e.metaKey) return;
      core._atomeye_wasm_key(sym, modifiers(e), e.timeStamp);
      e.preventDefault();
      e.stopPropagation();
    });
  }

  const animate = options.animate !== undefined ? options.animate : !!canvas;
  if (animate && typeof requestAnimationFrame !== "undefined") {
    const tick = () => {
      if (destroyed) return;
      viewer.step();
      raf = requestAnimationFrame(tick);
    };
    raf = requestAnimationFrame(tick);
  }

  if (options.xyz) {
    const message = viewer.load(options.xyz, options.frame || 0);
    if (message) throw new Error(message);
  }
  return viewer;
}
