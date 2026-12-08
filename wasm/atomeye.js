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

// The names keys have in the cheat sheet, as KeyboardEvent.code
const KEY_NAMES = {
  "←": "ArrowLeft", "→": "ArrowRight", "↑": "ArrowUp", "↓": "ArrowDown",
  PgUp: "PageUp", PgDn: "PageDown", Home: "Home", End: "End",
  Delete: "Delete", Insert: "Insert", Tab: "Tab", Esc: "Escape",
  Enter: "Enter", Backspace: "Backspace", Space: "Space",
  ",": "Comma", ".": "Period", "/": "Slash", "−": "Minus", "-": "Minus",
  "=": "Equal", ";": "Semicolon",
};
const MODIFIER_NAMES = { Shift: 1, Ctrl: 2, Alt: 4 };

// "Shift+PgUp", "Alt+3", "B", "F10" ... as [key symbol, modifiers], or
// null if that is not a key the viewer knows.
export function parseKey(name) {
  const parts = String(name).split("+");
  const last = parts.pop();
  let mods = 0;
  for (const part of parts) {
    if (!MODIFIER_NAMES[part]) return null;
    mods |= MODIFIER_NAMES[part];
  }
  let code = KEY_NAMES[last];
  if (!code && /^[A-Za-z]$/.test(last)) code = "Key" + last.toUpperCase();
  if (!code && /^[0-9]$/.test(last)) code = "Digit" + last;
  if (!code && /^F([1-9]|1[0-2])$/.test(last)) code = last;
  const sym = code ? keysym(code) : 0;
  return sym ? [sym, mods] : null;
}

function modifiers(e) {
  return (
    (e.shiftKey ? 1 : 0) | (e.ctrlKey ? 2 : 0) | (e.altKey ? 4 : 0) |
    (e.metaKey ? 8 : 0) |
    (e.getModifierState && e.getModifierState("CapsLock") ? 16 : 0)
  );
}

// The keyboard shortcuts cheat sheet shown by "?": the default key
// bindings of AtomEye 3 (the table in A3/cui.c, documented on the AtomEye
// pages in doc/), less what makes no sense in a browser (more windows,
// external viewers). Each entry is [keys, what they do]; "|" separates
// alternatives and "+" keys pressed together.
export const SHORTCUTS = [
  ["Mouse and touch", [
    ["Drag", "rotate"],
    ["Shift+Drag", "translate (in crystal mode: shift the crystal through its periodic boundaries)"],
    ["Ctrl+Drag", "translate"],
    ["Right-drag|Wheel", "move towards or away from the anchor"],
    ["Right-click", "information about an atom or bond, which becomes the anchor"],
    ["Touch", "one finger rotates, two translate, pinch moves in and out, hold for information"],
  ]],
  ["View", [
    ["←|→|↑|↓", "rotate"],
    ["Shift+↑|↓", "rotate in the plane of the screen"],
    ["Ctrl+←|→|↑|↓", "translate"],
    ["Ctrl+Shift+↑|↓", "move towards or away"],
    ["Alt+PgUp|PgDn", "advance the viewpoint"],
    ["Shift+Home|End", "widen or narrow the view angle"],
    ["Tab", "parallel or perspective projection"],
    ["U", "make the view upright again"],
    ["A", "look at the anchor"],
    ["W", "put the anchor back at the centre of the cell"],
    ["G", "move the observer to a position"],
    ["F|F8", "find an atom by its index"],
    ["0|…|9", "gear: how much each key press changes things"],
    ["Ctrl+S", "resize the view"],
  ]],
  ["Atoms, bonds and cell", [
    ["PgUp|PgDn", "larger or smaller atoms"],
    ["B", "show or hide bonds"],
    ["Home|End", "thicker or thinner bonds"],
    ["R", "choose a pair of species to change its bond cutoff; then Ctrl+Home and Ctrl+End change it and Enter finishes"],
    ["I", "how the cell is drawn"],
    ["X", "crystal mode on or off (periodic boundaries)"],
    ["Alt+←|→|↑|↓", "shift the crystal through its periodic boundaries"],
    ["Alt+Shift+↑|↓", "the same along the third cell vector"],
    ["T", "put the crystal origin at a position"],
    ["Z|Shift+Z", "crystal origin at zero, or at the middle of the cell"],
    ["D", "background colour"],
  ]],
  ["Cutting planes", [
    ["Shift+0|…|9|A|…|F", "define cutting plane 0 to f"],
    ["Shift+←|→", "move the last plane"],
    ["Shift+P", "flip it"],
    ["Shift+I", "how its edge is drawn"],
    ["Ctrl+Shift+0|…|F", "move that plane to the anchor"],
    ["Alt+Shift+0|…|F", "delete that plane"],
  ]],
  ["Frames and measurements", [
    ["Delete|Insert", "next or previous frame"],
    ["Ctrl+Delete|Insert", "last or first frame"],
    ["F10", "read the configuration again"],
    [",", "distance between the last two atoms clicked"],
    [".", "angle between the last three"],
    ["/", "dihedral angle of the last four"],
    ["?|F1", "this list (Esc closes it)"],
  ]],
  ["Colouring", [
    ["L", "by element"],
    ["O", "by element, undoing colour changes"],
    ["K", "by coordination number"],
    ["Alt+0|…|9", "by per-atom property 0 to 9"],
    ["Alt+A|…|F", "by property 10 to 15"],
    ["Ctrl+G|…|J", "by property 16 to 19"],
    ["Ctrl+0|…|9", "by property 20 to 29"],
    ["Ctrl+K|L", "by property 30 or 31"],
    ["Alt+G", "by local shear strain (Shift+G: with or without the mean)"],
    ["Alt+H", "by central symmetry (Shift+H: number of neighbours used)"],
    ["Alt+−|=", "previous or next colour map (Alt+M: choose one)"],
    ["Shift+PgUp|PgDn", "raise or lower the upper threshold of the colour scale"],
    ["Ctrl+PgUp|PgDn", "raise or lower the lower threshold"],
    ["Shift+T", "type in both thresholds"],
    ["Ctrl+R", "reset the thresholds"],
    ["Ctrl+T", "keep the thresholds when the configuration changes, or not"],
    ["Ctrl+A", "hide atoms outside the thresholds, or show them saturated"],
    ["F3", "scratch colouring: stripes that stay with the atoms (F2: redo them here)"],
    ["Esc", "take this configuration as the reference for strain"],
    ["F11|F12", "load per-atom properties, or a colour patch, from a file"],
  ]],
];

const SHORTCUTS_NOTE =
  "Alt can also be Caps Lock. On a laptop without these keys: " +
  "Fn+↑/↓ is PgUp/PgDn, Fn+←/→ is Home/End and Fn+Backspace is Delete. " +
  "Click on the view first to give it the keyboard, or click or tap a " +
  "key in this list to press it. What the viewer prints (atom " +
  "information, measurements) appears in its output.";

// What "…" stands for between two keys of a row
function keyRange(from, to) {
  const all = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ";
  const a = all.indexOf(from), b = all.indexOf(to);
  return a >= 0 && b > a ? all.slice(a, b + 1).split("") : [];
}

const SHORTCUTS_CSS = `
.atomeye-help-backdrop { position: fixed; inset: 0; z-index: 2147483000;
  background: rgba(0, 0, 0, 0.55); display: flex; align-items: center;
  justify-content: center; padding: 16px; box-sizing: border-box; }
.atomeye-help { background: #111; color: #f2f2f2; border-radius: 10px;
  box-shadow: 0 12px 40px rgba(0, 0, 0, 0.6); max-width: 1160px;
  width: 100%; max-height: 100%; overflow: auto; box-sizing: border-box;
  padding: 18px 22px 16px; outline: none; text-align: left;
  font: 13px/1.45 system-ui, -apple-system, "Segoe UI", sans-serif; }
.atomeye-help h2 { margin: 0 0 12px; font-size: 17px; font-weight: 600;
  color: #fff; display: flex; justify-content: flex-start;
  gap: 14px; align-items: center; }
.atomeye-help button { background: none; border: 1px solid #555;
  color: #ddd; border-radius: 5px; font: 12px/1.5 inherit; font-size: 12px; padding: 1px 9px;
  cursor: pointer; }
.atomeye-help button:hover { border-color: #aaa; color: #fff; }
.atomeye-help-columns { columns: 320px 3; column-gap: 28px; }
.atomeye-help section { break-inside: avoid; margin: 0 0 14px; }
.atomeye-help h3 { margin: 0 0 5px; font-size: 11px; font-weight: 600;
  letter-spacing: 0.08em; text-transform: uppercase; color: #9ecbff; }
.atomeye-help dl { margin: 0; display: grid;
  grid-template-columns: max-content 1fr; gap: 3px 12px; }
.atomeye-help dt { white-space: nowrap; text-align: right; color: #888; }
.atomeye-help dd { margin: 0; color: #e6e6e6; }
.atomeye-help kbd { display: inline-block; min-width: 1.1em;
  padding: 0 5px; margin: 0 1px; border: 1px solid #666;
  border-bottom-width: 2px; border-radius: 4px; background: #262626;
  color: #fff; text-align: center;
  font: 11.5px/1.5 ui-monospace, SFMono-Regular, Menlo, Consolas, monospace; }
.atomeye-help p { margin: 4px 0 0; color: #999; font-size: 12px; }
.atomeye-help kbd[data-key], .atomeye-help [data-range] { cursor: pointer;
  -webkit-tap-highlight-color: transparent; user-select: none;
  -webkit-user-select: none; }
.atomeye-help kbd[data-key]:hover { border-color: #9ecbff; }
.atomeye-help kbd[data-key]:active { background: #9ecbff; color: #111; }
.atomeye-help [data-range] { color: #9ecbff; padding: 0 3px; }
@media (pointer: coarse) {
  .atomeye-help { font-size: 15px; }
  .atomeye-help dl { gap: 7px 12px; }
  .atomeye-help kbd { font-size: 14px; padding: 2px 8px; min-width: 1.3em; }
}
`;

// Build the cheat sheet in the document (or shadow root) the canvas is in.
function createHelp(canvas, onClose, onKey) {
  const doc = canvas.ownerDocument;
  const root = canvas.getRootNode && canvas.getRootNode();
  const host = root && root !== doc && root.appendChild ? root : doc.body;
  const el = (tag, className, text) => {
    const node = doc.createElement(tag);
    if (className) node.className = className;
    if (text !== undefined) node.textContent = text;
    return node;
  };
  const backdrop = el("div", "atomeye-help-backdrop");
  backdrop.append(el("style", "", SHORTCUTS_CSS));
  const panel = el("div", "atomeye-help");
  panel.tabIndex = -1;
  panel.setAttribute("role", "dialog");
  panel.setAttribute("aria-label", "AtomEye keyboard shortcuts");
  const title = el("h2", "", "AtomEye keyboard shortcuts");
  const close = el("button", "", "Esc");
  close.title = "Close";
  title.append(close);
  const columns = el("div", "atomeye-help-columns");
  for (const [name, entries] of SHORTCUTS) {
    const section = el("section");
    section.append(el("h3", "", name));
    const list = el("dl");
    for (const [keys, text] of entries) {
      const dt = el("dt");
      // the modifiers of the first alternative go with the others too:
      // "Shift+↑|↓" is Shift+↑ and Shift+↓
      const combos = keys.split("|");
      const held = combos[0].split("+").slice(0, -1)
        .filter((key) => MODIFIER_NAMES[key]);
      const press = (key) => [...held, key].join("+");
      combos.forEach((combo, i) => {
        if (i) dt.append(" ");
        combo.split("+").forEach((key, j) => {
          if (j) dt.append("+");
          if (key === "…") {
            // the keys in between: ask which
            const range = keyRange(
              (combos[i - 1] || "").split("+").pop(), combos[i + 1]);
            const dots = el("span", "", key);
            if (range.length) {
              dots.dataset.range = range.join("");
              dots.dataset.held = held.join("+");
            }
            dt.append(dots);
          } else if (/^(Drag|Right-drag|Right-click|Wheel|Touch)$/.test(key)) {
            dt.append(key);  // words are not keys
          } else {
            const cap = el("kbd", "", key);
            if (!MODIFIER_NAMES[key] && parseKey(press(key)))
              cap.dataset.key = press(key);
            dt.append(cap);
          }
        });
      });
      // keys named in the description can be pressed as well
      const dd = el("dd");
      const named = /((?:(?:Shift|Ctrl|Alt)\+)+(?:Home|End|PgUp|PgDn|[A-Z0-9]\b)|\bF(?:1[0-2]|[1-9])\b|\bEnter\b)/;
      text.split(named).forEach((piece, i) => {
        if (i % 2 && parseKey(piece)) {
          const cap = el("kbd", "", piece);
          cap.dataset.key = piece;
          dd.append(cap);
        } else dd.append(piece);
      });
      list.append(dt, dd);
    }
    section.append(list);
    columns.append(section);
  }
  panel.append(title, columns, el("p", "", SHORTCUTS_NOTE));
  backdrop.append(panel);
  backdrop.addEventListener("click", (e) => {
    if (e.target === backdrop || e.target === close) return onClose();
    const data = e.target.dataset || {};
    let key = data.key;
    if (data.range) {
      const win = doc.defaultView;
      const answer = win && win.prompt
        ? win.prompt(`Which key (${data.range[0]} to ${data.range.slice(-1)})?`, "")
        : null;
      const chosen = (answer || "").trim().toUpperCase();
      if (chosen.length !== 1 || !data.range.includes(chosen)) return;
      key = (data.held ? data.held + "+" : "") + chosen;
    }
    if (key) onKey(key);
  });
  panel.addEventListener("keydown", (e) => {
    if (e.key === "Escape" || e.key === "?" || e.key === "F1") {
      onClose();
      e.preventDefault();
    }
    // keys typed here are not for the page behind
    e.stopPropagation();
  });
  host.append(backdrop);
  panel.focus({ preventScroll: true });
  return backdrop;
}

const WORK = "/work";

// Whether a file of this name is a LAMMPS dump, as the viewer decides it
// (Atoms/Lammps.c): .lammpstrj, .lammpsdump, .dump, or dump.<anything>
// that does not say it is something else
export function isLammps(path) {
  const name = path.split(/[\\/]/).pop();
  return /\.(lammpstrj|lammpsdump|dump)$/i.test(name) ||
    (/^dump\.[^:]/i.test(name) &&
     !/\.(xyz|extxyz|nc|cfg|pdb|gz|bz2|zip|png|jpg|eps|idx|aeb)/i.test(name.slice(4)));
}

// The number of frames in Extended XYZ text (each: a line with the
// number of atoms, a comment line, and a line per atom).
export function countFrames(xyz) {
  let frames = 0, at = 0;
  // move past a line; false if there was none left
  const skip = () => {
    if (at >= xyz.length) return false;
    const end = xyz.indexOf("\n", at);
    at = end < 0 ? xyz.length : end + 1;
    return true;
  };
  for (;;) {
    let start = at;
    while (skip() && !xyz.slice(start, at).trim()) start = at;
    const line = xyz.slice(start, at).trim();
    if (!/^\d+$/.test(line)) break;
    let lines = parseInt(line, 10) + 1;  // the comment and the atoms
    while (lines > 0 && skip()) lines--;
    if (lines > 0) break;  // cut short
    frames++;
  }
  return frames;
}

// The same count for a file that arrives a piece at a time, as bytes:
// push(bytes) takes the next piece and returns how many whole frames
// there are so far; end() counts a last frame whose last line has no
// end, once all of the file has come.
export function frameCounter() {
  let frames = 0;
  let need = 0;      // lines still to come of the frame begun; -1: no more frames
  let line = [];     // the bytes so far of a line that says how many atoms
  let open = false;  // is there a line begun and not ended?
  return {
    get frames() { return frames; },
    push(bytes) {
      let i = 0;
      while (i < bytes.length && need >= 0) {
        if (need === 0) {
          const c = bytes[i++];
          if (c !== 10) {
            if (line.length < 32) line.push(c);
            continue;
          }
          const text = String.fromCharCode(...line).trim();
          line = [];
          if (text) need = /^\d+$/.test(text) ? parseInt(text, 10) + 1 : -1;
        } else {
          const end = bytes.indexOf(10, i);
          if (end < 0) {
            open = true;
            break;
          }
          i = end + 1;
          open = false;
          if (--need === 0) frames++;
        }
      }
      return frames;
    },
    end() {
      if (need === 1 && open) {
        need = 0;
        open = false;
        frames++;
      }
      return frames;
    },
  };
}

// What a new viewer does first, as a script of AtomEye commands (as the
// desktop viewer runs ~/.A): atoms at a third of their usual size and
// bonds drawn, so that the structure can be seen straight away rather
// than a block of touching spheres. The "startup" option replaces it; an
// empty string gives AtomEye's own defaults.
export const DEFAULT_STARTUP = `change_atom_r_ratio -2
toggle_bond_mode
`;

// What a command being typed becomes when Tab is pressed, and the names
// it could still be if that is more than one: [text, [names]].
export function completeCommand(typed, names) {
  if (/\s/.test(typed.trimStart())) return [typed, []];
  const word = typed.trim();
  const fits = names.filter((n) => n.startsWith(word)).sort();
  if (!fits.length) return [typed, []];
  if (fits.length === 1) return [fits[0] + " ", []];
  let common = fits[0];
  for (const n of fits)
    while (!n.startsWith(common)) common = common.slice(0, -1);
  return [common, fits];
}

// The mouse, touches, the wheel and the keyboard on a canvas, handed on
// as the events of a window: input.mouse(kind, x, y, button, buttons,
// modifiers, ms), input.wheel(x, y, direction, modifiers, ms) and
// input.key(keysym, modifiers, ms) with the arguments of
// atomeye_wasm_mouse() and the others (AX/AXwasm.c), which are also
// those of the viewer's "event" command; input.started() says whether
// there is a viewer to take them, and input.help() shows the cheat
// sheet. Returns a function that takes the listeners off again.
function connectInput(canvas, input) {
  const listeners = [];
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
  const capture = (e) => {
    canvas.focus({ preventScroll: true });
    try {
      if (canvas.setPointerCapture && e.pointerId !== undefined)
        canvas.setPointerCapture(e.pointerId);
    } catch (err) { /* the pointer has already gone */ }
  };
  // DOM buttons 0, 1, 2 are left, middle, right: X buttons 1, 2, 3
  const mouse = (kind) => (e) => {
    if (!input.started()) return;
    const [x, y] = position(e);
    input.mouse(
      kind, x, y, e.button + 1, e.buttons, modifiers(e), e.timeStamp);
    if (kind === 1) capture(e);
    e.preventDefault();
  };

  // Touch screens. One finger is the left button: drag to rotate. Two
  // fingers: pinch moves the viewpoint in and out like the wheel, and
  // dragging both translates like Ctrl-drag. Holding a finger still is
  // a right-click: information about the atom under it.
  const CTRL = 2, LONG_PRESS_MS = 600, SLOP = 8, PINCH_STEP = 1.06;
  const touches = new Map();  // pointerId -> [x, y]
  let gesture = null, press = null;
  const cancelPress = () => {
    if (press) clearTimeout(press.timer);
    press = null;
  };
  const centre = () => {
    const [a, b] = [...touches.values()];
    return [Math.round((a[0] + b[0]) / 2), Math.round((a[1] + b[1]) / 2),
            Math.hypot(a[0] - b[0], a[1] - b[1]) || 1];
  };
  const touch = (kind) => (e) => {
    if (!input.started()) return;
    const [x, y] = position(e), t = e.timeStamp, m = modifiers(e);
    e.preventDefault();
    if (kind === 1) {
      capture(e);
      touches.set(e.pointerId, [x, y]);
      if (touches.size === 1) {
        input.mouse(1, x, y, 1, 1, m, t);
        press = {
          x, y,
          timer: setTimeout(() => {
            // let go of the left button, then click the right one
            input.mouse(2, x, y, 1, 0, 0, t + LONG_PRESS_MS);
            input.mouse(1, x, y, 3, 2, 0, t + LONG_PRESS_MS + 1);
            input.mouse(2, x, y, 3, 0, 0, t + LONG_PRESS_MS + 2);
            press = null;
            touches.delete(e.pointerId);
          }, LONG_PRESS_MS),
        };
      } else if (touches.size === 2) {
        cancelPress();
        // the first finger stops rotating; both now translate
        const first = [...touches.values()][0];
        input.mouse(2, first[0], first[1], 1, 0, 0, t);
        const [cx, cy, distance] = centre();
        input.mouse(1, cx, cy, 1, 1, CTRL, t);
        gesture = { distance };
      }
    } else if (kind === 0) {
      if (!touches.has(e.pointerId)) return;
      touches.set(e.pointerId, [x, y]);
      if (gesture && touches.size === 2) {
        const [cx, cy, distance] = centre();
        input.mouse(0, cx, cy, 1, 1, CTRL, t);
        while (distance > gesture.distance * PINCH_STEP) {
          input.wheel(cx, cy, 1, 0, t);
          gesture.distance *= PINCH_STEP;
        }
        while (distance < gesture.distance / PINCH_STEP) {
          input.wheel(cx, cy, -1, 0, t);
          gesture.distance /= PINCH_STEP;
        }
      } else if (!gesture && touches.size === 1) {
        const scale = canvas.width / (canvas.getBoundingClientRect().width || canvas.width);
        if (press && Math.hypot(x - press.x, y - press.y) > SLOP * scale) cancelPress();
        input.mouse(0, x, y, 1, 1, m, t);
      }
    } else {
      if (!touches.has(e.pointerId)) return;
      cancelPress();
      if (gesture) {
        if (touches.size === 2) {
          const [cx, cy] = centre();
          input.mouse(2, cx, cy, 1, 0, CTRL, t);
        }
        touches.delete(e.pointerId);
        // lifting the other finger does nothing more
        if (touches.size === 0) gesture = null;
      } else {
        touches.delete(e.pointerId);
        input.mouse(2, x, y, 1, 0, m, t);
      }
    }
  };
  const pointer = (kind) => {
    const byMouse = mouse(kind), byTouch = touch(kind);
    return (e) => (e.pointerType === "touch" ? byTouch(e) : byMouse(e));
  };
  canvas.tabIndex = canvas.tabIndex < 0 ? 0 : canvas.tabIndex;
  canvas.style.touchAction = "none";
  listen(canvas, "pointerdown", pointer(1));
  listen(canvas, "pointermove", pointer(0));
  listen(canvas, "pointerup", pointer(2));
  listen(canvas, "pointercancel", pointer(2));
  listen(canvas, "contextmenu", (e) => e.preventDefault());
  listen(canvas, "wheel", (e) => {
    if (!input.started() || !e.deltaY) return;
    const [x, y] = position(e);
    input.wheel(x, y, e.deltaY < 0 ? 1 : -1, modifiers(e),
                             e.timeStamp);
    e.preventDefault();
  }, { passive: false });
  listen(canvas, "keydown", (e) => {
    if ((e.key === "?" || e.key === "F1") &&
        !e.ctrlKey && !e.altKey && !e.metaKey) {
      input.help();
      e.preventDefault();
      e.stopPropagation();
      return;
    }
    const sym = keysym(e.code);
    // leave the browser its own shortcuts (Cmd-R and the like)
    if (!input.started() || !sym || e.metaKey) return;
    input.key(sym, modifiers(e), e.timeStamp);
    e.preventDefault();
    e.stopPropagation();
  });
  return () => {
    for (const [target, type, handler] of listeners)
      target.removeEventListener(type, handler);
  };
}

// Options:
//   canvas    where to draw; without one nothing is shown, but everything
//             else works (pixels(), command(), ...), e.g. under Node
//   xyz       extended XYZ text of one or more frames to start with
//   frame     which frame to show first (default 0)
//   name      a file name for it, if it is in another format: see load()
//   startup   AtomEye commands to run first (default DEFAULT_STARTUP:
//             smaller atoms, bonds shown; "" for AtomEye's own defaults)
//   width, height   size in pixels (default 600 x 450)
//   onPrint   called with each line the viewer prints (default console.log)
//   prompt    (question, default) => answer, for commands that ask for
//             an argument when started from the keyboard (default
//             window.prompt)
//   onKey     called with the name of each key pressed from the cheat
//             sheet ("Shift+PgUp")
//   onFile    (name, bytes) => ..., called with each file the viewer
//             writes (capture_png and the like), which is then removed;
//             without it they stay to be read with readFile()
//   onDraw    called with the time in ms it took, each time the view
//             has been drawn again
//   onStop    called with the reason when the viewer has stopped other
//             than in load() or command(), which return it
//   animate   run the frame loop with requestAnimationFrame (default: yes
//             if there is a canvas); otherwise call step() yourself
export async function createViewer(options = {}) {
  const canvas = options.canvas || null;
  const onPrint = options.onPrint || ((line) => console.log(line));
  let width = options.width || 600;
  let height = options.height || 450;

  let started = false, destroyed = false, serial = 0, current = null;
  let shown = -1, raf = 0, context = null, image = null;
  let help = null;
  let disconnect = () => undefined;

  // The viewer itself. Like the desktop program, it gives up (exits) on
  // what it cannot cope with, a file it cannot read above all; then
  // another one is started, with the last configuration that was shown.
  let core = null, runCommand = null;
  let printed = [], good = null, restarting = null;
  let names = null;
  const print = (line) => {
    if (/^program exited \(with status/.test(line)) return;
    if (/(^|\s)commands:/.test(line)) {
      // (asked for by the "commands" getter, not to be shown)
      names = line.replace(/^.*?commands:/, "").split(/\s+/).filter(Boolean);
      return;
    }
    printed.push(line);
    if (printed.length > 40) printed.shift();
    onPrint(line);
  };
  async function boot() {
    core = await createAtomEyeCore({
      print,
      printErr: print,
      atomeyePrompt:
        options.prompt ||
        ((question, answer) =>
          typeof window !== "undefined" && window.prompt
            ? window.prompt(question, answer)
            : answer),
    });
    runCommand = core.cwrap("atomeye_wasm_command", "string", ["string"]);
    core.FS.mkdir(WORK);
    core.FS.chdir(WORK);
    current = null;
    shown = -1;
  }
  await boot();

  // The viewer has stopped: say why, and start another.
  function stopped(e) {
    started = false;
    const line = [...printed].reverse().find((l) => /^error:/.test(l));
    const message = (line
      ? line.replace(/^error:\s*/, "")
          .replace(/"\/work\/config\d+\.[^":]*(:\d+)?"/, "the file")
      : String((e && e.message) || e)) || "AtomEye stopped";
    if (!destroyed)
      restarting = boot().then(() => {
        restarting = null;
        if (good && !destroyed) {
          const { data, frame, name, more } = good;
          try {
            const path = writeConfig(data, name);
            for (const bytes of more || []) appendConfig(bytes);
            begin(target(path, frame), frame);
          } catch (err) {
            good = null;
          }
        }
      });
    return message;
  }

  const hasFrames = (path) => /\.((ext)?xyz|nc|aeb)$/i.test(path) || isLammps(path);
  // what to ask the viewer for: a frame of an Extended XYZ file, of a
  // NetCDF trajectory, of AtomEye arrays or of a LAMMPS dump
  const target = (path, frame) => hasFrames(path) ? `${path}:${frame}` : path;

  // Start the program with its first configuration.
  function begin(path) {
    core._atomeye_wasm_resize(width, height);
    const startup = typeof options.startup === "string"
      ? options.startup : DEFAULT_STARTUP;
    const args = ["-nostdin"];
    if (startup.trim()) {
      core.FS.writeFile(`${WORK}/startup`, startup.trim() + "\n");
      args.push(`-f=${WORK}/startup`);
    }
    core.callMain([...args, path]);
    if (core._atomeye_wasm_step() < 0)
      throw new Error("AtomEye could not read the configuration");
    // the startup script runs a command per step: finish it before
    // anything is shown
    for (let i = startup.split("\n").length + 2; i > 0; i--)
      core._atomeye_wasm_step();
    started = true;
    draw();
  }

  // Hand over the files the viewer has written since the last look.
  function deliverFiles() {
    if (!options.onFile) return;
    for (const name of core.FS.readdir(WORK)) {
      const path = `${WORK}/${name}`;
      if (name === "." || name === ".." || name === "startup" ||
          path === current || !core.FS.isFile(core.FS.stat(path).mode))
        continue;
      const bytes = core.FS.readFile(path);
      core.FS.unlink(path);
      options.onFile(name, bytes);
    }
  }

  // The viewer tells the format of a file by its name: .xyz and .extxyz
  // are Extended XYZ, .pdb is Protein Data Bank, anything else Ju Li's
  // CFG. Only Extended XYZ files have frames.
  function writeConfig(data, name) {
    const dot = name.lastIndexOf(".");
    const suffix = dot >= 0 ? name.slice(dot + 1).replace(/[^A-Za-z0-9]/g, "") : "";
    const path = `${WORK}/config${serial++}.${suffix || "cfg"}`;
    // (text as bytes: left to writeFile, a string is encoded a character
    // at a time, which takes seconds for a large configuration)
    if (typeof data === "string")
      core.FS.writeFile(path, new TextEncoder().encode(data), { canOwn: true });
    else if (data instanceof DataView || data instanceof ArrayBuffer)
      // (bytes as a widget's model has them: AtomEye arrays, .aeb)
      core.FS.writeFile(path, data instanceof ArrayBuffer ? new Uint8Array(data)
        : new Uint8Array(data.buffer, data.byteOffset, data.byteLength));
    else core.FS.writeFile(path, data);
    if (current) {
      try { core.FS.unlink(current); } catch (e) { /* already gone */ }
    }
    current = path;
    return path;
  }

  // More of the file that was written last, at its end.
  function appendConfig(bytes) {
    const file = core.FS.open(current, "a");
    core.FS.write(file, bytes, 0, bytes.length);
    core.FS.close(file);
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

  const now = () => (typeof performance !== "undefined" ? performance.now() : 0);
  // The bytes of `values` as doubles: themselves if they are bytes
  // already (DataView, Uint8Array, ArrayBuffer), else converted.
  function doubleBytes(values) {
    if (values instanceof ArrayBuffer) return new Uint8Array(values);
    if (values instanceof DataView || values instanceof Uint8Array)
      return new Uint8Array(values.buffer, values.byteOffset, values.byteLength);
    const doubles = values instanceof Float64Array ? values : Float64Array.from(values);
    return new Uint8Array(doubles.buffer, doubles.byteOffset, doubles.byteLength);
  }

  // Run line with %s the address in the module's memory of a copy of
  // values, and %rows the number of rows of cols of them.
  function sendDoubles(line, values, cols) {
    if (!started) return restarting ? BUSY : "nothing is loaded";
    let bytes;
    try {
      bytes = doubleBytes(values);
    } catch (e) {
      return "not numbers: " + ((e && e.message) || e);
    }
    if (bytes.byteLength % (8 * cols))
      return `${bytes.byteLength} bytes are not rows of ${cols} doubles`;
    const rows = bytes.byteLength / (8 * cols);
    const p = core._atomeye_wasm_alloc(bytes.byteLength);
    if (!p) return "out of memory";
    try {
      core.HEAPU8.set(bytes, p);   // (HEAPU8 again: memory may have grown)
      return viewer.command(line.replace("%s", "mem:" + p.toString(16))
                                .replace("%rows", String(rows)));
    } finally {
      core._atomeye_wasm_free(p);
    }
  }

  function stepNow() {
    const before = core._atomeye_wasm_frame(), t0 = now();
    core._atomeye_wasm_step();
    const changed = core._atomeye_wasm_frame() !== before;
    draw();
    if (changed && options.onDraw) options.onDraw(now() - t0);
    deliverFiles();
    return changed;
  }

  const BUSY = "AtomEye is starting again; try in a moment";
  const viewer = {
    // the Emscripten module (another one after the viewer has stopped)
    get core() { return core; },

    // Resolves when the viewer can be used: at once, unless it is being
    // started again after something it could not cope with.
    get ready() { return restarting || Promise.resolve(); },

    // Show a new configuration: the text (or bytes) of a file, and for
    // a trajectory which frame of it. The name says what format it is in,
    // as for the desktop viewer: .xyz or .extxyz (the default), .nc,
    // .aeb (AtomEye arrays: numbers, not text, as the notebook widget
    // sends them), .pdb, or anything else for Ju Li's CFG. Returns "" or an error; after an
    // error the viewer shows what it showed before, though it may have
    // had to start again for that (see ready).
    load(data, frame = 0, name = "config.xyz") {
      if (restarting) return BUSY;
      printed = [];
      let message = "";
      try {
        const path = target(writeConfig(data, name), frame);
        if (started) {
          message = runCommand(`load_config ${path}`);
          stepNow();
        } else begin(path);
      } catch (e) {
        return stopped(e);
      }
      if (!message) good = { data, frame, name };
      return message;
    },

    // More of the file passed to load(), which is still arriving: bytes
    // to go at its end. What is shown stays; frames that are whole now
    // can be asked for with frame().
    append(bytes) {
      if (restarting) return BUSY;
      if (!current) return "nothing is loaded";
      try {
        appendConfig(bytes);
      } catch (e) {
        return String((e && e.message) || e);
      }
      if (good) (good.more = good.more || []).push(bytes);
      return "";
    },

    // How many frames the viewer has found in the file it read last (a
    // trajectory: Extended XYZ or NetCDF), as it was then; 0 for a file
    // of another kind.
    get frames() {
      return started && current && hasFrames(current) ? core._atomeye_wasm_frames() : 0;
    },

    // Show another frame of the text passed to load().
    frame(index) {
      if (!started) return restarting ? BUSY : "nothing is loaded";
      if (!hasFrames(current)) return index ? "this file has one frame only" : "";
      const message = viewer.command(`load_config ${current}:${index}`);
      if (!message && good && started) good.frame = index;
      return message;
    },

    // Per-atom numbers worked out elsewhere (a notebook) for the atoms
    // on show, without loading them again. values: a Float64Array, an
    // array of numbers, or the bytes of doubles (a DataView, Uint8Array
    // or ArrayBuffer, as a widget's model gives them), row by row, with
    // cols columns. They become the auxiliary property `name` (name0,
    // name1, ... of more than one column), replacing one of that name;
    // the colours follow if it is the one coloured by. Returns "" or an
    // error, as command() does. The viewer keeps its own copy.
    setProperty(name, values, cols = 1) {
      if (!/^\S{1,60}$/.test(String(name))) return `not a property name: "${name}"`;
      return sendDoubles(`set_aux ${name} %s %rows ${cols}`, values, cols);
    },

    // Move the atoms on show (n by 3 numbers, as for setProperty(), in
    // Angstrom), and make the cell `cell` (nine numbers, a row an edge)
    // if that is given. Returns "" or an error.
    setPositions(values, cell = null) {
      let line = "set_positions %s %rows";
      if (cell) {
        const c = Array.from(cell, Number);
        if (c.length !== 9 || !c.every(Number.isFinite)) return "a cell is nine numbers";
        line += " " + c.map((x) => String(x)).join(" ");
      }
      return sendDoubles(line, values, 3);
    },

    // Run a command as if typed at AtomEye's prompt; returns "" or the
    // viewer's message (usually an error).
    command(line) {
      if (!started) return restarting ? BUSY : "nothing is loaded";
      printed = [];
      try {
        const message = runCommand(line);
        stepNow();
        return message;
      } catch (e) {
        return stopped(e);
      }
    },

    // The names of the viewer's commands, for completing one that is
    // being typed (see completeCommand()).
    get commands() {
      if (!names && started) {
        try {
          runCommand("commands");
        } catch (e) { /* none, then */ }
      }
      return names || [];
    },

    // Press a key, by the name it has in the cheat sheet: "B", "PgUp",
    // "Shift+F3", "Alt+0". Returns whether there is such a key.
    key(name) {
      const parsed = started && parseKey(name);
      if (!parsed) return false;
      core._atomeye_wasm_key(parsed[0], parsed[1],
        typeof performance !== "undefined" ? performance.now() : 0);
      viewer.step();
      return true;
    },

    // Handle pending events and repaint if needed; returns whether a new
    // frame was shown. Called for you on every animation frame.
    step() {
      if (!started || destroyed) return false;
      try {
        return stepNow();
      } catch (e) {
        const message = stopped(e);
        if (options.onStop) options.onStop(message);
        return false;
      }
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

    // The keyboard shortcuts cheat sheet, also shown by "?" on the canvas.
    showHelp() {
      if (!canvas || help) return;
      help = createHelp(canvas, () => viewer.hideHelp(), (key) => {
        // (first, so that the view has the keyboard if it asks something)
        viewer.hideHelp();
        if (viewer.key(key) && options.onKey) options.onKey(key);
      });
    },
    hideHelp() {
      if (!help) return;
      help.remove();
      help = null;
      if (canvas) canvas.focus({ preventScroll: true });
    },
    get helpShown() { return !!help; },

    destroy() {
      viewer.hideHelp();
      destroyed = true;
      if (raf) cancelAnimationFrame(raf);
      disconnect();
    },
  };

  if (canvas)
    disconnect = connectInput(canvas, {
      started: () => started,
      help: () => viewer.showHelp(),
      mouse: (...a) => core._atomeye_wasm_mouse(...a),
      wheel: (...a) => core._atomeye_wasm_wheel(...a),
      key: (...a) => core._atomeye_wasm_key(...a),
    });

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
    const message = viewer.load(options.xyz, options.frame || 0,
                                options.name || "config.xyz");
    if (message) throw new Error(message);
  }
  return viewer;
}

// A viewer that runs on the computer that has the file and is shown
// here as pictures: "atomeye --serve" there draws the view and sends a
// picture for each change (JPEG while it moves, a PNG that loses
// nothing once it has come to rest), and the mouse, touches and keys on
// the canvas go back as events. What crosses the network costs the same
// whatever the number of atoms, so this is for a large file at the far
// end of a slow line; the file itself is not sent.
//
//   const viewer = await createRemoteViewer({
//     canvas, base: ".", file: "run1/traj.xyz", frame: 0,
//     width: 800, height: 600 });
//
// base is the address atomeye-serve gave, with its random word. The
// object returned has the methods of createViewer()'s that make sense
// for it (frame, command, key, resize, showHelp, destroy, frames,
// width, height) and "remote" set; commands are sent and not waited
// for, so command() returns "" and what the viewer says comes through
// onPrint. onFrames(count, index) is called when the viewer says which
// frame of how many it has read, and onStop(message) when it has ended.
export async function createRemoteViewer(options = {}) {
  const canvas = options.canvas || null;
  const onPrint = options.onPrint || ((line) => console.log(line));
  const base = (options.base || ".").replace(/\/+$/, "");
  // ("ase:file" and "ase+format:file" are read with ASE where the file is)
  const asked = String(options.file || "");
  const reader = (/^ase(\+[A-Za-z0-9_.-]+)?:/.exec(asked) || [""])[0];
  const file = reader + asked.slice(reader.length).replace(/^data\//, "");
  const name = reader + file.split("/").pop();
  const ask = options.prompt ||
    ((question, answer) =>
      typeof window !== "undefined" && window.prompt
        ? window.prompt(question, answer) : answer);
  let width = options.width || 600, height = options.height || 450;
  let started = false, destroyed = false, over = false;
  let help = null, context = null;
  let frames = 0, index = options.frame || 0;

  // Video (H.264, each picture as the difference from the last: a
  // tenth of the bytes) where this browser can decode it; the server
  // sends JPEG instead if it has no encoder.
  const wanted = { file, width, height };
  if (options.format) wanted.format = options.format;
  else if (typeof VideoDecoder !== "undefined") {
    try {
      const can = await VideoDecoder.isConfigSupported({ codec: "avc1.42E01F" });
      if (can && can.supported) wanted.format = "h264";
    } catch (e) { /* JPEG then */ }
  }
  const opened = await fetch(`${base}/view`, { method: "POST", body: JSON.stringify(wanted) });
  if (!opened.ok)
    throw new Error((await opened.text()).trim() ||
      (opened.status === 405 || opened.status === 501
        ? "this server does not draw views (it needs the atomeye Python package)"
        : `the server said ${opened.status}`));
  const address = `${base}/view/${(await opened.json()).id}`;

  function ended(message) {
    if (over) return;
    over = true;
    started = false;
    if (!destroyed && options.onStop) options.onStop(message);
  }

  // Commands go in the order they were given, one request at a time.
  // While dragging, a new position is not sent until the viewer has
  // answered the last one (with a picture, or to say nothing changed):
  // only the latest matters, and the view keeps up with the hand on any
  // line instead of falling behind it.
  let queue = [], posting = false, move = null, awaiting = 0;
  const clock = () => (typeof performance !== "undefined" ? performance.now() : Date.now());
  async function flush() {
    if (posting || !queue.length || over) return;
    posting = true;
    const body = queue.join("\n");
    queue = [];
    try {
      const response = await fetch(address, { method: "POST", body });
      if (response.status === 404) ended("the view has ended");
    } catch (e) { /* the stream of pictures says so too */ }
    posting = false;
    flush();
  }
  function send(...lines) {
    if (move) {
      queue.push(move);
      move = null;
    }
    queue.push(...lines);
    flush();
  }
  function sendMove(line) {
    if (awaiting && clock() - awaiting < 1000) move = line;
    else {
      awaiting = clock();
      queue.push(line);
      flush();
    }
  }
  function answered() {
    awaiting = 0;
    if (move) {
      const line = move;
      move = null;
      sendMove(line);
    }
  }

  // Pictures are decoded as they come and drawn in the order they came.
  let serial = 0, drawn = 0, first = null;
  const shown = new Promise((resolve) => { first = resolve; });
  async function picture(format, bytes) {
    const mine = ++serial;
    let bitmap;
    try {
      bitmap = await createImageBitmap(new Blob([bytes],
        { type: format === "png" ? "image/png" : "image/jpeg" }));
    } catch (e) {
      return;
    }
    show(mine, bitmap, bitmap.width, bitmap.height, format === "png");
    if (bitmap.close) bitmap.close();
  }

  // Video: frames are decoded in the order they come, and share the
  // count of the pictures so that a still that came later is not drawn
  // over by a frame that was decoded later.
  let decoder = null, needKey = true, videoSize = [0, 0];
  let remoteNames = [];
  function show(mine, source, w, h, sharp) {
    if (mine <= drawn || destroyed) return;
    drawn = mine;
    width = w;
    height = h;
    if (canvas) {
      if (canvas.width !== w || canvas.height !== h) {
        canvas.width = w;
        canvas.height = h;
      }
      if (!context) context = canvas.getContext("2d");
      context.drawImage(source, 0, 0);
    }
    viewer.pictures++;
    viewer.sharp = sharp;
    started = true;
    first();
  }
  function video(parts, bytes) {
    if (parts[0] === "C") {
      if (decoder && decoder.state !== "closed") decoder.close();
      decoder = new VideoDecoder({
        output: (frame) => {
          show(frame.timestamp, frame, videoSize[0], videoSize[1], false);
          frame.close();
        },
        error: (e) => {
          onPrint(`video could not be decoded (${(e && e.message) || e})`);
          decoder = null;
        },
      });
      decoder.configure({ codec: parts[1], description: bytes, optimizeForLatency: true });
      needKey = true;
      return;
    }
    const key = parts[5] === "1";
    if (!decoder || decoder.state !== "configured" || (needKey && !key)) return;
    needKey = false;
    videoSize = [parseInt(parts[2], 10), parseInt(parts[3], 10)];
    viewer.video++;
    decoder.decode(new EncodedVideoChunk(
      { type: key ? "key" : "delta", timestamp: ++serial, data: bytes }));
  }

  function record(line, bytes) {
    const kind = line[0], text = line.slice(2);
    if (kind === "V" || kind === "C") {
      viewer.received += bytes.length;
      if (kind === "V") answered();
      try {
        video(line.split(" "), bytes);
      } catch (e) {
        onPrint(`video could not be decoded (${(e && e.message) || e})`);
        decoder = null;
      }
    } else if (kind === "F") {
      viewer.received += bytes.length;
      answered();
      picture(line.split(" ")[1], bytes);
    } else if (kind === "N") answered();
    else if (kind === "O" && /(^|\s)commands:/.test(text))
      remoteNames = text.replace(/^.*?commands:/, "").split(/\s+/).filter(Boolean);
    else if (kind === "O") {
      const which = /\bframe (\d+) of (\d+)/.exec(text);
      if (which) {
        index = parseInt(which[1], 10);
        frames = parseInt(which[2], 10);
        if (options.onFrames) options.onFrames(frames, index);
      }
      onPrint(text);
    } else if (kind === "P") {
      const [question, offered] = text.split("\t");
      const reply = ask(question, offered || "");
      send(`answer ${reply === null || reply === undefined ? "" : reply}`);
    } else if (kind === "X") {
      ended(text || "the viewer has ended");
      first();
    }
  }

  const abort = new AbortController();
  const stream = await fetch(address, { signal: abort.signal });
  if (!stream.ok || !stream.body) throw new Error(`the server said ${stream.status}`);
  (async () => {
    const reader = stream.body.getReader();
    const decoder = new TextDecoder();
    let held = new Uint8Array(0);
    try {
      for (;;) {
        const { done, value } = await reader.read();
        if (value && value.length) {
          const all = new Uint8Array(held.length + value.length);
          all.set(held);
          all.set(value, held.length);
          held = all;
        }
        for (;;) {
          const end = held.indexOf(10);
          if (end < 0) break;
          const line = decoder.decode(held.subarray(0, end));
          let size = 0;
          if (/^[FVC] /.test(line)) {
            size = parseInt(line.split(" ")[4], 10) || 0;
            if (held.length < end + 1 + size) break;
          }
          const bytes = held.slice(end + 1, end + 1 + size);
          held = held.subarray(end + 1 + size);
          // (an empty line only keeps the connection from going quiet)
          if (line) record(line, bytes);
        }
        if (done) break;
      }
    } catch (e) { /* cut off, or destroyed */ }
    ended("the connection to the viewer was lost");
    first();
  })();

  const HERE = "this view is drawn on the computer that has the file";
  const viewer = {
    remote: true,
    // how many pictures have been drawn, the bytes they came as, and
    // whether the one on show is the still that loses nothing
    pictures: 0,
    received: 0,
    sharp: false,
    // how many of them came as frames of video
    video: 0,
    get ready() { return Promise.resolve(); },
    load() { return HERE; },
    append() { return HERE; },
    get frames() { return frames; },
    get commands() { return remoteNames; },
    frame(number) {
      if (over) return "the view has ended";
      index = number;
      send(`load_config ${name}:${number}`);
      return "";
    },
    command(line) {
      if (over) return "the view has ended";
      send(line);
      return "";
    },
    key(keyName) {
      const parsed = !over && parseKey(keyName);
      if (!parsed) return false;
      send(`event key ${parsed[0]} ${parsed[1]} ${Math.round(clock())}`);
      return true;
    },
    step() { return false; },
    resize(w, h) {
      if (!over) send(`resize ${w} ${h}`);
    },
    get width() { return width; },
    get height() { return height; },
    showHelp() {
      if (!canvas || help) return;
      help = createHelp(canvas, () => viewer.hideHelp(), (key) => {
        viewer.hideHelp();
        if (viewer.key(key) && options.onKey) options.onKey(key);
      });
    },
    hideHelp() {
      if (!help) return;
      help.remove();
      help = null;
      if (canvas) canvas.focus({ preventScroll: true });
    },
    get helpShown() { return !!help; },
    destroy() {
      viewer.hideHelp();
      destroyed = true;
      disconnect();
      if (!over)
        fetch(address, { method: "DELETE", keepalive: true }).catch(() => undefined);
      over = true;
      abort.abort();
      if (decoder && decoder.state !== "closed") decoder.close();
    },
  };

  let disconnect = () => undefined;
  if (canvas)
    disconnect = connectInput(canvas, {
      started: () => started && !over,
      help: () => viewer.showHelp(),
      mouse: (kind, x, y, button, buttons, mods, ms) => {
        const line = `event mouse ${kind} ${x} ${y} ${button} ${buttons} ${mods} ${Math.round(ms)}`;
        if (kind === 0) {
          if (buttons) sendMove(line);
        } else send(line);
      },
      wheel: (x, y, direction, mods, ms) =>
        send(`event wheel ${x} ${y} ${direction} ${mods} ${Math.round(ms)}`),
      key: (sym, mods, ms) => send(`event key ${sym} ${mods} ${Math.round(ms)}`),
    });

  const startup = typeof options.startup === "string" ? options.startup : DEFAULT_STARTUP;
  const first_lines = startup.split("\n").map((l) => l.trim()).filter(Boolean);
  if (index) first_lines.push(`load_config ${name}:${index}`);
  first_lines.push("commands");
  if (first_lines.length) send(...first_lines);
  await shown;
  if (over && !started) throw new Error(`${name}: the viewer could not show it`);
  return viewer;
}
