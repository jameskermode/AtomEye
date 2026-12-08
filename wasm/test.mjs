// Tests of the WebAssembly viewer, run under Node (no canvas):
//   node wasm/test.mjs <directory with atomeye-core.mjs> [directory for output]
// With an output directory, the frame drawn by a fixed sequence of
// commands is written there as raw R,G,B,A bytes (frame-WxH.rgba) for
// tests/compare_frames.py to compare with the native viewer.
import fs from "node:fs";
import path from "node:path";
import url from "node:url";

const here = path.dirname(url.fileURLToPath(import.meta.url));
const build = path.resolve(process.argv[2] || ".");
const outdir = process.argv[3] ? path.resolve(process.argv[3]) : null;

// atomeye.js imports ./atomeye-core.mjs: put the two side by side
const stage = fs.mkdtempSync(path.join(build, "wasm-test-"));
fs.copyFileSync(path.join(here, "atomeye.js"), path.join(stage, "atomeye.mjs"));
fs.copyFileSync(path.join(build, "atomeye-core.mjs"),
                path.join(stage, "atomeye-core.mjs"));
const { createViewer, keysym, parseKey, countFrames, frameCounter, completeCommand } =
  await import(url.pathToFileURL(path.join(stage, "atomeye.mjs")).href);

let failures = 0;
function check(name, ok, detail = "") {
  console.log(`${ok ? "ok  " : "FAIL"} ${name}${detail ? "  (" + detail + ")" : ""}`);
  if (!ok) failures++;
}
function different(a, b) {
  if (a.length !== b.length) return a.length / 4;
  let n = 0;
  for (let i = 0; i < a.length; i += 4)
    if (a[i] !== b[i] || a[i + 1] !== b[i + 1] || a[i + 2] !== b[i + 2]) n++;
  return n;
}
function drawn(p) {  // pixels that are not the white background
  let n = 0;
  for (let i = 0; i < p.length; i += 4)
    if (p[i] !== 255 || p[i + 1] !== 255 || p[i + 2] !== 255) n++;
  return n;
}

const xyz = fs.readFileSync(path.join(here, "..", "tests", "si.xyz"), "utf8");
const printed = [], questions = [];
// (AtomEye's own defaults here, as in the native viewer the frame is
// compared with; the browser viewer's defaults are tested further down)
const viewer = await createViewer({
  xyz, width: 400, height: 300, startup: "",
  onPrint: (line) => printed.push(line),
  prompt: (question, answer) => { questions.push(question); return null; },
});
const core = viewer.core;

check("starts and draws", viewer.width === 400 && viewer.height === 300 &&
      drawn(viewer.pixels()) > 5000, `${drawn(viewer.pixels())} pixels drawn`);
check("reads extended XYZ", printed.some((l) => /got 64 atoms/.test(l)));
check("nothing to do when idle", viewer.step() === false);

// commands
check("unknown command is reported", viewer.command("no_such_command") === "unknown command");
let before = viewer.pixels();
{
  const before = printed.length, names = viewer.commands;
  check("the names of the commands, without printing them",
        names.includes("load_config") && names.includes("rotate") && names.length > 100 &&
        printed.length === before, String(names.length));
  check("a command is completed",
        completeCommand("toggle_par", names)[0] === "toggle_parallel_projection " &&
        completeCommand("load_c", names)[0] === "load_config" &&
        completeCommand("load_c", names)[1].includes("load_config_last") &&
        completeCommand("rotate 1", names)[0] === "rotate 1" &&
        completeCommand("zzz", names)[1].length === 0);
}
check("rotate command", viewer.command("rotate 0 0.3") === "" &&
      different(before, viewer.pixels()) > 1000);
const reference = viewer.pixels();
if (outdir) {
  fs.mkdirSync(outdir, { recursive: true });
  fs.writeFileSync(path.join(outdir, "frame-400x300.rgba"), reference);
}

// the mouse: drag with the left button rotates
before = viewer.pixels();
core._atomeye_wasm_mouse(1, 200, 150, 1, 1, 0, 1000);
core._atomeye_wasm_mouse(0, 230, 160, 1, 1, 0, 1016);
core._atomeye_wasm_mouse(0, 260, 170, 1, 1, 0, 1032);
check("drag repaints", viewer.step() === true && different(before, viewer.pixels()) > 1000);
core._atomeye_wasm_mouse(2, 260, 170, 1, 0, 0, 1048);
viewer.step();
before = viewer.pixels();
core._atomeye_wasm_mouse(0, 300, 200, 1, 0, 0, 1100);
check("moving without a button does nothing", viewer.step() === false);

// the wheel moves the viewpoint
core._atomeye_wasm_wheel(200, 150, 1, 0, 2000);
check("wheel repaints", viewer.step() === true && different(before, viewer.pixels()) > 1000);

// keys: Delete shows the next frame of the file, Insert the previous
printed.length = 0;
core._atomeye_wasm_key(keysym("Delete"), 0, 3000);
viewer.step();
check("Delete loads the next frame", printed.some((l) => /frame 1 of 2/.test(l)),
      printed.find((l) => /frame \d of/.test(l)) || "");
check("frame() loads a frame by number", viewer.frame(0) === "" &&
      printed.some((l) => /frame 0 of 2/.test(l)));

// a key whose command asks for an argument: the page is asked
before = viewer.pixels();
core._atomeye_wasm_key(keysym("KeyD"), 0, 4000);
viewer.step();
check("commands can ask for arguments", questions.length === 1, questions[0] || "");

// colouring by a per-atom property
before = viewer.pixels();
check("colour by property", viewer.command("aux_property_coloring 0") === "" &&
      different(before, viewer.pixels()) > 1000);

// captures land in the in-memory filesystem
viewer.command("capture_png shot.png");
const png = viewer.readFile("shot.png");
check("capture_png", png.length > 1000 && png[1] === 0x50 && png[2] === 0x4e && png[3] === 0x47,
      `${png.length} bytes`);

// resizing
viewer.resize(320, 240);
check("resize", viewer.width === 320 && viewer.height === 240 &&
      viewer.pixels().length === 4 * 320 * 240 && drawn(viewer.pixels()) > 3000);

// another configuration
printed.length = 0;
const water = `3
Lattice="8 0 0 0 8 0 0 0 8" Properties=species:S:1:pos:R:3 pbc="T T T"
O 4.0 4.0 4.0
H 4.76 4.59 4.0
H 3.24 4.59 4.0
`;
check("load another configuration", viewer.load(water) === "" &&
      printed.some((l) => /got 3 atoms/.test(l)) && drawn(viewer.pixels()) > 100);

// no windows to close or open in a browser
check("close is refused", /not supported/.test(viewer.command("close")));
check("still alive", viewer.command("rotate 1 0.2") === "" && drawn(viewer.pixels()) > 100);

// the browser viewer's own defaults: smaller atoms, and bonds
{
  const classic = await createViewer({ xyz, width: 400, height: 300, startup: "" });
  const byDefault = await createViewer({ xyz, width: 400, height: 300 });
  const byHand = await createViewer({ xyz, width: 400, height: 300, startup: "" });
  byHand.command("change_atom_r_ratio -2");
  byHand.command("toggle_bond_mode");
  check("default startup: smaller atoms and bonds",
        different(classic.pixels(), byDefault.pixels()) > 5000 &&
        drawn(byDefault.pixels()) < drawn(classic.pixels()) &&
        different(byHand.pixels(), byDefault.pixels()) === 0,
        `${drawn(byDefault.pixels())} pixels drawn instead of ${drawn(classic.pixels())}`);
  const custom = await createViewer({ xyz, width: 400, height: 300,
                                      startup: "change_bgcolor 0 0 0\n" });
  check("a startup script of one's own", custom.pixels()[0] === 0 && classic.pixels()[0] === 255);
}

// keys by name, as the cheat sheet presses them
{
  check("key names", String(parseKey("Shift+PgUp")) === "65365,1" &&
        String(parseKey("Alt+3")) === "51,4" && String(parseKey("b")) === "98,0" &&
        String(parseKey("Ctrl+Shift+↑")) === "65362,3" && String(parseKey("F10")) === "65479,0" &&
        parseKey("Shift") === null && parseKey("Hyper+A") === null && parseKey("F13") === null);
  const byKey = await createViewer({ xyz, width: 300, height: 200, startup: "" });
  const byCommand = await createViewer({ xyz, width: 300, height: 200, startup: "" });
  const before = byKey.pixels();
  check("key() presses a key", byKey.key("B") && byKey.key("PgDn") && !byKey.key("nothing") &&
        different(before, byKey.pixels()) > 500);
  byCommand.command("toggle_bond_mode");
  byCommand.command("change_atom_r_ratio_dec");
  check("with the meaning it has on the keyboard",
        different(byKey.pixels(), byCommand.pixels()) === 0);
}

// files the viewer writes are handed over
{
  const files = [];
  const v = await createViewer({ xyz, width: 300, height: 200,
                                 onFile: (name, bytes) => files.push([name, bytes]) });
  v.command("capture_png shot.png");
  for (let i = 0; i < 5; i++) v.step();
  check("onFile gets a capture", files.length === 1 && files[0][0] === "shot.png" &&
        files[0][1][1] === 0x50 && files[0][1].length > 500, `${files.length} file(s)`);
  let gone = false;
  try { v.readFile("shot.png"); } catch (e) { gone = true; }
  check("which is then removed", gone && v.command("rotate 0 0.1") === "");
}

// a file it cannot read stops the viewer, as on the desktop: the reason
// is returned and another one shows what was there before
{
  const v = await createViewer({ xyz, width: 300, height: 200, onPrint: () => {} });
  v.frame(1);
  v.command("rotate 0 0.3");
  const message = v.load("this is not a configuration\n");
  check("an unreadable file is reported", /no frames found in the file/.test(message), message);
  check("the viewer is busy meanwhile", /starting again/.test(v.command("rotate 0 0.1")));
  await v.ready;
  const again = await createViewer({ xyz, frame: 1, width: 300, height: 200 });
  check("then shows the last configuration and frame again",
        different(v.pixels(), again.pixels()) === 0 && v.command("rotate 0 0.1") === "");
  check("and can load another", v.load(xyz) === "");
  let threw = "";
  try { await createViewer({ xyz: "rubbish\n", onPrint: () => {} }); } catch (e) { threw = e.message; }
  check("createViewer fails on an unreadable file", /no frames found/.test(threw), threw);
}

// the other formats the viewer reads, told by the name of the file
{
  const cfg = fs.readFileSync(path.join(here, "..", "tests", "fe.cfg"));
  const pdb = fs.readFileSync(path.join(here, "..", "tests", "water.pdb"), "utf8");
  const lines = [];
  const v = await createViewer({ xyz: cfg, name: "fe.cfg", width: 300, height: 200,
                                 onPrint: (line) => lines.push(line) });
  check("a CFG file (as bytes)", lines.some((l) => /Ju Li's CFG format/.test(l)) &&
        lines.some((l) => /Fe\s+26\s.*\s54\s/.test(l)) && drawn(v.pixels()) > 1000);
  const fe = v.pixels();
  lines.length = 0;
  check("a PDB file", v.load(pdb, 0, "water.pdb") === "" &&
        lines.some((l) => /Protein Data Bank/.test(l)) && different(fe, v.pixels()) > 1000);
  check("which has one frame", v.frame(0) === "" && /one frame/.test(v.frame(1)));
  check("and Extended XYZ again", v.load(xyz, 1) === "" && v.frame(0) === "");
  // (as atomeye-serve and the application pass the name of the file on)
  check("Extended XYZ named .extxyz, and its frames",
        v.load(xyz, 1, "traj.extxyz") === "" && v.frame(0) === "" && v.frame(1) === "");
  check("counting frames", countFrames(xyz) === 2 && countFrames("") === 0 &&
        countFrames("rubbish\n") === 0 && countFrames("\n" + xyz.trimEnd()) === 2 &&
        countFrames("1\ncomment\nSi 0 0 0") === 1 && countFrames("3\ncomment\nSi 0 0 0\n") === 0);
  // a file that arrives a piece at a time
  const bytes = new TextEncoder().encode(xyz);
  const pieces = (data, size) => {
    const counter = frameCounter();
    const seen = [];
    for (let at = 0; at < data.length; at += size) seen.push(counter.push(data.subarray(at, at + size)));
    return [counter, seen];
  };
  const [byte7, seen7] = pieces(bytes, 7);
  const [bare] = pieces(new TextEncoder().encode("1\ncomment\nSi 0 0 0"), 5);
  const [cut] = pieces(new TextEncoder().encode("3\ncomment\nSi 0 0 0\n"), 4);
  check("counting the frames of pieces", byte7.frames === 2 && seen7[0] === 0 &&
        seen7.includes(1) && byte7.end() === 2 && bare.frames === 0 && bare.end() === 1 &&
        cut.end() === 0 && pieces(new TextEncoder().encode("rubbish\n"), 3)[0].end() === 0);
  {
    const whole = await createViewer({ xyz, frame: 1, width: 300, height: 200, onPrint: () => {} });
    const second = whole.pixels();
    const half = bytes.indexOf(10, bytes.length / 2 | 0) + 1;
    const first = bytes.slice(0, half - 40), rest = bytes.slice(half - 40);
    const growing = await createViewer({ xyz: first, width: 300, height: 200, onPrint: () => {} });
    check("the first frame of a file still arriving", growing.frames === 1 &&
          /frame/.test(growing.frame(1)));
    await growing.ready;
    check("and the next when the rest has come", growing.append(rest) === "" &&
          growing.frame(1) === "" && growing.frames === 2 &&
          different(second, growing.pixels()) === 0);
    whole.destroy();
    growing.destroy();
  }
  // a NetCDF trajectory (the classic formats) is read as the Extended
  // XYZ file it was made from
  {
    const text = fs.readFileSync(path.join(here, "..", "tests", "traj.xyz"), "utf8");
    const nc = new Uint8Array(fs.readFileSync(path.join(here, "..", "tests", "traj.nc")));
    const a = await createViewer({ xyz: text, frame: 2, width: 300, height: 200, onPrint: () => {} });
    const b = await createViewer({ xyz: nc, name: "traj.nc", frame: 2, width: 300, height: 200,
                                   onPrint: () => {} });
    check("a NetCDF trajectory", b.frames === 3 && different(a.pixels(), b.pixels()) === 0);
    const last = b.pixels();
    check("and its frames", b.frame(0) === "" && different(last, b.pixels()) > 0 &&
          a.frame(0) === "" && different(a.pixels(), b.pixels()) === 0);
    a.destroy();
    b.destroy();
  }
  // numbers from the page: setProperty() and setPositions() give the
  // pictures of loading a file that has them
  {
    const lines = xyz.split("\n");
    const n = Number(lines[0]);
    const first = lines.slice(0, n + 2);
    const q = Float64Array.from({ length: n }, (_, i) => Math.sin(1.7 * i));
    const moved = new Float64Array(3 * n);
    const withQ = [first[0], first[1].replace("force:R:3", "force:R:3:q:R:1")];
    const movedText = [first[0], first[1]];
    for (let i = 0; i < n; i++) {
      const f = first[i + 2].trim().split(/\s+/);
      withQ.push(`${first[i + 2]} ${q[i]}`);
      for (let k = 0; k < 3; k++) moved[3 * i + k] = Number(f[1 + k]) + 0.2 * Math.cos(i + k);
      movedText.push([f[0], ...moved.slice(3 * i, 3 * i + 3), ...f.slice(4)].join(" "));
    }
    const opts = { width: 300, height: 200, onPrint: () => {} };
    const ref = await createViewer({ xyz: withQ.join("\n") + "\n", ...opts });
    ref.command("aux_property_coloring q");
    const set = await createViewer({ xyz: first.join("\n") + "\n", ...opts });
    check("setProperty", set.setProperty("q", q) === "" &&
          set.command("aux_property_coloring q") === "" &&
          different(ref.pixels(), set.pixels()) === 0);
    const bytes = new DataView(Float64Array.from(q, (x) => -x).buffer);
    check("setProperty takes the bytes a widget's model gives",
          set.setProperty("q", bytes) === "" && different(ref.pixels(), set.pixels()) > 0 &&
          set.setProperty("q", new Uint8Array(q.buffer)) === "" &&
          different(ref.pixels(), set.pixels()) === 0);
    check("setProperty of three columns",
          set.setProperty("f", Float64Array.from({ length: 3 * n }, (_, i) => i % 7), 3) === "" &&
          set.command("aux_property_coloring f2") === "");
    check("setProperty refuses what does not fit",
          /set_aux: 63 values for 64 atoms/.test(set.setProperty("q", q.slice(1))) &&
          /not a property name/.test(set.setProperty("two words", q)) &&
          /not rows of 3/.test(set.setProperty("g", q.slice(2), 3)));
    set.command("aux_property_coloring q");
    const movedRef = await createViewer({ xyz: movedText.join("\n") + "\n", ...opts });
    const plain = await createViewer({ xyz: first.join("\n") + "\n", ...opts });
    check("setPositions", plain.setPositions(moved) === "" &&
          different(movedRef.pixels(), plain.pixels()) === 0);
    check("setPositions with a cell",
          plain.setPositions(moved, [11, 0, 0, 0.5, 11, 0, 0, 0.3, 11]) === "" &&
          different(movedRef.pixels(), plain.pixels()) > 0 &&
          /nine numbers/.test(plain.setPositions(moved, [1, 2])));
    for (const v of [ref, set, movedRef, plain]) v.destroy();
  }
  // AtomEye arrays (.aeb: numbers, as the notebook widget sends ASE
  // Atoms) are a trajectory as the Extended XYZ file they were made from
  {
    const text = fs.readFileSync(path.join(here, "..", "tests", "traj.xyz"), "utf8");
    const aeb = new Uint8Array(fs.readFileSync(path.join(here, "..", "tests", "traj.aeb")));
    const opts = { width: 300, height: 200, onPrint: () => {} };
    const a = await createViewer({ xyz: text, frame: 1, ...opts });
    const b = await createViewer({ xyz: new DataView(aeb.buffer), name: "traj.aeb", frame: 1, ...opts });
    check("AtomEye arrays", b.frames === 3 && different(a.pixels(), b.pixels()) === 0);
    let same = true;
    for (const k of [2, 0]) {
      same = same && a.frame(k) === "" && b.frame(k) === "" && different(a.pixels(), b.pixels()) === 0;
    }
    check("and their frames", same);
    check("loaded again, from an ArrayBuffer",
          b.load(aeb.buffer.slice(0), 2, "config.aeb") === "" && a.frame(2) === "" &&
          different(a.pixels(), b.pixels()) === 0);
    a.destroy();
    b.destroy();
  }
  let times = 0;
  const timed = await createViewer({ xyz, width: 300, height: 200, onDraw: (ms) => { if (ms >= 0) times++; } });
  timed.command("rotate 0 0.2");
  check("onDraw reports each time the view is drawn", times >= 1);
}

viewer.destroy();
fs.rmSync(stage, { recursive: true, force: true });
console.log(failures ? `${failures} test(s) failed` : "all tests passed");
process.exit(failures ? 1 : 0);
