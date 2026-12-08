// anywidget front-end of the AtomEye viewer, for marimo and Jupyter.
// Bundled with atomeye.js and the WebAssembly core into the single file
// atomeye_widget/static/widget.js (see build.sh).
//
// Model (see atomeye_widget/__init__.py):
//   data      the frames to show as AtomEye arrays (bytes: Atoms/Shared.c),
//             as show() sends ASE Atoms; or
//   xyz       extended XYZ text of them, as it is given
//   frame     which frame of it is shown
//   width, height
//   commands  commands run so far, in order; new entries are run as they
//             appear, and all of them when a new view is created, so that
//             every view of the widget looks the same
//   values    numbers from Python, under the command of `commands` they go
//             with: "set_aux NAME" ({data: bytes of doubles, cols}) and
//             "set_positions" ({data, cell}), run with setProperty() and
//             setPositions(); gone when the configuration or frame changes
//   png       filled in on request with the canvas as a PNG

import { createViewer } from "./atomeye.js";

const LOG_LINES = 200;

async function render({ model, el }) {
  const root = document.createElement("div");
  root.className = "atomeye-widget";
  root.style.display = "inline-block";
  const canvas = document.createElement("canvas");
  canvas.width = model.get("width");
  canvas.height = model.get("height");
  canvas.style.display = "block";
  canvas.style.outline = "none";
  canvas.style.border = "1px solid rgba(128, 128, 128, 0.4)";
  canvas.title = "AtomEye: drag to rotate, Shift-drag to translate, " +
    "wheel or right-drag to zoom, right-click an atom for information; " +
    "press ? for the keyboard shortcuts";
  // what the viewer prints (atom information, errors), newest last
  const details = document.createElement("details");
  const summary = document.createElement("summary");
  summary.textContent = "AtomEye output";
  summary.style.cssText = "cursor: pointer; font: 12px sans-serif; opacity: 0.7";
  const log = document.createElement("pre");
  log.style.cssText =
    "max-height: 12em; overflow: auto; margin: 0; font-size: 11px; " +
    "white-space: pre-wrap; max-width: " + model.get("width") + "px";
  details.append(summary, log);
  // for those without a "?" key to hand (touch screens)
  const helpButton = document.createElement("button");
  helpButton.type = "button";
  helpButton.textContent = "? shortcuts";
  helpButton.title = "Keyboard shortcuts (or press ? on the view)";
  helpButton.style.cssText =
    "float: right; margin-top: 2px; font: 12px sans-serif; opacity: 0.7; " +
    "background: none; border: 1px solid rgba(128, 128, 128, 0.5); " +
    "border-radius: 4px; padding: 0 6px; cursor: pointer; color: inherit";
  root.append(canvas, helpButton, details);
  el.append(root);

  const lines = [];
  const print = (line) => {
    lines.push(line);
    if (lines.length > LOG_LINES) lines.splice(0, lines.length - LOG_LINES);
    log.textContent = lines.join("\n");
    log.scrollTop = log.scrollHeight;
  };

  let viewer;
  try {
    viewer = await createViewer({
      canvas,
      width: model.get("width"),
      height: model.get("height"),
      startup: model.get("startup"),   // null: the viewer's default
      onPrint: print,
    });
  } catch (e) {
    print("AtomEye could not start: " + (e.message || e));
    details.open = true;
    return;
  }

  helpButton.addEventListener("click", () => viewer.showHelp());

  let shownXyz = null, shownData = null, shownFrame = null, done = 0;
  const report = (line, message) => {
    if (!message) return;
    print(`${line}: ${message}`);
    model.send({ type: "message", command: line, message });
  };

  // (bytes from the model: a DataView in Jupyter and marimo)
  const byteLength = (d) => (d && (d.byteLength || d.length)) || 0;

  function sync() {
    const xyz = model.get("xyz"), data = model.get("data"), frame = model.get("frame");
    const binary = byteLength(data) > 0;
    if (!xyz && !binary) return;
    if (binary ? data !== shownData : xyz !== shownXyz) {
      report("load", binary ? viewer.load(data, frame, "config.aeb")
                            : viewer.load(xyz, frame));
      shownXyz = binary ? null : xyz;
      shownData = binary ? data : null;
      shownFrame = frame;
    } else if (frame !== shownFrame) {
      report(`frame ${frame}`, viewer.frame(frame));
      shownFrame = frame;
    }
    const commands = model.get("commands") || [];
    const values = model.get("values") || {};
    if (commands.length < done) done = commands.length;  // list was reset
    for (; done < commands.length; done++) {
      const line = commands[done], value = values[line];
      if (line.startsWith("set_aux ") || line === "set_positions") {
        // (no value: it was for a configuration or frame since replaced)
        if (!value) continue;
        report(line, line === "set_positions"
          ? viewer.setPositions(value.data, value.cell)
          : viewer.setProperty(line.slice(8), value.data, value.cols));
      } else report(line, viewer.command(line));
    }
  }

  const resize = () => {
    viewer.resize(model.get("width"), model.get("height"));
    log.style.maxWidth = model.get("width") + "px";
  };
  const onMessage = (message) => {
    if (!message || message.type !== "capture") return;
    viewer.step();
    canvas.toBlob(async (blob) => {
      model.set("png", new DataView(await blob.arrayBuffer()));
      model.save_changes();
    }, "image/png");
  };

  model.on("change:xyz", sync);
  model.on("change:data", sync);
  model.on("change:frame", sync);
  model.on("change:commands", sync);
  model.on("change:width", resize);
  model.on("change:height", resize);
  model.on("msg:custom", onMessage);
  sync();

  return () => {
    model.off("change:xyz", sync);
    model.off("change:data", sync);
    model.off("change:frame", sync);
    model.off("change:commands", sync);
    model.off("change:width", resize);
    model.off("change:height", resize);
    model.off("msg:custom", onMessage);
    viewer.destroy();
  };
}

export default { render };
