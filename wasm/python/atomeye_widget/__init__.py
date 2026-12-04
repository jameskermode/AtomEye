"""AtomEye as a notebook widget.

The viewer runs in the browser as WebAssembly, so this works wherever
anywidget does - marimo (including WASM notebooks), Jupyter, VS Code -
without the compiled ``atomeye`` package or a display on the server::

    from ase.build import bulk
    from atomeye_widget import AtomEyeWidget

    w = AtomEyeWidget(bulk("Si", cubic=True) * (3, 3, 3))
    w                                  # in marimo: mo.ui.anywidget(w)
    w.run_command("toggle_bond_mode")

The mouse and the keyboard work in the widget as they do in AtomEye on
the desktop; click on it first to give it the keyboard.

AtomEye is by Ju Li, with the scripting interface of AtomEye 3 by
Futoshi Shimizu: J. Li, Modelling Simul. Mater. Sci. Eng. 11 (2003) 173.
"""

import pathlib
from io import StringIO

import anywidget
import traitlets

# the version of AtomEye (meson.build) whose viewer is in static/widget.js
__version__ = "3.3.1"
__all__ = ["AtomEyeWidget", "to_extxyz", "view_atomeye_widget"]

_STATIC = pathlib.Path(__file__).parent / "static"

# ASE array names and what AtomEye calls them
_NAME_MAP = {"positions": "pos", "masses": "mass", "numbers": "Z"}


def _extxyz_frame(atoms):
    """One Extended XYZ frame for an ase.Atoms, as AtomEye wants it.

    The cell is padded in non-periodic directions and only per-atom arrays
    the viewer can show (real, integer and logical ones) are included.
    """
    import numpy as np

    n = len(atoms)
    cell = np.array(atoms.get_cell(), dtype=float)
    pbc = np.asarray(atoms.get_pbc(), dtype=bool)
    pos = np.asarray(atoms.positions, dtype=float)
    for i, p in enumerate(pbc):
        if not p and n > 0:
            extent = pos[:, i].max() - pos[:, i].min()
            cell[i, i] = max(cell[i, i], max(1.0, 2 * extent))

    props = ["species:S:1", "pos:R:3"]
    columns = [pos]
    formats = ["%.10g"] * 3
    for key, value in atoms.arrays.items():
        if key == "positions":
            continue
        name = _NAME_MAP.get(key, key)
        value = np.asarray(value)
        if value.ndim == 1:
            value = value.reshape(n, 1)
        if value.ndim != 2 or value.shape[0] != n or value.shape[1] == 0:
            continue
        if not name or any(c in name for c in ':= "\t\n'):
            continue
        kind = value.dtype.kind
        if kind == "f":
            code, fmt = "R", "%.10g"
        elif kind in "iub":
            code, fmt = "I", "%d"
            value = value.astype(int)
        else:
            continue
        props.append("%s:%s:%d" % (name, code, value.shape[1]))
        columns.append(value)
        formats.extend([fmt] * value.shape[1])

    body = StringIO()
    if n > 0:
        np.savetxt(body, np.column_stack(columns), fmt=" ".join(formats))
    rows = body.getvalue().splitlines()
    lattice = " ".join("%.10g" % x for x in cell.ravel())
    header = 'Lattice="%s" Properties=%s pbc="%s"' % (
        lattice, ":".join(props), " ".join("T" if p else "F" for p in pbc))
    lines = [str(n), header]
    lines.extend("%s %s" % (s, row)
                 for s, row in zip(atoms.get_chemical_symbols(), rows))
    return "\n".join(lines) + "\n"


def to_extxyz(atoms):
    """Extended XYZ text and number of frames for `atoms`.

    `atoms` is an ase.Atoms, a sequence of them (a trajectory), or text
    that is already in Extended XYZ format.
    """
    if isinstance(atoms, str):
        text = atoms if atoms.endswith("\n") else atoms + "\n"
        return text, _count_frames(text)
    if hasattr(atoms, "get_chemical_symbols"):
        atoms = [atoms]
    frames = [_extxyz_frame(a) for a in atoms]
    if not frames:
        raise ValueError("no frames to show")
    return "".join(frames), len(frames)


def _count_frames(text):
    lines = text.splitlines()
    i = count = 0
    while i < len(lines) and lines[i].strip():
        try:
            i += int(lines[i].split()[0]) + 2
        except ValueError:
            raise ValueError("not Extended XYZ text: line %d should be "
                             "a number of atoms" % (i + 1)) from None
        count += 1
    return count


class AtomEyeWidget(anywidget.AnyWidget):
    """AtomEye viewer for marimo and Jupyter notebooks.

    Parameters
    ----------
    atoms : ase.Atoms, sequence of ase.Atoms, or str
        What to show: a configuration, a trajectory, or Extended XYZ text.
    frame : int
        Which frame of a trajectory to show first.
    width, height : int
        Size of the view in pixels.
    commands : sequence of str
        AtomEye commands to run once the configuration is shown.
    startup : str, optional
        AtomEye commands a new view runs before anything else, one per
        line. By default the atoms are drawn at a third of their usual
        size and bonds are shown; pass ``""`` for AtomEye's own defaults
        (full-size atoms, no bonds).
    """

    _esm = _STATIC / "widget.js"

    xyz = traitlets.Unicode("").tag(sync=True)
    frame = traitlets.Int(0).tag(sync=True)
    width = traitlets.Int(600).tag(sync=True)
    height = traitlets.Int(450).tag(sync=True)
    commands = traitlets.List(traitlets.Unicode()).tag(sync=True)
    startup = traitlets.Unicode(None, allow_none=True).tag(sync=True)
    png = traitlets.Bytes(b"").tag(sync=True)

    def __init__(self, atoms=None, *, frame=0, width=600, height=450,
                 commands=(), startup=None, **kwargs):
        super().__init__(width=width, height=height,
                         commands=list(commands), startup=startup, **kwargs)
        self.n_frames = 0
        #: (command, message) pairs the viewer has reported, mostly errors
        self.messages = []
        self.on_msg(self._on_message)
        if atoms is not None:
            self.show(atoms, frame)

    def _on_message(self, _widget, content, _buffers):
        if isinstance(content, dict) and content.get("type") == "message":
            self.messages.append((content.get("command"),
                                  content.get("message")))

    @traitlets.validate("frame")
    def _valid_frame(self, proposal):
        frame = proposal["value"]
        n = getattr(self, "n_frames", 0)
        if n and not -n <= frame < n:
            raise traitlets.TraitError(
                "frame %d out of range: there are %d" % (frame, n))
        return frame % n if n else frame

    def show(self, atoms, frame=0):
        """Show a new configuration or trajectory, keeping the view."""
        text, n = to_extxyz(atoms)
        if not -n <= frame < n:
            raise IndexError("frame %d out of range: there are %d" % (frame, n))
        self.n_frames = n
        with self.hold_sync():
            self.frame = frame % n
            self.xyz = text

    def run_command(self, command):
        """Run an AtomEye command, such as ``"toggle_bond_mode"``,
        ``"aux_property_coloring 0"`` or ``"rotate 0 0.1"``.

        Commands run in the browser, so nothing is returned; errors are
        shown under the view and collected in `messages`.
        """
        command = command.strip()
        if "\n" in command:
            raise ValueError("one command at a time: see run_script()")
        if command and not command.startswith("#"):
            self.commands = self.commands + [command]

    def run_script(self, script):
        """Run a script of AtomEye commands, one per line."""
        lines = [l.strip() for l in script.splitlines()]
        self.commands = self.commands + [
            l for l in lines if l and not l.startswith("#")]

    def aux_property_coloring(self, name):
        """Colour the atoms by the per-atom property `name`."""
        self.run_command("aux_property_coloring %s" % name)

    def capture(self):
        """Ask the browser for the view as a PNG. It arrives in `png`
        shortly afterwards (observe the trait to be told when)."""
        self.send({"type": "capture"})


# ----------------------------------------------------------------------
# ASE viewer plugin:
#
#   from ase.visualize import view
#   view(atoms, viewer="atomeye_widget")
#
# ASE finds VIEWER_ENTRYPOINT through the "ase.visualize" entry point
# declared in pyproject.toml, and calls view_atomeye_widget().
# ----------------------------------------------------------------------

def view_atomeye_widget(atoms, data=None, repeat=None, **kwargs):
    """Show `atoms` (an Atoms object or a list of them) in a notebook.

    This is the function behind
    ``ase.visualize.view(atoms, viewer="atomeye_widget")``. It returns an
    :class:`AtomEyeWidget`, which a notebook shows when it is the value of
    a cell (in marimo, wrap it: ``mo.ui.anywidget(view(...))``). Keyword
    arguments are passed on to :class:`AtomEyeWidget`. `data` (a volumetric
    dataset) is not supported and is ignored.
    """
    if repeat is not None:
        if hasattr(atoms, "get_chemical_symbols"):
            atoms = atoms.repeat(repeat)
        else:
            atoms = [a.repeat(repeat) for a in atoms]
    return AtomEyeWidget(atoms, **kwargs)


try:
    from ase.utils.plugins import ExternalViewer
except ImportError:      # ASE not installed, or too old to have viewer plugins
    pass
else:
    VIEWER_ENTRYPOINT = ExternalViewer(
        desc="View atoms in a notebook using AtomEye (WebAssembly)",
        module="atomeye_widget",
    )
