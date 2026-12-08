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
__version__ = "3.3.4"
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
    from ._arrays import padded_cell

    n = len(atoms)
    cell = padded_cell(atoms)
    pbc = np.asarray(atoms.get_pbc(), dtype=bool)
    pos = np.asarray(atoms.positions, dtype=float)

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


def _frame_sizes(text):
    """The number of atoms of each frame of Extended XYZ text."""
    lines = text.splitlines()
    i = 0
    sizes = []
    while i < len(lines) and lines[i].strip():
        try:
            n = int(lines[i].split()[0])
        except ValueError:
            raise ValueError("not Extended XYZ text: line %d should be "
                             "a number of atoms" % (i + 1)) from None
        sizes.append(n)
        i += n + 2
    return sizes


def _count_frames(text):
    return len(_frame_sizes(text))


def _doubles(values, n, cols, what):
    """values as the bytes of n rows of `cols` doubles, and its columns."""
    import numpy as np
    values = np.ascontiguousarray(values, dtype=np.float64)
    if values.ndim == 1 and cols is None:
        cols = 1
    elif values.ndim == 2 and cols in (None, values.shape[1]):
        cols = values.shape[1]
    else:
        raise ValueError("%s: expected %s, got shape %s" % (
            what, "(%d,)" % n if cols is None else "(%d, %d)" % (n, cols),
            values.shape))
    if values.shape[0] != n:
        raise ValueError("%s: expected %d rows, got shape %s"
                         % (what, n, values.shape))
    return values.tobytes(), cols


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

    # what is shown: ASE Atoms as AtomEye arrays (numbers, not text:
    # _arrays.py), or Extended XYZ text as it was given
    data = traitlets.Bytes(b"").tag(sync=True)
    xyz = traitlets.Unicode("").tag(sync=True)
    frame = traitlets.Int(0).tag(sync=True)
    width = traitlets.Int(600).tag(sync=True)
    height = traitlets.Int(450).tag(sync=True)
    commands = traitlets.List(traitlets.Unicode()).tag(sync=True)
    # numbers from Python for the frame on show (set_property() and
    # set_positions()): what is under a command of `commands` goes with
    # it, so that a new view of the widget does what the others did
    values = traitlets.Dict().tag(sync=True)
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
        self._sizes = []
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
        """Show a new configuration or trajectory, keeping the view.

        ASE Atoms, or a list of them (whose frames may differ in their
        atoms), go to the browser as the numbers they are; Extended XYZ
        text as it is.
        """
        if isinstance(atoms, str):
            text, n = to_extxyz(atoms)
            data, sizes = b"", _frame_sizes(text)
        else:
            from ._arrays import pack
            frames = [atoms] if hasattr(atoms, "get_positions") else list(atoms)
            if not frames:
                raise ValueError("no frames to show")
            text, n = "", len(frames)
            data, sizes = pack(atoms), [len(a) for a in frames]
        if not -n <= frame < n:
            raise IndexError("frame %d out of range: there are %d" % (frame, n))
        self.n_frames = n
        self._sizes = sizes
        with self.hold_sync():
            self.frame = frame % n
            self.xyz = text
            self.data = data
            self.values = {}

    @traitlets.observe("frame")
    def _frame_changed(self, change):
        # what set_property() and set_positions() gave was for the frame
        # that was on show
        if self.values:
            self.values = {}

    def _queue_values(self, command, value):
        with self.hold_sync():
            self.values = {**self.values, command: value}
            self.commands = self.commands + [command]

    def _atoms_on_show(self):
        if not self._sizes:
            raise RuntimeError("nothing is shown yet")
        return self._sizes[self.frame]

    def set_property(self, name, values):
        """Show per-atom `values` as the property `name` of the atoms on show.

        Only the numbers are sent, not the atoms again: the way to show
        something worked out in the notebook (``w.set_property("csp",
        csp)`` and then ``w.aux_property_coloring("csp")``). An array of
        one value per atom is `name`; one of k columns is `name0` ...
        `name(k-1)`. A property of that name is replaced, and if it is
        the one coloured by the colours follow. It holds for the frame on
        show: :meth:`show` or another frame takes it away.
        """
        name = str(name)
        if not name or len(name) > 60 or any(c.isspace() for c in name):
            raise ValueError("a property name must be a word of at most 60 "
                             "characters: %r" % (name,))
        data, cols = _doubles(values, self._atoms_on_show(), None, "set_property")
        self._queue_values("set_aux " + name, {"data": data, "cols": cols})

    def set_positions(self, positions, cell=None):
        """Move the atoms on show to `positions` (n by 3, Angstrom), and make
        the cell `cell` (3 by 3, a row an edge) if it is given. Species,
        properties and the view stay. Like :meth:`set_property`, for the
        frame on show."""
        data, _ = _doubles(positions, self._atoms_on_show(), 3, "set_positions")
        value = {"data": data, "cell": None}
        if cell is not None:
            import numpy as np
            value["cell"] = [float(x) for x in np.asarray(cell, dtype=float).reshape(9)]
        self._queue_values("set_positions", value)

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
        """Colour the atoms by the per-atom property `name`, or by per-atom
        values (sent with :meth:`set_property` as "_aux")."""
        if not isinstance(name, (str, int)):
            self.set_property("_aux", name)
            name = "_aux"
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
