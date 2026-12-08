"""Tests of the Python side of the widget (the browser side is tested
by wasm/test.mjs)."""
import pathlib

import pytest

import atomeye_widget
from atomeye_widget import AtomEyeWidget, to_extxyz

XYZ = """2
Lattice="5 0 0 0 5 0 0 0 5" Properties=species:S:1:pos:R:3 pbc="T T T"
Si 0 0 0
Si 1.3 1.3 1.3
"""


def test_text_passes_through():
    text, n = to_extxyz(XYZ + XYZ)
    assert n == 2 and text == XYZ + XYZ
    with pytest.raises(ValueError):
        to_extxyz("this is not xyz\n")


def test_widget_state():
    w = AtomEyeWidget(XYZ + XYZ, frame=1, width=320, height=240,
                      commands=["toggle_bond_mode"])
    assert (w.n_frames, w.frame, w.width, w.height) == (2, 1, 320, 240)
    assert w.startup is None            # the viewer's default
    assert AtomEyeWidget(XYZ, startup="").startup == ""
    w.frame = -2
    assert w.frame == 0
    with pytest.raises(Exception):
        w.frame = 2
    w.run_command(" rotate 0 0.1 ")
    w.run_script("# a comment\nnormal_coloring\n\nredraw\n")
    assert w.commands == ["toggle_bond_mode", "rotate 0 0.1",
                          "normal_coloring", "redraw"]
    with pytest.raises(ValueError):
        w.run_command("a\nb")
    with pytest.raises(IndexError):
        w.show(XYZ, frame=3)
    w.show(XYZ)
    assert (w.n_frames, w.frame) == (1, 0)
    w._on_message(w, {"type": "message", "command": "x", "message": "unknown command"}, [])
    assert w.messages == [("x", "unknown command")]



def test_values():
    np = pytest.importorskip("numpy")
    w = AtomEyeWidget(XYZ + XYZ.replace("Si 1.3", "Si 1.5"))
    w.set_property("q", [0.5, -0.5])
    w.set_property("f", np.arange(6.0).reshape(2, 3))
    w.set_positions([[0, 0, 0], [1, 1, 1]], cell=np.eye(3) * 6)
    w.aux_property_coloring(np.array([1.0, 2.0]))
    assert w.commands == ["set_aux q", "set_aux f", "set_positions",
                          "set_aux _aux", "aux_property_coloring _aux"]
    q = w.values["set_aux q"]
    assert q["cols"] == 1 and np.frombuffer(q["data"]).tolist() == [0.5, -0.5]
    assert w.values["set_aux f"]["cols"] == 3
    assert w.values["set_positions"]["cell"] == [6, 0, 0, 0, 6, 0, 0, 0, 6]
    # the latest values of a name are what a new view gets
    w.set_property("q", [1.0, 2.0])
    assert np.frombuffer(w.values["set_aux q"]["data"]).tolist() == [1.0, 2.0]
    assert w.commands.count("set_aux q") == 2
    for bad in ([1.0], [[1.0, 2.0]], np.zeros((2, 2, 2))):
        with pytest.raises(ValueError):
            w.set_property("q", bad)
    with pytest.raises(ValueError):
        w.set_property("two words", [1.0, 2.0])
    with pytest.raises(ValueError):
        w.set_positions(np.zeros((2, 2)))
    # the bytes go to the browser as binary buffers (ipywidgets and
    # marimo take them out of the state the same way)
    from ipywidgets.widgets.widget import _remove_buffers
    state, paths, buffers = _remove_buffers(w.get_state())
    assert ["values", "set_aux q", "data"] in paths
    assert sum(len(b) for b in buffers) >= 8 * (2 + 6 + 6 + 2)
    # they were for the frame on show
    w.frame = 1
    assert w.values == {}
    w.set_property("q", [3.0, 4.0])
    w.show(XYZ)
    assert w.values == {}
    with pytest.raises(RuntimeError):
        AtomEyeWidget().set_property("q", [1.0])

def test_atoms_go_as_numbers():
    np = pytest.importorskip("numpy")
    ase_build = pytest.importorskip("ase.build")
    from atomeye_widget._arrays import Plan
    frames = [ase_build.bulk("Si", cubic=True),
              ase_build.bulk("Cu", cubic=True) * (2, 2, 2),
              ase_build.molecule("H2O")]
    frames[2].center(vacuum=3.0)
    w = AtomEyeWidget(frames, frame=2)
    assert w.xyz == "" and w.data.startswith(b"AtomEye arrays 1\n")
    assert len(w.data) == Plan(frames).size
    assert (w.n_frames, w.frame, w._sizes) == (3, 2, [8, 32, 3])
    # set_property() takes the size of the frame on show
    w.set_property("q", [1.0, 2.0, 3.0])
    w.frame = 1
    with pytest.raises(ValueError):
        w.set_property("q", [1.0, 2.0, 3.0])
    w.set_property("q", np.zeros(32))
    # text is still taken as it is
    w.show(XYZ)
    assert w.data == b"" and w.xyz == XYZ and w._sizes == [2]
    # the binary state goes to the browser as a buffer, not as text
    w.show(frames[0])
    from ipywidgets.widgets.widget import _remove_buffers
    _, paths, buffers = _remove_buffers(w.get_state())
    assert ["data"] in paths and sum(len(b) for b in buffers) >= len(w.data)

def test_ase_atoms():
    ase_build = pytest.importorskip("ase.build")
    np = pytest.importorskip("numpy")
    atoms = ase_build.molecule("H2O")
    atoms.new_array("charge", np.array([-0.8, 0.4, 0.4]))
    atoms.new_array("label", np.array(["a", "b", "c"]))   # cannot be shown
    text, n = to_extxyz([atoms, atoms])
    assert n == 2
    lines = text.splitlines()
    assert lines[0] == "3" and len(lines) == 10
    assert "Properties=species:S:1:pos:R:3:Z:I:1:charge:R:1 " in lines[1]
    assert 'pbc="F F F"' in lines[1]
    # padded cell: no zero-length cell vectors for a molecule
    lattice = [float(x) for x in lines[1].split('"')[1].split()]
    assert min(lattice[0], lattice[4], lattice[8]) >= 1.0
    assert lines[2].split()[0] == "O" and lines[2].split()[-1] == "-0.8"
    assert AtomEyeWidget(atoms).n_frames == 1


def test_ase_viewer_plugin():
    pytest.importorskip("ase.utils.plugins")
    from importlib.metadata import entry_points
    from ase.build import bulk
    from ase.visualize import view
    if not [e for e in entry_points(group="ase.visualize")
            if e.name == "atomeye_widget"]:
        pytest.skip("atomeye-widget is not installed")
    atoms = bulk("Cu", cubic=True)
    w = view(atoms, viewer="atomeye_widget", repeat=(2, 2, 2), width=300)
    assert isinstance(w, AtomEyeWidget)
    assert w.data.startswith(b"AtomEye arrays 1\n") and w._sizes == [32]
    assert w.width == 300
    w = view([atoms, atoms], viewer="atomeye_widget", frame=1)
    assert (w.n_frames, w.frame) == (2, 1)


def test_bundle_is_packaged():
    bundle = pathlib.Path(atomeye_widget.__file__).parent / "static" / "widget.js"
    if not bundle.exists():
        pytest.skip("widget.js has not been built (wasm/build.sh)")
    text = bundle.read_text(encoding="utf-8")
    assert "export" in text and "atomeye_wasm_step" in text
