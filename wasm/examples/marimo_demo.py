import marimo

__generated_with = "0.26.0"
app = marimo.App(width="medium")


@app.cell
async def _():
    import sys

    import marimo as mo

    # As a WASM notebook (e.g. the copy on GitHub Pages) Python runs in the
    # browser, and the widget is installed from the wheel published next
    # to the notebook; public/wheel.txt has its file name.
    if "pyodide" in sys.modules:
        import micropip
        from pyodide.http import pyfetch

        public = str(mo.notebook_location() / "public")
        wheel = (await (await pyfetch(public + "/wheel.txt")).string()).strip()
        await micropip.install(["ase", public + "/" + wheel])
    installed = True
    return installed, mo


@app.cell
def _(installed):
    assert installed
    import numpy as np
    from ase.build import bulk
    from atomeye_widget import AtomEyeWidget
    return AtomEyeWidget, bulk, np


@app.cell
def _(mo):
    mo.md(
        """
        # AtomEye in the browser

        [AtomEye](https://github.com/jameskermode/AtomEye) compiled to
        WebAssembly, as a [marimo](https://marimo.io) widget driven from
        [ASE](https://ase-lib.org). Drag to rotate, Shift-drag to
        translate, use the wheel to move in and out, and right-click an
        atom for information about it (under "AtomEye output"). Click on
        the view to give it the keyboard: `b` toggles bonds, `Delete` and
        `Insert` step through the frames, and `?` lists all the shortcuts.
        """
    )
    return


@app.cell
def _(AtomEyeWidget, bulk, mo, np):
    # a small trajectory: silicon with growing random displacements
    rng = np.random.default_rng(0)
    frames = []
    for amplitude in np.linspace(0.0, 0.3, 11):
        atoms = bulk("Si", cubic=True) * (3, 3, 3)
        displacement = amplitude * rng.normal(size=(len(atoms), 3))
        atoms.positions += displacement
        atoms.new_array("displacement", np.linalg.norm(displacement, axis=1))
        frames.append(atoms)

    viewer = mo.ui.anywidget(AtomEyeWidget(frames, width=560, height=420))
    frame = mo.ui.slider(0, len(frames) - 1, label="frame")
    colour = mo.ui.dropdown(["element", "displacement", "coordination"],
                            value="element", label="colour by")
    bonds = mo.ui.checkbox(value=True, label="bonds")
    return bonds, colour, frame, viewer


@app.cell
def _(bonds, colour, frame, mo, viewer):
    mo.vstack([mo.hstack([frame, colour, bonds], justify="start"), viewer])
    return


@app.cell
def _(frame, viewer):
    viewer.widget.frame = frame.value
    return


@app.cell
def _(colour, viewer):
    viewer.widget.run_command({
        "element": "normal_coloring",
        "displacement": "aux_property_coloring displacement",
        "coordination": "toggle_coordination_coloring",
    }[colour.value])
    return


@app.cell
def _(bonds, viewer):
    # (toggles, so only act when the checkbox and the viewer disagree;
    # the widget shows bonds to begin with)
    if bonds.value != getattr(viewer.widget, "_bonds_shown", True):
        viewer.widget._bonds_shown = bonds.value
        viewer.widget.run_command("toggle_bond_mode")
    return


if __name__ == "__main__":
    app.run()
