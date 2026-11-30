import marimo

app = marimo.App(width="medium")


@app.cell
def _():
    import marimo as mo
    import numpy as np
    from ase.build import bulk
    from atomeye_widget import AtomEyeWidget
    return AtomEyeWidget, bulk, mo, np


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
    bonds = mo.ui.checkbox(label="bonds")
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
    # (toggles, so only act when the checkbox and the viewer disagree)
    if bonds.value != getattr(viewer.widget, "_bonds_shown", False):
        viewer.widget._bonds_shown = bonds.value
        viewer.widget.run_command("toggle_bond_mode")
    return


if __name__ == "__main__":
    app.run()
