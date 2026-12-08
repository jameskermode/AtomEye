"""Headless test of the atomeye Python module with ASE Atoms objects.

Every viewer is created with nowindow=True, so rendering is offscreen and
no display is needed. `meson test` puts the freshly built module on
PYTHONPATH; to run by hand, `pip install .` first.
"""
import os
import sys
import tempfile

import numpy as np

try:
    from ase.build import bulk, molecule
except ImportError:
    print('ASE is not installed, skipping')
    sys.exit(77)

import atomeye

out = tempfile.mkdtemp()


def capture(viewer, name):
    path = os.path.join(out, name)
    viewer.capture(path)
    viewer.wait()
    assert os.path.getsize(path) > 0, path
    return path


at = bulk('Si', cubic=True) * (3, 3, 3)
at.rattle(0.05, seed=1)
at.numbers[::9] = 6
at.new_array('force', np.random.default_rng(0).normal(size=(len(at), 3)))
cell_before = at.cell.array.copy()

# single Atoms object
v = atomeye.view(at, nowindow=True)
v.wait()
assert v.is_alive
v.resize(300, 300)
capture(v, 'si.png')

# colour by a per-atom array: vectors appear as name0, name1, name2
v.aux_property_coloring('force0')
capture(v, 'si_force.png')

visible = v.get_visible()
assert 0 < len(visible) <= len(at)
assert all(0 <= i < len(at) for i in visible)

# list of Atoms as a trajectory
traj = []
for i in range(3):
    a = at.copy()
    a.positions[:, 0] += 0.3 * i
    traj.append(a)
v.show(traj, frame=0)
v.wait()
v.forward()
v.wait()
assert v._frame == 1
v.last()
v.wait()
assert v._frame == 2
assert v.gcat() is traj[2]

# a different number of atoms, no periodic boundaries, and no "force"
# array even though the viewer is still colouring by force0
mol = molecule('C6H6')
mol.center(vacuum=4.0)
v.show(mol)
v.wait()
capture(v, 'benzene.png')

# viewing must not modify the user's Atoms
assert np.array_equal(at.cell.array, cell_before)
assert np.array_equal(mol.get_pbc(), [False, False, False])

# A second, independent viewer. Each viewer loads its own copy of the
# extension module to get its own global state; on macOS the copies turn
# out to share state and the second viewer never starts, so only one
# viewer per process works there for now.
if sys.platform != 'darwin':
    v2 = atomeye.AtomEyeViewer(bulk('Cu', cubic=True) * (3, 3, 3), nowindow=True)
    v2.wait()
    assert v2._viewer_id != v._viewer_id
    assert len(atomeye.viewers) == 2
    capture(v2, 'cu.png')
    capture(v, 'benzene2.png')

# set_property and set_positions, without loading the atoms again
import set_values_check
set_values_check.check(v, bulk('Si', cubic=True) * (3, 3, 3), out, 'in-process')

print('atomeye ASE test passed')
