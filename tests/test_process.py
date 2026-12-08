"""Test of atomeye.AtomEyeProcess, the viewer running as a separate process,
and of the ASE viewer plugin.

The viewer binary is taken from the ATOMEYE_BINARY environment variable
(set by `meson test`) or found as described in atomeye.find_binary().
Rendering is offscreen (nowindow=True), so no display is needed.
"""
import os
import re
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
    assert os.path.getsize(path) > 0, path
    return path


at = bulk('Si', cubic=True) * (3, 3, 3)
at.rattle(0.05, seed=1)
at.numbers[::9] = 6
at.new_array('force', np.random.default_rng(0).normal(size=(len(at), 3)))
at.new_array('tag2', np.arange(len(at)) % 3)
cell_before = at.cell.array.copy()

v = atomeye.AtomEyeProcess(at, nowindow=True)
assert v.is_alive
v.resize(300, 300)
capture(v, 'si.png')

# the viewer read back what was written: atom count, species and arrays
v.redraw()
assert 'got %d atoms' % len(at) in '\n'.join(v.output), v.output
v.aux_property_coloring('force0')
v.aux_property_coloring('tag2')
capture(v, 'si_tag.png')

# errors from the viewer become exceptions, and the viewer carries on
try:
    v.run_command('no_such_command')
except RuntimeError as err:
    assert 'unknown command' in str(err)
else:
    raise AssertionError('expected an error')
assert v.is_alive

# a list of Atoms is one multi-frame file
traj = []
for i in range(3):
    a = at.copy()
    a.positions[:, 0] += 0.3 * i
    traj.append(a)
v.show(traj, frame=0)
assert 'frame 0 of 3' in '\n'.join(v.output)
v.forward()
assert v.frame == 1 and 'frame 1 of 3' in '\n'.join(v.output)
v.last()
assert v.frame == 2 and v.gcat() is traj[2]
# the viewer's own frame stepping works on the same file
assert 'frame 0 of 3' in v.run_command('load_config_first')

# changing the atoms in place and redrawing
traj[0].positions[:, 2] += 0.1
v.frame = 0
v.redraw()

# a molecule: different atom count, no periodic boundaries, and no "force"
mol = molecule('C6H6')
mol.center(vacuum=4.0)
v.show(mol)
assert 'got 12 atoms' in '\n'.join(v.output)
capture(v, 'benzene.png')

# several viewers at once, on every platform
v2 = atomeye.AtomEyeProcess(bulk('Cu', cubic=True) * (3, 3, 3), nowindow=True)
capture(v2, 'cu.png')
capture(v, 'benzene2.png')
v2.close()
assert not v2.is_alive and v.is_alive

assert np.array_equal(at.cell.array, cell_before)

# set_property and set_positions, without loading the atoms again
import set_values_check
set_values_check.check(v, bulk('Si', cubic=True) * (3, 3, 3), out, 'process')

tmpdir = v._tmpdir
v.close()
assert not v.is_alive and not os.path.exists(tmpdir)

# a trajectory in shared memory (Atoms/Shared.c): the viewer keeps the
# block mapped, so it is shown and stepped through after its name has
# gone, and gives the pictures of the same frames from a file
# (the packer by its path: the widget package itself needs anywidget)
import importlib.util
spec = importlib.util.spec_from_file_location('_arrays', os.path.join(
    os.path.dirname(os.path.abspath(__file__)), '..', 'wasm', 'python',
    'atomeye_widget', '_arrays.py'))
_arrays = importlib.util.module_from_spec(spec)
spec.loader.exec_module(_arrays)
Plan = _arrays.Plan
from multiprocessing import shared_memory
import filecmp
traj = [bulk('Si', cubic=True) * (2, 2, 2) for _ in range(3)]
for i, a in enumerate(traj):
    a.rattle(0.1, seed=i)
    # (as the text written for a list of Atoms has them)
    a.positions = np.vectorize(lambda x: float('%.10g' % x))(a.positions)
    a.new_array('q', np.arange(len(a)) * (i + 1.0))
v = atomeye.AtomEyeProcess(traj, nowindow=True)
plan = Plan(traj)
shm = shared_memory.SharedMemory(create=True, size=plan.size)
plan.write(shm.buf)
w = atomeye.AtomEyeProcess(traj[0], nowindow=True)
w.run_command('load_config shm:%s:0' % shm.name)
shm.close()
shm.unlink()
for k in (2, 1):
    v.frame = k
    v.aux_property_coloring('q')
    w.run_command('load_config shm:%s:%d' % (shm.name, k))
    w.aux_property_coloring('q')
    a, b = capture(v, 'file%d.png' % k), capture(w, 'shm%d.png' % k)
    assert filecmp.cmp(a, b, shallow=False), (a, b)
w.run_command('load_config_forward')
assert 'frame 2 of 3' in '\n'.join(w.output), w.output
# frames of different sizes (a training set rather than a trajectory)
mixed = [bulk('Si', cubic=True), bulk('Cu', cubic=True) * (2, 2, 2),
         molecule('C6H6'), bulk('Si', cubic=True) * (3, 1, 1)]
mixed[2].center(vacuum=3.0)
plan = Plan(mixed)
shm = shared_memory.SharedMemory(create=True, size=plan.size)
plan.write(shm.buf)
w.run_command('load_config shm:%s:0' % shm.name)
shm.close()
shm.unlink()
seen = []
for k in range(len(mixed)):
    w.run_command('load_config shm:%s:%d' % (shm.name, k))
    seen.append(int(re.search(r'got (\d+) atoms', '\n'.join(w.output)).group(1)))
assert seen == [len(a) for a in mixed], seen
w.run_command('load_config_last')
assert 'frame 3 of 4' in '\n'.join(w.output), w.output
v.close()
w.close()
print('a trajectory in shared memory, and frames of different sizes')

# ASE viewer plugin: ase.visualize.view(atoms, viewer='atomeye')
from ase.visualize import view
from ase.visualize.viewers import VIEWERS

if 'atomeye' in VIEWERS:
    handle = view(at, viewer='atomeye', nowindow=True, repeat=(2, 1, 1))
    assert handle.viewer.is_alive
    handle.viewer.redraw()
    assert 'got %d atoms' % (2*len(at)) in '\n'.join(handle.viewer.output), \
        handle.viewer.output
    capture(handle.viewer, 'plugin.png')
    handle.viewer.run_command('resize 200 200')
    handle.viewer._proc.stdin.write('quit\n')
    handle.viewer._proc.stdin.flush()
    assert handle.wait() == 0          # what view(..., block=True) calls
    print('ASE plugin tested')
else:
    # the entry point only exists once the package is installed
    handle = atomeye.view_atomeye(at, nowindow=True)
    assert handle.viewer.is_alive
    handle.viewer.close()
    print('ASE plugin not installed: tested view_atomeye() directly')

# the `atomeye` command converts "ase:file" with the Python it runs under,
# which has ASE, and not with whatever "python3" the PATH has
import shutil
import subprocess
if os.name != 'nt':
    where = tempfile.mkdtemp()
    with open(os.path.join(where, 'python3'), 'w') as f:
        f.write('#!/bin/sh\nexit 1\n')
    os.chmod(os.path.join(where, 'python3'), 0o755)
    from ase.io import write
    write(os.path.join(where, 'POSCAR'), at, format='vasp')
    with open(os.path.join(where, 'tool.script'), 'w') as f:
        f.write('resize 200 150\ncapture_png tool.png\nquit\n')
    env = dict(os.environ, PATH=where + os.pathsep + os.environ['PATH'],
               ATOMEYE_BINARY=os.path.abspath(atomeye.find_binary()),
               PYTHONPATH=os.path.dirname(os.path.dirname(
                   os.path.abspath(atomeye.__file__))))
    env.pop('ATOMEYE_PYTHON', None)
    done = subprocess.run(
        [sys.executable, '-c', 'import atomeye; atomeye.main()', '-nowindow',
         '-f=tool.script', 'ase:POSCAR'], cwd=where, env=env,
        stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT, universal_newlines=True)
    assert done.returncode == 0, done.stdout
    assert os.path.exists(os.path.join(where, 'tool.png')), done.stdout
    env = {'ATOMEYE_PYTHON': 'mine'}
    atomeye._own_python(env)
    assert env['ATOMEYE_PYTHON'] == 'mine'
    shutil.rmtree(where)
    print('the command uses its own Python for ASE')

print('atomeye process test passed')
