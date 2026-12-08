"""set_property and set_positions give the pictures of a load.

Shared by test_ase.py (the in-process viewer) and test_process.py
(the viewer as a process, through shared memory). One viewer is used
throughout, as on macOS only one in-process viewer works.
"""

import filecmp
import os

import numpy as np


def _decimal(x):
    # what the text a process viewer is given keeps of a number, so that
    # a load and set_positions are of the same positions
    return np.vectorize(lambda v: float('%.10g' % v))(x)


def check(v, atoms, outdir, tag):
    rng = np.random.default_rng(0)
    n = len(atoms)
    q = rng.normal(size=n)
    f = rng.normal(size=(n, 3))
    moved = _decimal(atoms.positions + rng.normal(scale=0.15, size=(n, 3)))
    cell = _decimal(atoms.cell[:] * 1.03)

    def pic(name):
        path = os.path.join(outdir, '%s-%s.png' % (tag, name))
        v.capture(path)
        v.wait()
        assert os.path.getsize(path) > 0, path
        return path

    def same(a, b, what):
        assert filecmp.cmp(a, b, shallow=False), '%s: %s differs from %s' % (what, a, b)

    # what loads of atoms that have them give
    b = atoms.copy()
    b.arrays['q'] = q
    b.arrays['f'] = f
    v.show(b)
    v.aux_property_coloring('q')
    ref_q = pic('ref_q')
    v.aux_property_coloring('f1')
    ref_f = pic('ref_f')
    c = b.copy()
    c.positions = moved
    v.show(c)
    v.aux_property_coloring('q')
    ref_m = pic('ref_m')
    d = c.copy()
    d.set_cell(cell, scale_atoms=False)
    v.show(d)
    ref_c = pic('ref_c')

    # the same, set from Python on atoms that do not have them
    v.show(atoms)
    v.set_property('q', q)
    v.aux_property_coloring('q')
    same(ref_q, pic('q'), 'set_property')
    v.set_property('f', f)
    v.aux_property_coloring('f1')
    same(ref_f, pic('f'), 'set_property of three columns')
    v.aux_property_coloring('q')
    v.set_positions(moved)
    same(ref_m, pic('m'), 'set_positions')
    v.set_positions(moved, cell=cell)
    same(ref_c, pic('c'), 'set_positions with a cell')
    # the property coloured by, replaced, is shown again
    v.set_property('q', -q)
    assert not filecmp.cmp(ref_c, pic('neg'), shallow=False), 'not recoloured'
    # an array of the Atoms is sent when it is coloured by, as it is now
    atoms.arrays['r'] = q
    v.aux_property_coloring('r')
    atoms.arrays['r'] = -q
    v.aux_property_coloring('r')
    same(pic('neg'), pic('r'), 'an array changed in place')
    del atoms.arrays['r']
    # values, and indices, can be coloured by directly
    v.aux_property_coloring(-q)
    same(pic('neg'), pic('values'), 'colouring by values')
    v.aux_property_coloring([0, 1])
    pic('indices')
    for bad in (('q', q[:-1]), ('two words', q)):
        try:
            v.set_property(*bad)
        except ValueError:
            pass
        else:
            raise AssertionError('set_property%r was not refused' % (bad[0],))
    v.show(atoms)
    v.wait()   # (the in-process viewer's show() only asks for a redraw)
    print('%s: set_property and set_positions give the pictures of a load' % tag)
