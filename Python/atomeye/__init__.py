# HQ XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
# HQ X
# HQ X   quippy: Python interface to QUIP atomistic simulation library
# HQ X
# HQ X   Copyright James Kermode 2010
# HQ X
# HQ X   Released under the MIT licence: see the file LICENSE at the top of
# HQ X   the AtomEye source tree. (Before 2026 this file was under the GNU
# HQ X   General Public License, version 2.)
# HQ X
# HQ X   When using this software, please cite the following reference:
# HQ X
# HQ X   http://www.jrkermode.co.uk/quippy
# HQ X
# HQ XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX

"""

This module provides the :class:`AtomEyeViewer` class, which is a high-level
interface for interactive visualisation of Atoms objects using a `modified version
<http://www.jrkermode.co.uk/AtomEye>`_ of the `AtomEye <http://mt.seas.upenn.edu/Archive/Graphics/A/>`_
atomistic configuration viewer.

It works with `ASE <https://wiki.fysik.dtu.dk/ase/>`_ ``Atoms`` objects, or
lists of them, and anything else that provides ``get_cell()``, ``get_pbc()``,
``positions`` and an ``arrays`` dictionary of per-atom numpy arrays.

For example, to create and visualise and 8-atom silicon bulk cell::

   from ase.build import bulk
   from atomeye import AtomEyeViewer

   d = bulk('Si', cubic=True)
   viewer = AtomEyeViewer(d)

A window will pop up containing the silicon unit cell, which you can manipulate
with the mouse, by issuing commands in the the python console or
with a variety of AtomEye `keyboard shortcuts
<http://li.mit.edu/Archive/Graphics/A3/A3.html#keybinding>`_. To save an image in PNG format::

   viewer.capture('si8.png')

.. image:: si8.png
   :align: center

Then, to change the display to a :math:`2\times2\times2` supercell of
bulk silicon, change the background colour to black, set the size and
save an image you'd do the following::

   at = supercell(d, 2, 2, 2)
   viewer.show(at)

   viewer.change_bgcolor((0, 0, 0))
   viewer.resize(400,300)
   viewer.capture('si2x2x2.png')

.. image:: si2x2x2.png
   :align: center

Module attributes:

.. attribute:: viewers

   Dictionary mapping `window_id` to :class:`AtomEyeView` instances. There
   is one entry for each currently open AtomEye view window.

.. attribute:: default_state

   Dictionary of key/value pairs passed to :meth:`AtomEyeView.update` when
   a new window is created. Change this dictionary to modfiy the properties
   of new windows. The initial value is as follows::

     default_state = {
	 'variables' : {'n->xtal_mode': 1,
			'n->suppress_printout': 1,
			'n->bond_mode': 1,
			'n->atom_r_ratio': 0.5,
			'n->small_cell_err_handler': 1,
			'key->BackSpace': 'load_config_backward'
			},
	 'commands': ['xtal_origin_goto 0.5 0.5 0.5',
		      'toggle_parallel_projection'],
	 'cutoff_lengths': []
     }
"""

import sys
import time
import importlib.util
import os
import os.path
import shutil
import sys
import tempfile
import atexit
from math import ceil, log10
import numpy as np

__all__ = ['AtomEyeViewer', 'AtomEyeProcess', 'find_binary', 'view_atomeye', 'view', 'redraw', 'run_command', 'run_script', 'close',
           'setp', 'save_script', 'toggle_coordination_coloring', 'translate',
           'shift_xtal', 'rotate', 'advance', 'shift_cutting_plane', 'change_bgcolor',
           'change_atom_r_ratio', 'change_bond_radius', 'change_view_angle_amplification',
           'toggle_parallel_projection', 'toggle_bond_mode', 'toggle_small_cell_mode',
           'normal_coloring', 'aux_property_coloring', 'central_symmetry_coloring',
           'change_aux_property_threshold', 'reset_aux_property_thresholds',
           'toggle_aux_property_thresholds_saturation', 'toggle_aux_property_thresholds_rigid',
           'rcut_patch', 'select_gear', 'cutting_plane', 'shift_cutting_plane_to_anchor',
           'delete_cutting_plane', 'flip_cutting_plane', 'capture', 'change_wireframe_mode',
           'change_cutting_plane_wireframe_mode', 'get_frame', 'set_frame', 'get_delta',
           'set_delta', 'first', 'last', 'forward', 'backward', 'load_atom_color',
           'load_aux', 'look_at_the_anchor', 'observer_goto', 'xtal_origin_goto',
           'find_atom', 'resize', 'change_aux_colormap', 'draw_arrows', 'wait', 'display']

# Indices are zero-based by default; set_fortran_indexing(True) switches
# the atom indices passed to and from the viewer to one-based.
_fortran_indexing = False

def get_fortran_indexing():
    return _fortran_indexing

def set_fortran_indexing(fortran_indexing):
    global _fortran_indexing
    _fortran_indexing = fortran_indexing

__all__.extend(['get_fortran_indexing', 'set_fortran_indexing'])


def _is_trajectory(atoms):
    """True if `atoms` is a sequence of configurations rather than one.

    A single ase.Atoms object is itself iterable (over its atoms), so
    checking for __iter__ is not enough.
    """
    return hasattr(atoms, '__iter__') and not hasattr(atoms, 'get_positions')

                             

def _tmp_pkg(dir=None):
    """
    Create a temporary package.

    Returns (name, path)
    """
    while True:
        path = tempfile.mkdtemp(dir=dir)
        name = os.path.basename(path)
        # mkdtemp names are unique, but must also be valid, unused module
        # names. (Don't use importlib.util.find_spec here: once the temp
        # directory's parent is on sys.path it finds the new, empty
        # directory itself as a namespace package.)
        if name.isidentifier() and name not in sys.modules:
            break
        os.rmdir(path)
    with open(os.path.join(path, '__init__.py'), 'w') as init:
        pass

    # remove directory at exit
    atexit.register(shutil.rmtree, path)
    
    return name, path


class MultipleExtMod(object):
    """
    Load a unique copy of a module that can be treated as a "class instance".

    Adapted from code posted by Tod. A. Smith <Tod.A.Smith@aadc.com> to
    http://cens.ioc.ee/pipermail/f2py-users/2004-September/000921.html
    """

    count = {}

    def __init__(self, name):
        self.count = MultipleExtMod.count[name] = MultipleExtMod.count.setdefault(name, 0) + 1
        self.name = name
        # first find the "real" module on the "real" syspath
        spec = importlib.util.find_spec(name)
        if spec is None or spec.origin is None:
            raise ImportError('cannot find extension module %r: this installation of atomeye '
                              'has the viewer program only (as the wheel for Windows does), '
                              'so the in-process AtomEyeViewer is not available. Use '
                              'atomeye.AtomEyeProcess, or ase.visualize.view(atoms, '
                              'viewer="atomeye"), which run the viewer as a separate '
                              'process.' % name)
        srcpath = spec.origin
        # now create a temp directory for the bogus package
        self._pkgname, self._pkgdir = _tmp_pkg()

        # add parent directory to sys.path if necessary
        if os.path.dirname(self._pkgdir) not in sys.path:
            sys.path.append(os.path.dirname(self._pkgdir))
        
        # copy the original module to the new package
        shutil.copy(srcpath, self._pkgdir)
        # In a repaired wheel the module finds its bundled shared libraries
        # relative to its own location, so the copy needs them at the same
        # relative path: atomeye.libs/ from auditwheel on Linux, and
        # atomeye/.dylibs/ from delocate on macOS.
        srcdir = os.path.dirname(os.path.abspath(srcpath))
        for entry in os.listdir(srcdir):
            if entry.endswith('.libs') or entry.endswith('.dylibs'):
                os.symlink(os.path.join(srcdir, entry),
                           os.path.join(self._pkgdir, entry))
        dylibs = os.path.join(srcdir, 'atomeye', '.dylibs')
        if os.path.isdir(dylibs):
            os.mkdir(os.path.join(self._pkgdir, 'atomeye'))
            os.symlink(dylibs, os.path.join(self._pkgdir, 'atomeye', '.dylibs'))
        # import the module
        # __import__ returns the package, not the sub-module
        self._pkg = __import__(self._pkgname, globals(), locals(), [self.name])
        # return the module object
        self._module = getattr(self._pkg, self.name)
        # now add the module's stuff to this class instance
        self.__dict__.update(self._module.__dict__)


default_state = {
    'variables' : {'n->xtal_mode': 1,
                   'n->suppress_printout': 1,
                   'n->bond_mode': 1,
                   'n->small_cell_err_handler': 1,
                   'key->BackSpace': 'load_config_backward'
                   },
    'commands': ['xtal_origin_goto 0.5 0.5 0.5',
                 #'toggle_parallel_projection',
                 'resize 800 600',
                 'change_atom_r_ratio -2.0'],
    'cutoff_lengths': []
}

#: Above this many atoms a viewer starts with bonds off (``toggle_bond_mode``
#: turns them on): at a million atoms each picture with bonds takes seconds.
BONDS_MAX_ATOMS = 50000


def _initial_state(atoms):
    """default_state, with bonds off if `atoms` (or its first frame) is large."""
    import copy
    state = copy.deepcopy(default_state)
    first = atoms
    if _is_trajectory(atoms):
        first = atoms[0] if len(atoms) else None
    try:
        large = first is not None and len(first) > BONDS_MAX_ATOMS
    except TypeError:
        large = False
    if large:
        state['variables']['n->bond_mode'] = 0
    return state


def _per_atom(values, n, name):
    """values as C-contiguous float64 of n rows: no copy if it is one already."""
    values = np.ascontiguousarray(values, dtype=np.float64)
    if values.ndim not in (1, 2) or values.shape[0] != n:
        raise ValueError('%s: expected %d rows, got shape %s' % (name, n, values.shape))
    return values


name_map = {'positions': 'pos',
            'masses'   : 'mass',
            'numbers'  : 'Z' }

viewers = {}

class AtomEyeViewer(object):
    """
    View an atomic configuration or trajectory with AtomEye

    Class to represent an AtomEye viewer window. Each viewer class
    communicates with one AtomEye thread.
 
    There are wrapper methods for most of the `AtomEye 3 commands
    <http://mt.seas.upenn.edu/Archive/Graphics/A3/A3.html#commands>`_.
    The names of these methods match the names of the correspondning
    commands, and the arguments follow the syntax given on the AtomEye
    3 help page.
    
    Additional keyword arguments are passed along to the
    :meth:`show` method.

    Import :class:`AtomEyeView` attributes:

    .. attribute:: atoms
 
       :class:`Atoms` object or sequence being viewed. This will be set
       to ``None`` if this instance was created without an ``obj``
       parameter, which means we're viewing the ``A3`` logo.
 
    .. attribute:: frame
 
       Current frame, in range 1 to `len(self.atoms)`.
 
    .. attribute:: delta
 
       Frame increment rate when :kbd:`Delete` and :kbd:`Insert` are
       preseed. Equivalent to AtomEye ``n->glob_advance`` setting.
 
    .. attribute:: echo
 
       If set to True, echo all AtomEye commands to stdout
 
    .. attribute:: block
 
       If set to True, wait for all AtomEye command to finish
       executing before returning from function calls. Default is
       False.
 
    .. attribute:: verbose
 
       If set to True (default), print frame paramters on each
       :meth:`redraw`, and print information about each atom when it is
       right clicked.

    Parameters
    ----------

    atoms     : :class:`ase.atoms.Atoms` object, or a list of objects.
       Configuration or trajectory to view.
    viewer_id : integer or None
       If None, open a new viewer. Otherwise call the
       :meth:show() method in the existing viewer with this ID.
    copy      : integer or None
       Viewer ID of another viewer from which to copy the viewpoint
       and other default settings.
    frame     : integer
       Initial frame to show (should be in range ``0..len(atoms)-1``)
    delta     : integer
       Increment/decrement rate for frames when [Insert] and [Delete]
       are pressed
    nowindow  : bool
       If True, open AtomEye without a visible window. Useful
       for faster rendering of movies
    echo      : bool
       If True, echo all commands to the screen.
       Useful mainly for debugging.
    block     : bool
       If True, wait for commands to finish executing in AtomEye
       thread before returning (i.e. run asynchronously)
    verbose   : bool
       If True, print information when changing frame and
       when an atom is clicked

    """

    CONFIG_MAX_AUXILIARY = 64
    
    def __init__(self, atoms=None, viewer_id=None, copy=None, frame=0, delta=1,
                 nowindow=False, echo=False, block=False, verbose=False,
                 **showargs):
        self.atoms = atoms
        self._current_atoms = None
        self._previous_atoms = None
        self._frame = frame
        self.delta = delta
        self.echo = echo
        self.block = block
        self.verbose = verbose
        self.is_alive = False

        if viewer_id is None:
            self.start(copy, nowindow)
        else:
            self._viewer_id = viewer_id
            self._window_id = viewer_id[1]
            self.is_alive = True
            viewers[self._viewer_id] = self

        self.show(**showargs)

           
    def start(self, copy=None, nowindow=False):
        """
        Start the AtomEye thread, wait for it to load and apply
        default commands.

        Parameters
        ----------

        copy     : integer
           Viewer ID of another AtomEye window from which to
           copy settings
        nowindow : bool
           If True, create an AtomEye thread without a visible
           window. Useful for rendering movies.
        """
        if self.is_alive: return
        icopy = -1
        if copy is not None:
            if isinstance(copy, AtomEye):
                icopy = copy._window_id
            elif isinstance(copy, int):
                icopy = copy
            else:
                raise TypeError('copy should be either an int or an AtomEye instance')

        # create our own unique version of the _atomeye extension module
        self._atomeye = MultipleExtMod('_atomeye')
        self._atomeye.set_handlers(AtomEyeViewer.on_click,
                                   AtomEyeViewer.on_close,
                                   AtomEyeViewer.on_advance,
                                   AtomEyeViewer.on_new_window,
                                   AtomEyeViewer.on_redraw)

        self.is_alive = False
        self._module_id = self._atomeye.count
        self._window_id = len([ viewer for viewer in viewers if viewer[0] == self._module_id ])
        self._viewer_id = (self._module_id, self._window_id)
        print('Initialising AtomEyeViewer with module_id %d and window id %s' % self._viewer_id)
        viewers[self._viewer_id] = self
        atomeye_window_id = self._atomeye.open_window(self._module_id, icopy, nowindow)
        #assert atomeye_window_id == self._window_id
        # the viewer thread reports back through on_new_window(); if it
        # could not open a window it exits without doing so
        deadline = time.time() + 30.0
        while not self.is_alive:
            if time.time() > deadline:
                del viewers[self._viewer_id]
                raise RuntimeError('AtomEye viewer did not start: could not open a window? '
                                   'Try nowindow=True for offscreen rendering.')
            time.sleep(0.1)
        time.sleep(0.3)
        self.set_state(_initial_state(self.atoms))
        self.wait()

    def _click_hook(self, at, idx):
        pass

    def _enter_hook(self, at):
        pass

    def _exit_hook(self, at):
        pass

    def _close_hook(self):
        pass

    def _redraw_hook(self, at):
        pass

    def _property_hook(self, at, auxprop):
        return auxprop

    @staticmethod
    def on_click(mod, iw, idx):
        if (mod,iw) not in viewers:
            raise RuntimeError('Unexpected module id %d or window id %d' % (mod, iw))
        self = viewers[(mod,iw)]
        at = self.gcat()
        
        if at is None:
            return
        if idx >= len(at):
            idx = idx % len(at)
        if get_fortran_indexing():
            idx = idx + 1 # atomeye uses zero based indices
        self._click_hook(at, idx)

    @staticmethod
    def on_advance(mod, iw, mode):
        if (mod,iw) not in viewers:
            raise RuntimeError('Unexpected window id %d' % iw)
        self = viewers[(mod, iw)]
        if not _is_trajectory(self.atoms): return
        if mode not in ['forward', 'backward', 'first', 'last']:
            raise RuntimeError('Unexpected advance mode "%s"' % mode)
        getattr(self, mode)()

    @staticmethod
    def on_close(mod, iw):
        if (mod, iw) not in viewers:
            raise RuntimeError('Unexpected window id %d' % iw)
        self = viewers[(mod,iw)]
        self.is_alive = False
        del viewers[self._viewer_id]
        self._close_hook()

    @staticmethod
    def on_new_window(mod, iw):
        if (mod,iw) in viewers:
            viewers[(mod,iw)].is_alive = True
        else:
            new_viewer = AtomEyeViewer(viewer_id=(mod,iw))
            
    @staticmethod
    def on_redraw(mod, iw):
        if (mod, iw) not in viewers:
            raise RuntimeError('Unexpected window id %d' % iw)
        self = viewers[(mod,iw)]

        # keep a reference to old atoms around so memory doesn't get free'd prematurely
        self._previous_atoms = self._current_atoms
        if self._previous_atoms is not None:
            self._exit_hook(self._previous_atoms)
        self._current_atoms = None
        
        if self.atoms is None:
            title = '(null)'
            n_atom = 0
            cell = None
            arrays = None
            redraw = 0
        else:
            name = 'Atoms'
            if hasattr(self._current_atoms, 'filename') and self._current_atoms.filename is not None:
                name = self._current_atoms.filename
            if hasattr(self._current_atoms, 'name') and self._current_atoms.name is not None:
                name = self._current_atoms.name
            self._current_atoms = self.gcat(update=True)
            if _is_trajectory(self.atoms):
                fmt = "%%0%dd" % ceil(log10(len(self.atoms)+1))
                title = '%s frame %s length %s' % (name, fmt % self._frame, fmt % len(self.atoms))
            else:
                title = name

            self._enter_hook(self._current_atoms)
            n_atom = len(self._current_atoms)

            # copy, so that padding the cell below does not modify the Atoms
            cell = np.array(self._current_atoms.get_cell(), dtype=float)
            pbc = self._current_atoms.get_pbc()
            pos = self._current_atoms.positions
            
            for i, p in enumerate(pbc):
                if not p:
                    cell[i,i] = max(cell[i,i], max(1.0, 2*(pos[:,i].max()-pos[:,i].min())))

            # per-atom arrays, with ASE names mapped to the ones AtomEye expects
            arrays = {}
            for key,value in self._current_atoms.arrays.items():
                arrays[name_map.get(key,key)] = value

            redraw = 1 # FIXME, we should decide if we really have to redraw here

        if redraw and self.verbose:
            print('-'*len(title))
            print(title)
            print('-'*len(title))
            print('Number of atoms: %d' % n_atom)
            print('Fortran indexing: %r' % get_fortran_indexing())
            print('Unit cell:')
            print(cell)
            self._redraw_hook(self._current_atoms)
            print('\n')
            sys.stdout.flush()
        
        return (redraw, title, n_atom, cell, arrays)

    def gcat(self, update=False):
        """Get current atoms - return Atoms object currently being visualised.

        If update=False (the default), we return what is currently being visualised,
        even if this is not in sync with self.atoms[self.frame]."""

        if not update and self._current_atoms is not None:
            return self._current_atoms
        else:
            if _is_trajectory(self.atoms):
                return self.atoms[self._frame % len(self.atoms)]
            else:
                return self.atoms

    def scat(self, atoms, frame=None):
        """Set current atoms (and optionally also current frame)"""
        if atoms is not None:
            self.atoms = atoms
        if frame is not None and _is_trajectory(self.atoms):
            self._frame = frame % len(self.atoms)
        self.redraw()

    def show(self, atoms=None, property=None, frame=None, arrows=None):
        """
        Update what is shown in this AtomEye viewer window.

        When called with no arguments, :meth:`show` is equivalent to
        :meth:`redraw`.

        Parameters
        ----------

        atoms    : `ase.atoms.Atoms` instance, or a list of instances
        property : name of the ASE :attr:`ase.atoms.arrays` entry used to
                   colour the atoms (e.g. ``"charge"``)
        frame    : Zero-based index of the frame to show
                   (applies only when `atoms` is a list of Atoms objects)
        arrows   : is the name of a vector property to use to draw arrows
                   on the atoms (e.g. ``"force"``)
        """
        
        if not self.is_alive:
            raise RuntimeError('is_alive is False')
        self.scat(atoms, frame)
        if property is not None:
            self.aux_property_coloring(property)
        if arrows is not None:
            self.draw_arrows(arrows)
        self.redraw()
                
    def redraw(self):
        """
        Redraw this AtomEye window, keeping Atoms and settings the same.
        """
        self._atomeye.redraw(self._window_id)

    def run_command(self, command):
        """
        Run a command in this AtomEye thread.

        The command is queued for later execution, unless :attr:`block` is True.

        This functionality is also available by calling an instance
        directly, i.e. the following commands are equivalent::
      
	   viewer.run_command('toggle_coordination_coloring')
           viewer('toggle_coordination_coloring')

        Parameters
        ----------

        command : string
           The command to pass to AtomEye
        """
        if not self.is_alive: 
            raise RuntimeError('is_alive is False')
        if self.echo:
            print(command.strip())
        try:
            self._atomeye.run_command(self._window_id, command)
        except RuntimeError as err:
            if str(err) == 'atomeyelib_queueevent: too many atomeyelib events.':
                self.wait()
                self._atomeye.run_command(self._window_id, command)
            else:
                raise
        if self.block:
            self.wait()

    def run_script(self, script):
        """
        Run commands from the file script, in a blocking fashion.
        """
        if type(script) == type(''):
            script = open(script)
            
        for line in script:
            self.run_command(line)
            self.wait()

    def __call__(self, command):
        self.run_command(command)

    def close(self):
        """
        Close this viewer window.
        """
        self.run_command('close')

    def setp(self, key, value):
        """
        Run the AtomEye command "set key value".
        """
        self.run_command("set %s %s" % (str(key), str(value)))

    def save(self, filename):
        """
        Save AtomEye viewer settings to a file.
        """
        self.run_command("save %s" % str(filename))

    def update(self, state):
        """
        Update settings from the dictionary `state`.

        Runs the AtomEye command ``set key value`` for each pair. Valid settings
        are listed on the `AtomEye 3 settings help page
        <http://mt.seas.upenn.edu/Archive/Graphics/A3/A3.html#redraw>`_
        """
        for k, v in state.items():
            self.setp(k, v)

    def set_state(self, state):
        for key, value in state.items():
            if key == 'variables':
                self.update(value)
            elif key == 'commands':
                for command in value:
                    self.run_command(command)
            elif key == 'cutoff_lengths':
                for (sym1, sym2, cutoff) in value:
                    self.rcut_patch(sym1, sym2, float(cutoff), absolute=True)
            else:
                setattr(self, key, value)
            self.wait()
        self.redraw()
                
    def get_state(self):
        fd, name = tempfile.mkstemp()
        os.close(fd)
        self.save(name)
        self.wait()
        time.sleep(0.2)
        fh = open(name, 'r')
        lines = fh.readlines()
        variables = {}
        commands = []
        for line in lines:
            line = line.strip()
            if line.startswith('set'):
                dummy, key, value = line.split(None,2)
                variables[key] = value
            else:
                commands.append(line)
        fh.close()
        os.unlink(name)
        state = {}
        state['variables'] = variables
        state['commands'] = commands

        odict = self.__dict__.copy()
        for key in odict.keys():
            if key.startswith('_'):
                del odict[key]
        del odict['atoms']
        state.update(odict)

        return state

    def __getstate__(self):
        return self.get_state()

    def __setstate__(self, state):
        self.set_state(state)

    def load_script(self, filename):
        """
        Load AtomEye viewer settings from a file using the AtomEye ``load_script`` command

        :meth:`run_script` is more robust as the script is run line by
        line in a blocking sense.
        """
        self.run_command("load_script %s" % str(filename))

    def key(self, key):
        """
        Simulate pressing `key` on the keyboard.

        The syntax for keystrokes is described on the `AtomEye 3
        commands help page
        <http://mt.seas.upenn.edu/Archive/Graphics/A3/A3.html#commands>`_
        """
        self.run_command("key %s" % key)

    def toggle_coordination_coloring(self):
        """
        Turn on or off colouring by coordination number (key "k")
        """
        self.run_command("toggle_coordination_coloring")

    def translate(self, axis, delta):
        """
        Translate system along `axis` by an amount `delta` (key "Ctrl+left/right/up/down")
        """
        self.run_command("translate %d %f " % (axis, delta))

    def shift_xtal(self, axis, delta):
        """
        Shift crystal within periodic boundaries along `axis` by `delta` (key "Shift+left/right/up/down").
        """
        self.run_command("shift_xtal %d %f" % (axis, delta))

    def rotate(self, axis, theta):
        """
        Rotate around `axis` by angle `theta`.
        """
        self.run_command("rotate %d %f" % (axis, theta))

    def advance(self, delta):
        """
        Move the camera forward by `delta`.
        """
        self.run_command("advance %f" % delta)

    def shift_cutting_plane(self, delta):
        """
        Shift the current cutting plane by an amount `delta`.
        """
        self.run_command("shift_cutting_plane %f" % delta)

    def change_bgcolor(self, color):
        """
        Change the viewer background colour to `color`, which should be a RGB tuple with three floats in range 0..1.
        """
        r, g, b = color
        self.run_command("change_bgcolor %f %f %f" % (r, g, b))

    def change_atom_r_ratio(self, delta):
        """
        Change the size of the balls used to draw the atoms by `delta`.
        """
        self.run_command("change_atom_r_ratio %f" % delta)

    def change_bond_radius(self, delta):
        """
        Change the radius of the cylinders used the draw bonds by `delta`.
        """
        self.run_command("change_bond_radius %f" % delta)

    def change_view_angle_amplification(self, delta):
        self.run_command("change_view_angle_amplification %f" % delta)

    def toggle_parallel_projection(self):
        """
        Toggle between parallel and perspective projections.
        """
        self.run_command("toggle_parallel_projection")

    def toggle_bond_mode(self):
        """
        Turn on or off bonds.
        """
        self.run_command("toggle_bond_mode" )

    def toggle_small_cell_mode(self):
        """
        Toggle between two different behaviours for when cell is smaller than r_cut/2:
         1. clip cell - some neigbours may be lost (default)
         2. replicate cell along narrow directions
        """
        self.run_command("toggle_small_cell_mode")
        self.redraw()

    def normal_coloring(self):
        """
        Return to normal colouring of the atoms (key "o").
        """
        self.run_command("normal_coloring")

    def aux_property_coloring(self, auxprop):
        """
        Colour the atoms by the auxiliary property with name or index `auxprop`.
        """
        auxprop = self._property_hook(self.gcat(), auxprop)
        auxprop = self._ensure_property(auxprop)
        self.run_command("aux_property_coloring %s" % str(auxprop))

    def central_symmetry_coloring(self):
        """
        Colour atoms by centro-symmetry parameter.
        """
        self.run_command("central_symmetry_coloring")

    def change_aux_property_threshold(self, lower, upper):
        """
        Change the lower and upper aux property thresholds.
        """
        self.run_command("change_aux_property_threshold lower %f" % lower)
        self.run_command("change_aux_property_threshold upper %f" % upper)

    def reset_aux_property_thresholds(self):
        """
        Reset aux property thresholds to automatic values.
        """
        self.run_command("reset_aux_property_thresholds")

    def toggle_aux_property_thresholds_saturation(self):
        """
        Toggle between saturated colouring and invisibility for values outside aux prop thresholds.
        """
        self.run_command("toggle_aux_property_thresholds_saturation")

    def toggle_aux_property_thresholds_rigid(self):
        """
        Toggle between floating and rigid aux property thresholds when moving between frames
        """
        self.run_command("toggle_aux_property_thresholds_rigid")

    def rcut_patch(self, sym1, sym2, value, absolute=False):
        """
        Change the cutoff distance for `sym1`--`sym2` bonds by `delta`.

        e.g. to increase cutoff for Si-Si bonds by 0.5 A use::

             viewer.rcut_patch('Si', 'Si', 0.5)

        With `absolute` set to True, `value` is used to set the
        absolute cutoff distance for `sym1`--`sym2` bonds, e.g.::

             viewer.rcut_patch('Si', 'Si', 2.50, True)
        """
        self.run_command("rcut_patch start %s %s" % (sym1,sym2))
        cmd = "rcut_patch %s" % value
        if absolute:
            cmd += " absolute"
        self.run_command(cmd)
        self.run_command("rcut_patch finish")

    def select_gear(self, gear):
        self.run_command("select_gear %d" % gear)

    def cutting_plane(self, n, d, s):
        """
        Create a new cutting plane with index `n`, normal `d`, and fractional displacement `s`.
        """
        da, db, dc = d
        sa, sb, sc = s
        self.run_command("cutting_plane %d %f %f %f %f %f %f" % \
                                 (n, da, db, dc, sa, sb, sc))

    def shift_cutting_plane_to_anchor(self, n):
        self.run_command("shift_cutting_plane_to_anchor %d" % n)

    def delete_cutting_plane(self, n):
        self.run_command("delete_cutting_plane %d" % n)

    def flip_cutting_plane(self, n):
        self.run_command("flip_cutting_plane %d" % n)

    def capture(self, filename, resolution=None):
        """
        Render the current view to image `filename`

        Format is determined from file extension: .png, .jpeg, or .eps.
        """
        if resolution is None: resolution = ""
        format = filename[filename.rindex('.')+1:]
        self.wait()
        self.run_command("capture %s %s %s" % (format, filename, resolution))

    def change_wireframe_mode(self, ):
        self.run_command("change_wireframe_mode")

    def change_cutting_plane_wireframe_mode(self):
        self.run_command("change_cutting_plane_wireframe_mode")

    def get_frame(self):
        return self._frame

    def set_frame(self, frame):
        self._frame = frame % len(self.atoms)
        self.redraw()

    frame = property(get_frame, set_frame, doc="Get or set the current frame")

    def first(self):
        """
        Show the first frame (frame 0).
        """

        self.frame = 0

    def last(self):
        """
        Show the last frame, i.e. len(self.atoms)-1
        """

        self.frame = len(self.atoms)-1

    def forward(self, delta=None):
        """
        Move forward by `delta` frames (default value is self.delta).
        """

        delta = delta or self.delta
        self.frame = ((self.frame + delta) % len(self.atoms))

    def backward(self, delta=None):
        """
        Move backward by `delta` frames (default values is self.delta).
        """
        delta = delta or self.delta
        self.frame = (self.frame - delta) % len(self.atoms)


    def load_atom_color(self, filename):
        """
        Load atom colours from a .clr file.
        """
        self.run_command("load_atom_color %s" % filename)

    def load_aux(self, filename):
        """
        Load aux property values from a .aux file.
        """
        self.run_command("load_aux %s" % filename)

    def look_at_the_anchor(self):
        self.run_command("look_at_the_anchor")

    def observer_goto(self):
        self.run_command("observer_goto")

    def xtal_origin_goto(self, s):
        r"""
        Move the crystal origin to fractional coordinates `s`

        For example, use ``s=[0.5, 0.5, 0.5]`` to shift by half the cell along
        the :math:`\mathbf{a}`, :math:`\mathbf{b}` and :math:`\mathbf{c}`
        lattice vectors.
        """
        sa, sb, sc = s
        self.run_command("xtal_origin_goto %f %f %f" % (sa, sb, sc))

    def find_atom(self, i):
        """
        Set the anchor to the atom with index `i`.
        """
        if get_fortran_indexing(): i = i-1
        self.run_command("find_atom %d" % i)

    def resize(self, width, height):
        """
        Resize the current window to `width` x `height` pixels.
        """
        
        self.run_command("resize %d %d" % (width, height))

    def change_aux_colormap(self, n):
        """
        Select the `n`-th auxiliary property colourmap. 
        """
        self.run_command("change_aux_colormap %d" % n)

    def draw_arrows(self, property, scale_factor=0.0, head_height=0.1,
                    head_width=0.05, up=(0.0,1.0,0.0)):
        """
        Draw arrows on each atom, based on a vector property

        Parameters
        ----------

        property : string
           Name of the array to use for arrow vectors.
           Use ``None`` to turn off previous arrows.
        scale_factor : float
           Override length of arrows. 1 unit = 1 Angstrom; default
           value of 0.0 means autoscale.
        head_height : float
           Specify height of arrow heads in Angstrom. 
        head_width : float
        up : 3-vector (tuple, list or array)
           Specify the plane in which the arrow heads are
           drawn. Arrows are drawn in the plane which is common
           to their direction and this vector.
           Default is ``[0.,1.,0.]``.
        """
        
        if property is None:
            self.run_command('draw_arrows off')
        else:
            property = self._property_hook(self.gcat(), property)
            property = self._ensure_property(property)
            up1, up2, up3 = up
            self.run_command('draw_arrows %s %f %f %f %f %f %f' %
                             (str(property), scale_factor, head_height, head_width, up1, up2, up3))

    def _ensure_property(self, auxprop):
        """Have the viewer hold what auxprop names, without loading the atoms again.

        A name of an array of the Atoms on show sends that array (its
        values now); another name or a number is left to the viewer,
        which may have it already (a column such as "force1", a property
        set with :meth:`set_property`). Per-atom values are sent as the
        property "_aux", and other atom indices highlight those atoms.
        Returns what to ask the viewer for.
        """
        if isinstance(auxprop, (int, np.integer)):
            return auxprop
        if isinstance(auxprop, str):
            arrays = getattr(self.gcat(), 'arrays', {})
            key = {v: k for k, v in name_map.items()}.get(auxprop, auxprop)
            if key in arrays and key != 'positions':
                self.set_property(auxprop, arrays[key])
            return auxprop
        values = np.asarray(auxprop)
        n = len(self.gcat())
        if values.shape != (n,) or values.dtype == object:
            # atom indices: those atoms 1, the others 0
            index = np.atleast_1d(values).astype(int)
            if get_fortran_indexing():
                index = index - 1
            values = np.zeros(n)
            values[index] = 1.0
        self.set_property('_aux', values)
        return '_aux'

    def set_property(self, name, values):
        """Show per-atom `values` as the auxiliary property `name`.

        Nothing else is sent and the configuration is not loaded again,
        so this is the way to show something worked out in Python for
        atoms already on show (``v.set_property('c_pe', pe)`` then
        ``v.aux_property_coloring('c_pe')``). An array of one value per
        atom is `name`; one of k columns is `name0` ... `name(k-1)`, as
        arrays of the Atoms are. A property of that name is replaced,
        and if it is the one coloured by, or drawn as arrows, the
        picture follows. The viewer keeps a copy: `values` can be
        changed or dropped afterwards. The Atoms are not changed, so a
        later :meth:`show` or change of frame loads what they have.
        """
        if not name or any(c.isspace() for c in name):
            raise ValueError('a property name must be a word: %r' % (name,))
        if len(name) > 60:
            raise ValueError('a property name has at most 60 characters: %r' % (name,))
        values = _per_atom(values, len(self.gcat()), 'set_property')
        cols = 1 if values.ndim == 1 else values.shape[1]
        self._send_values('set_aux %s %%s %d %d' % (name, values.shape[0], cols), values)

    def set_positions(self, positions, cell=None):
        """Move the atoms on show to `positions` (n by 3, Angstrom).

        The cell becomes `cell` (3 by 3, a row an edge) if it is given.
        Species, properties and the view stay; the neighbour list,
        bonds and coordination are worked out again. As with
        :meth:`set_property` the Atoms are not changed.
        """
        positions = _per_atom(positions, len(self.gcat()), 'set_positions')
        if positions.ndim != 2 or positions.shape[1] != 3:
            raise ValueError('set_positions: expected shape (%d, 3), got %s'
                             % (positions.shape[0], positions.shape))
        command = 'set_positions %%s %d' % positions.shape[0]
        if cell is not None:
            cell = np.asarray(cell, dtype=float).reshape(3, 3)
            command += ' ' + ' '.join(repr(float(x)) for x in cell.ravel())
        self._send_values(command, positions)

    def _send_values(self, command, values):
        """Run command with %s the address of values, which is kept until it has run."""
        self.run_command(command % ('mem:%x' % values.ctypes.data))
        self.wait()

    def wait(self):
        """Sleep until this AtomEye viewer has finished processing all queued events."""
        if not self.is_alive: 
            raise RuntimeError('is_alive is False')
        self._atomeye.wait(self._window_id)


    def get_visible(self):
        """Return list of indices of atoms currently visible in this viewer."""
        indices = self._atomeye.get_visible()
        at = self.gcat()
        if np.any(np.asarray(indices) >= len(at)):
            # atoms duplicated due to narrow cell (n->small_cell_err_handler == 1)
            indices = list(set([idx % len(at) for idx in indices ]))
        if get_fortran_indexing():
            indices = [idx+1 for idx in indices]
        return indices


    def get_size_pixels(self, state=None):
        """
        Return (width, height) in pixels of this viewer
        """
        if state is None:
            state = self.get_state()
        for command in state['commands']:
            if command.startswith('resize'):
                break
        else:
            raise ValueError('cannot find "resize" entry in state["commands"]')
        resize, width, height = command.split()
        width = int(width)
        height = int(height)
        return (width, height)


    def get_size_angstrom(self, state=None):
        """
        Return (width, height) in Angstrom of currently projected view

        Assumes object lies in plane z=0
        """
        if state is None:
            state = self.get_state()
        W, H = self.get_size_pixels(state)

        # camera position
        cx, cy, cz = np.array([float(f) for f in state['variables']['AX_3D->x'].split()])

        # conversion factor from view angle to pixels
        k = float(state['variables']['AX_3D->k'])

        w = abs(W*cz/k)
        h = abs(H*cz/k)
        
        return (w, h)
     

    def display(self):
        """
        Display snapshot from AtomEye session in IPython notebook
        """
        fd,fname = tempfile.mkstemp(suffix='.png')
        os.close(fd)
        self.capture(fname)
        self.wait()
        from IPython.display import Image, display
        display(Image(filename=fname))
        os.unlink(fname)
        


# ----------------------------------------------------------------------
# Viewer running as a separate process
# ----------------------------------------------------------------------

def find_binary():
    """Return the path of the standalone AtomEye viewer, ``A``.

    Looked for, in order: the ``ATOMEYE_BINARY`` environment variable,
    the copy installed inside this package, the scripts directory of this
    Python environment, and the ``PATH``.
    """
    import shutil as _shutil
    import sysconfig
    candidates = []
    if os.environ.get('ATOMEYE_BINARY'):
        candidates.append(os.environ['ATOMEYE_BINARY'])
    here = os.path.dirname(os.path.abspath(__file__))
    dirs = [os.path.join(here, 'bin'), sysconfig.get_path('scripts'),
            os.path.dirname(sys.executable)]
    for directory in dirs:
        if directory:
            for name in ('A', 'A.exe'):
                candidates.append(os.path.join(directory, name))
    for path in candidates:
        if os.path.isfile(path) and os.access(path, os.X_OK):
            return path
    path = _shutil.which('A')
    if path:
        return path
    raise FileNotFoundError('AtomEye viewer binary "A" not found; set the ATOMEYE_BINARY '
                            'environment variable to its path')


def _serve(arguments):
    """``atomeye --serve [directory]``: tools/atomeye-serve, a copy of
    which is in the package (in the source tree, the tool itself)."""
    import runpy
    here = os.path.dirname(os.path.abspath(__file__))
    for path in (os.path.join(here, '_serve.py'),
                 os.path.join(here, '..', '..', 'tools', 'atomeye-serve')):
        if os.path.exists(path):
            sys.argv = ['atomeye --serve'] + list(arguments)
            runpy.run_path(path, run_name='__main__')
            return
    raise FileNotFoundError('atomeye-serve is not in this installation')


def _own_python(env):
    """Have the viewer convert "ase:file" with this Python if it has ASE.

    The viewer runs ``python3`` from the PATH otherwise, which is not the
    one ASE was installed into with ``uv tool install "atomeye[ase]"`` or
    ``pipx install``: that one is not on the PATH. A Python named already
    is left, and so is the PATH's when this one has no ASE.
    """
    import importlib.util
    if not env.get('ATOMEYE_PYTHON') and importlib.util.find_spec('ase'):
        env['ATOMEYE_PYTHON'] = sys.executable


def main():
    """Run the standalone viewer: the ``atomeye`` command installed with pip.

    All arguments are passed on, e.g. ``atomeye traj.xyz:last``;
    ``atomeye --serve [directory]`` serves the files there to a browser
    somewhere else instead (see tools/atomeye-serve).
    ``atomeye --tty file`` shows the view in the terminal itself (see
    atomeye.terminal).
    """
    if sys.argv[1:2] == ['--serve']:
        return _serve(sys.argv[2:])
    if sys.argv[1:2] and sys.argv[1].split('=')[0] == '--tty':
        from . import terminal
        sys.exit(terminal.main(sys.argv[1:]))
    binary = find_binary()
    _own_python(os.environ)
    if os.name == 'nt':
        # Windows has no exec: os.execv would start the viewer and return
        # to the prompt at once, leaving both reading the same terminal
        import subprocess
        sys.exit(subprocess.call([binary] + sys.argv[1:]))
    os.execv(binary, [binary] + sys.argv[1:])


def _extxyz_frame(atoms):
    """Return one Extended XYZ frame for `atoms` as a string.

    Written here rather than with ase.io so that the cell is padded in
    non-periodic directions, exactly as the in-process viewer does, and so
    that only arrays the viewer can show are included.
    """
    n = len(atoms)
    cell = np.array(atoms.get_cell(), dtype=float)
    pbc = np.asarray(atoms.get_pbc(), dtype=bool)
    pos = np.asarray(atoms.positions, dtype=float)
    for i, p in enumerate(pbc):
        if not p and n > 0:
            cell[i, i] = max(cell[i, i], max(1.0, 2*(pos[:, i].max() - pos[:, i].min())))

    props = ['species:S:1', 'pos:R:3']
    columns = [pos]
    formats = ['%.10g']*3
    for key, value in atoms.arrays.items():
        if key == 'positions':
            continue
        name = name_map.get(key, key)
        value = np.asarray(value)
        if value.ndim == 1:
            value = value.reshape(n, 1)
        if value.ndim != 2 or value.shape[0] != n or value.shape[1] == 0:
            continue
        if any(c in name for c in ':= "\t\n') or not name:
            continue
        kind = value.dtype.kind
        if kind == 'f':
            code, fmt = 'R', '%.10g'
        elif kind in 'iu':
            code, fmt = 'I', '%d'
        elif kind == 'b':
            code, fmt = 'I', '%d'
            value = value.astype(int)
        else:
            continue
        props.append('%s:%s:%d' % (name, code, value.shape[1]))
        columns.append(value)
        formats.extend([fmt]*value.shape[1])

    from io import StringIO
    body = StringIO()
    if n > 0:
        np.savetxt(body, np.column_stack(columns), fmt=' '.join(formats))
    rows = body.getvalue().splitlines()
    symbols = atoms.get_chemical_symbols()
    lattice = ' '.join('%.10g' % x for x in cell.ravel())
    header = 'Lattice="%s" Properties=%s pbc="%s"' % (
        lattice, ':'.join(props), ' '.join('T' if p else 'F' for p in pbc))
    lines = [str(n), header]
    lines.extend('%s %s' % (sym, row) for sym, row in zip(symbols, rows))
    return '\n'.join(lines) + '\n'


def _padded_cell(atoms):
    """The cell, made large enough for the atoms in directions without PBC."""
    cell = np.array(atoms.get_cell(), dtype=float)
    pos = atoms.positions
    for i, p in enumerate(np.asarray(atoms.get_pbc(), dtype=bool)):
        if not p and len(atoms) > 0:
            cell[i, i] = max(cell[i, i], max(1.0, 2*(pos[:, i].max() - pos[:, i].min())))
    return cell


def _shared(atoms):
    """`atoms` in a new block of shared memory, as the viewer reads "shm:NAME".

    The layout is that of Atoms/Shared.c: lines of text that say what is
    where, then each array, row by row, at an offset that is a multiple
    of 8. Each array is copied once, straight into the block. The caller
    closes and unlinks the block once the viewer has read it.
    """
    from multiprocessing import shared_memory
    n = len(atoms)
    columns = [('pos', 'R', np.asarray(atoms.positions)),
               ('Z', 'I', np.asarray(atoms.numbers))]
    for key, value in atoms.arrays.items():
        if key in ('positions', 'numbers'):
            continue
        name = name_map.get(key, key)
        value = np.asarray(value)
        if (not name or len(name) > 60 or any(c.isspace() for c in name)
                or value.ndim not in (1, 2) or value.shape[0] != n
                or (value.ndim == 2 and value.shape[1] == 0)):
            continue
        if value.dtype.kind == 'f':
            columns.append((name, 'R', value))
        elif value.dtype.kind in 'iub':
            columns.append((name, 'I', value))
    lattice = ' '.join(repr(float(x)) for x in _padded_cell(atoms).ravel())
    lines = ['AtomEye arrays 1', 'atoms %d' % n, 'lattice ' + lattice]
    # (offsets of a fixed width, so that the header's length is known first)
    lines += ['property %s %s %d %020d' % (name, kind, 1 if v.ndim == 1 else v.shape[1], 0)
              for name, kind, v in columns]
    lines.append('end')
    at = (len(('\n'.join(lines) + '\n').encode()) + 7) // 8 * 8
    placed = []
    for name, kind, v in columns:
        cols = 1 if v.ndim == 1 else v.shape[1]
        placed.append((name, kind, cols, v, at))
        at += (n * cols * (8 if kind == 'R' else 4) + 7) // 8 * 8
    lines[3:3 + len(columns)] = ['property %s %s %d %020d' % (name, kind, cols, offset)
                                 for name, kind, cols, v, offset in placed]
    header = ('\n'.join(lines) + '\n').encode()
    shm = shared_memory.SharedMemory(create=True, size=max(at, len(header)))
    try:
        shm.buf[:len(header)] = header
        for name, kind, cols, v, offset in placed:
            view = np.ndarray((n, cols), dtype=np.float64 if kind == 'R' else np.int32,
                              buffer=shm.buf, offset=offset)
            view[...] = v.reshape(n, cols)
            del view
    except BaseException:
        shm.close()
        shm.unlink()
        raise
    return shm


def _release(shm):
    shm.close()
    shm.unlink()


class AtomEyeProcess(AtomEyeViewer):
    """AtomEye viewer running as a separate process.

    The standalone viewer is started as a child process and driven through
    a pipe: a configuration is passed in a block of shared memory, the
    numbers as they are (a list of Atoms as a temporary Extended XYZ
    file), and commands are sent to the viewer's standard input. Compared with
    the in-process :class:`AtomEyeViewer` this

    * works on every platform and window system, including native windows
      on macOS, since the viewer owns its own main thread;
    * allows any number of viewers, and a viewer that fails cannot take
      the Python process with it;
    * loads a list of Atoms as one multi-frame file, so the viewer's own
      keys for stepping through frames work.

    The command methods (:meth:`capture`, :meth:`resize`,
    :meth:`aux_property_coloring`, :meth:`draw_arrows`, ...) are the same.
    Commands are synchronous: each one returns when the viewer has carried
    it out, and :meth:`run_command` returns what the viewer printed.
    Not available: the click hooks and :meth:`get_visible`.

    Parameters
    ----------
    atoms    : :class:`ase.atoms.Atoms` object, or a list of them
    frame    : initial frame to show, when `atoms` is a list
    delta    : frame increment used by :meth:`forward` and :meth:`backward`
    nowindow : if True, render offscreen without opening a window
    echo     : if True, print each command as it is sent
    binary   : path of the viewer; by default found with :func:`find_binary`
    timeout  : seconds to wait for the viewer to answer a command
    verbose  : if True, let the viewer's diagnostics through to stderr
    """

    def __init__(self, atoms, frame=0, delta=1, nowindow=False, echo=False,
                 binary=None, timeout=60.0, verbose=False, **showargs):
        if atoms is None:
            raise ValueError('AtomEyeProcess needs atoms to show')
        self.atoms = atoms
        self._current_atoms = None
        self._previous_atoms = None
        self._frame = frame
        self.delta = delta
        self.echo = echo
        self.block = True
        self.verbose = verbose
        self.timeout = timeout
        self.nowindow = nowindow
        self.binary = binary or find_binary()
        self._proc = None
        self._lines = None
        self._tmpdir = None
        self._file = None
        self._serial = 0
        self.detached = False
        self.output = []      # what the viewer printed for the last command
        self.start()
        if showargs:
            self.show(**showargs)

    # -- process management

    @property
    def is_alive(self):
        return self._proc is not None and self._proc.poll() is None

    def _frames(self):
        return list(self.atoms) if _is_trajectory(self.atoms) else [self.atoms]

    def _write(self):
        """Write self.atoms to a new temporary file and return its path."""
        frames = self._frames()
        if not frames:
            raise ValueError('no atoms to show')
        self._frame %= len(frames)
        self._serial += 1
        # a new name each time: the viewer indexes frames per file
        # (forward slashes and plain newlines on Windows too: the viewer
        # looks for the directory of this file, and reads it as it is)
        path = os.path.join(self._tmpdir, 'atoms-%d.xyz' % self._serial)
        path = path.replace(os.sep, '/')
        with open(path, 'w', newline='\n') as f:
            for frame in frames:
                f.write(_extxyz_frame(frame))
        old, self._file = self._file, path
        if old and os.path.exists(old):
            os.unlink(old)
        return path

    def start(self):
        """Start the viewer process and wait until it is ready."""
        import queue
        import subprocess
        import threading
        if self.is_alive:
            return
        self._tmpdir = tempfile.mkdtemp(prefix='atomeye-')
        argv = [self.binary]
        if self.nowindow:
            argv.append('-nowindow')
        shm = None
        if _is_trajectory(self.atoms):
            path = self._write()
            argv.append('%s:%d' % (path, self._frame))
        else:
            # one configuration: through shared memory, not a file
            shm = _shared(self.atoms)
            argv.append('shm:' + shm.name)
        # ("ase:file" is converted by a Python the viewer runs: this one,
        # which has ASE)
        env = dict(os.environ)
        env.setdefault('ATOMEYE_PYTHON', sys.executable)
        self._proc = subprocess.Popen(
            argv, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
            stderr=None if self.verbose else subprocess.DEVNULL,
            text=True, bufsize=1, cwd=os.getcwd(), env=env)

        # Drain the viewer's output in a thread, so that it can never
        # block on a full pipe while Python is busy with something else.
        self._lines = queue.Queue()

        def reader(stream, lines):
            for line in stream:
                lines.put(line.rstrip('\n'))
            lines.put(None)   # end of output: the viewer has gone

        threading.Thread(target=reader, args=(self._proc.stdout, self._lines),
                         daemon=True).start()
        atexit.register(self._atexit)
        try:
            self._read_reply()   # the viewer says "ok" once it is ready
        except RuntimeError as err:
            self._cleanup()
            raise RuntimeError('AtomEye viewer did not start: %s' % err) from None
        finally:
            if shm is not None:
                _release(shm)
        self.set_state(_initial_state(self.atoms))

    def _read_reply(self):
        """Collect output up to the "ok" or "error" that ends a reply."""
        import queue
        out = []
        deadline = time.time() + self.timeout
        while True:
            try:
                line = self._lines.get(timeout=max(0.0, deadline - time.time()))
            except queue.Empty:
                raise RuntimeError('no answer from the viewer after %g s' % self.timeout) from None
            if line is None:
                self.output = out
                raise RuntimeError('the viewer exited\n' + '\n'.join(out[-10:]))
            if line == 'ok':
                self.output = out
                return '\n'.join(out)
            if line == 'error':
                self.output = out
                raise RuntimeError('AtomEye: ' + ('\n'.join(out[-3:]) or 'command failed'))
            out.append(line)

    def run_command(self, command):
        """Run a command in the viewer and return what it printed.

        Raises RuntimeError if the viewer reports an error.
        """
        command = command.strip()
        if not command:
            return ''
        if not self.is_alive:
            raise RuntimeError('is_alive is False')
        if self.echo:
            print(command)
        # discard anything printed since the last command (e.g. on clicks)
        while not self._lines.empty():
            if self._lines.get_nowait() is None:
                raise RuntimeError('the viewer exited')
        try:
            self._proc.stdin.write(command + '\n')
            self._proc.stdin.flush()
        except (BrokenPipeError, OSError):
            raise RuntimeError('the viewer exited') from None
        return self._read_reply()

    def wait(self):
        """Commands are synchronous, so there is never anything to wait for."""
        if not self.is_alive:
            raise RuntimeError('is_alive is False')

    def wait_closed(self, timeout=None):
        """Block until the viewer window is closed; return its exit status."""
        status = self._proc.wait(timeout=timeout)
        self._cleanup()
        return status

    def close(self):
        """Close the viewer and remove its temporary files."""
        if self.is_alive:
            try:
                self._proc.stdin.write('quit\n')
                self._proc.stdin.flush()
                self._proc.wait(timeout=5)
            except Exception:
                self._proc.kill()
                self._proc.wait()
        self._cleanup()

    def detach(self):
        """Let the viewer window stay open after this Python process exits.

        The viewer then removes its temporary files itself when its window
        is closed. It can still be driven from Python until then.
        """
        self.run_command('detach cleanup')
        self.detached = True

    def _cleanup(self):
        if self._proc is not None and self._proc.poll() is None:
            self._proc.kill()
            self._proc.wait()
        if self._tmpdir and os.path.isdir(self._tmpdir):
            shutil.rmtree(self._tmpdir, ignore_errors=True)
        self._tmpdir = None

    def _atexit(self):
        # A detached viewer (see view_atomeye) outlives the Python process,
        # and still needs its file to reload or step through frames.
        if self.detached and self.is_alive:
            return
        self._cleanup()

    # -- what is shown

    def show(self, atoms=None, property=None, frame=None, arrows=None):
        """Update what is shown; see :meth:`AtomEyeViewer.show`."""
        if atoms is not None:
            self.atoms = atoms
        if frame is not None:
            self._frame = frame
        self.redraw()
        if property is not None:
            self.aux_property_coloring(property)
        if arrows is not None:
            self.draw_arrows(arrows)

    def redraw(self):
        """Send the current state of self.atoms to the viewer and redraw."""
        if not self.is_alive:
            raise RuntimeError('is_alive is False')
        self._current_atoms = self.gcat(update=True)
        if _is_trajectory(self.atoms):
            # a file, whose frames the viewer steps through itself
            path = self._write()
            self.run_command('load_config %s:%d' % (path, self._frame))
            return
        shm = _shared(self.atoms)
        try:
            self.run_command('load_config shm:' + shm.name)
        finally:
            _release(shm)

    def set_frame(self, frame):
        """Show frame `frame` of a list of Atoms."""
        nframes = len(self._frames())
        self._frame = frame % nframes
        self._current_atoms = self.gcat(update=True)
        self.run_command('load_config %s:%d' % (self._file, self._frame))

    frame = property(AtomEyeViewer.get_frame, set_frame,
                     doc="Get or set the current frame")

    def get_visible(self):
        raise NotImplementedError('get_visible() is not available with AtomEyeProcess')

    def _send_values(self, command, values):
        """Run command with %s a block of shared memory holding values."""
        from multiprocessing import shared_memory
        shm = shared_memory.SharedMemory(create=True, size=max(values.nbytes, 1))
        try:
            view = np.ndarray(values.shape, dtype=np.float64, buffer=shm.buf)
            view[...] = values
            del view
            return self.run_command(command % ('shm:' + shm.name))
        finally:
            shm.close()
            shm.unlink()


# ----------------------------------------------------------------------
# ASE viewer plugin
#
#   from ase.visualize import view
#   view(atoms, viewer='atomeye')
#
# ASE finds VIEWER_ENTRYPOINT through the "ase.visualize" entry point
# declared in pyproject.toml, and calls view_atomeye().
# ----------------------------------------------------------------------

class _ViewerHandle:
    """What view_atomeye() returns: ASE calls wait() for view(block=True)."""

    def __init__(self, viewer):
        self.viewer = viewer

    def wait(self):
        return self.viewer.wait_closed()

    def __getattr__(self, name):
        return getattr(self.viewer, name)


def view_atomeye(atoms, data=None, repeat=None, **kwargs):
    """Show `atoms` (an Atoms object or a list of them) in AtomEye.

    This is the function behind ``ase.visualize.view(atoms, viewer='atomeye')``.
    The viewer runs as a separate process, and its window stays open after
    Python exits. Keyword arguments are passed on to :class:`AtomEyeProcess`, so
    e.g. ``property='force0'`` colours the atoms by an array. `data` (a
    volumetric dataset) is not supported and is ignored.

    Returns a handle whose ``wait()`` blocks until the window is closed;
    its ``viewer`` attribute is the :class:`AtomEyeProcess`.
    """
    if repeat is not None:
        if _is_trajectory(atoms):
            atoms = [a.repeat(repeat) for a in atoms]
        else:
            atoms = atoms.repeat(repeat)
    viewer = AtomEyeProcess(atoms, **kwargs)
    if not viewer.nowindow:
        # keep the window open after Python exits; the viewer then removes
        # its temporary files itself when it is closed
        viewer.detach()
    return _ViewerHandle(viewer)


try:
    from ase.utils.plugins import ExternalViewer
except ImportError:      # ASE not installed, or too old to have viewer plugins
    pass
else:
    VIEWER_ENTRYPOINT = ExternalViewer(
        desc='View atoms using AtomEye',
        module='atomeye',
    )


_viewer = None

def gcv():
    return _viewer

def scv(viewer):
    _viewer = viewer

def view(atoms, **kwargs):
    """
    Convenience wrapper to create/reuse a default `AtomEyeViewer`
    """
    global _viewer
    if _viewer is None:
        _viewer = AtomEyeViewer(atoms, **kwargs)
    else:
        _viewer.show(atoms, **kwargs)
    return _viewer

def redraw():
    """
    Redraw current AtomEye window, keeping Atoms and settings the same.
    """
    gcv().redraw()

def run_command(command):
    """
    Run a command in current AtomEye thread.

    The command is queued for later execution, unless :attr:`block` is True.

    Parameters
    ----------

    command : string
       The command to pass to AtomEye
    """
    gcv().run_command(command)

def run_script(script):
    """
    Run commands from the file script, in a blocking fashion.
    """
    gcv().run_script(script)

def close():
    """
    Close the current viewer window.
    """
    gcv().close()

def setp(self, key, value):
    """
    Run the AtomEye command "set key value"
    """
    gcv().setp(key, value)

def save_script(filename):
    """
    Save AtomEye viewer settings to a file.
    """
    gcv().save(filename)

def toggle_coordination_coloring():
    """
    Turn on or off colouring by coordination number (key "k")
    """
    gcv().toggle_coordination_coloring()

def translate(axis, delta):
    """
    Translate system along `axis` by an amount `delta` (key "Ctrl+left/right/up/down")
    """
    gcv().translate(axis, delta)

def shift_xtal(axis, delta):
    """
    Shift crystal within periodic boundaries along `axis` by `delta` (key "Shift+left/right/up/down").
    """
    gcv().shift_xtal(axis, delta)

def rotate(axis, theta):
    """
    Rotate around `axis` by angle `theta`.
    """
    gcv().rotate(axis, theta)

def advance(delta):
    """
    Move the camera forward by `delta`.
    """
    gcv().advance(delta)

def shift_cutting_plane(delta):
    """
    Shift the current cutting plane by an amount `delta`.
    """
    gcv().shift_cutting_plane(delta)

def change_bgcolor(color):
    """
    Change the viewer background colour to `color`, which should be a RGB tuple with three floats in range 0..1.
    """
    gcv().change_bgcolor(color)

def change_atom_r_ratio(delta):
    """
    Change the size of the balls used to draw the atoms by `delta`.
    """
    gcv().change_atom_r_ratio(delta)

def change_bond_radius(delta):
    """
    Change the radius of the cylinders used the draw bonds by `delta`.
    """
    gcv().change_bond_radius(delta)

def change_view_angle_amplification(delta):
    """
    Change the amplification of the view angle by `delta`.
    """
    gcv().change_view_angle_amplification(delta)

def toggle_parallel_projection():
    """
    Toggle between parallel and perspective projections.
    """
    gcv().toggle_parallel_projection()

def toggle_bond_mode():
    """
    Turn on or off bonds.
    """
    gcv().toggle_bond_mode()

def toggle_small_cell_mode():
    """
    Toggle between two different behaviours for when cell is smaller than r_cut/2:
     1. clip cell - some neigbours may be lost (default)
     2. replicate cell along narrow directions
    """
    gcv().toggle_small_cell_mode()

def normal_coloring():
    """
    Return to normal colouring of the atoms (key "o").
    """
    gcv().normal_coloring()

def aux_property_coloring(auxprop):
    """
    Colour the currently viewed atoms according to `auxprop`.

    Overloaded to allow 
    See :ref:`qlab_atom_coloring` for more details and examples.

    Parameters
    ----------
    auxprop : str, array_like, int or list
       Values to use to colour the atoms. Should be either the
       name of a scalar field entry in :attr:`~.Atoms.properties`
       (or equivalently, :attr:`~Atoms.arrays`) such as ``"charge"``,
       a float, int or bool array of shape ``(len(gcat()),)``, or an
       atom index or list of atom indices to highlight particular atoms.
    """
    gcv().aux_property_coloring(auxprop)

def central_symmetry_coloring():
    """
    Colour atoms by centro-symmetry parameter.
    """
    gcv().central_symmetry_coloring()

def change_aux_property_threshold(lower, upper):
    """
    Change the lower and upper aux property thresholds.
    """
    gcv().change_aux_property_threshold(lower, upper)

def reset_aux_property_thresholds():
    """
    Reset aux property thresholds to automatic values.
    """
    gcv().reset_aux_property_thresholds()

def toggle_aux_property_thresholds_saturation():
    """
    Toggle between saturated colouring and invisibility for values outside aux prop thresholds.
    """
    gcv().toggle_aux_property_thresholds_saturation()

def toggle_aux_property_thresholds_rigid():
    """
    Toggle between floating and rigid aux property thresholds when moving between frames
    """
    gcv().toggle_aux_property_thresholds_rigid()

def rcut_patch(sym1, sym2, value, absolute=False):
    """
    Change the cutoff distance for `sym1`--`sym2` bonds by `delta`.

    e.g. to increase cutoff for Si-Si bonds by 0.5 A use::

         viewer.rcut_patch('Si', 'Si', 0.5)

    With `absolute` set to True, `value` is used to set the
    absolute cutoff distance for `sym1`--`sym2` bonds, e.g.::

         viewer.rcut_patch('Si', 'Si', 2.50, True)
    """
    gcv().rcut_patch(sym1, sym2, value, absolute)

def select_gear(gear):
    """
    Change the AtomEye gear to `gear`

    Equivalent to pressing the one of the numeric keys 0..9
    """
    gcv().select_gear(gear)

def cutting_plane(n, d, s):
    """
    Create a new cutting plane with index `n`, normal `d`, and fractional displacement `s`.
    """
    gcv().cutting_plane(n, d, s)

def shift_cutting_plane_to_anchor(n):
    """
    Move the cutting plane with index `n` to the anchor
    """
    gcv().shift_cutting_plane_to_anchor(n)

def delete_cutting_plane(n):
    """
    Delete the cutting plane with index `n`
    """
    gcv().delete_cutting_plane(n)

def flip_cutting_plane(n):
    """
    Flip the cutting plane with index `n`
    """
    gcv().flip_cutting_plane(n)

def capture(filename, resolution=None):
    """
    Render the current view to image `filename`

    Format is determined from file extension: .png, .jpeg, or .eps.
    """
    gcv().capture(filename, resolution)

def change_wireframe_mode():
    """
    Change the display mode for the unit cell box.

    Equivalent to pressing the `i` key.
    """
    gcv().change_wireframe_mode()

def change_cutting_plane_wireframe_mode():
    """
    Change the display mode for cutting planes
    """
    gcv().change_cutting_plane_wireframe_mode()

def get_frame():
    """
    Get index of frame currently being viewed
    """
    return gcv().frame

def set_frame(frame):
    """
    Set current frame index to `frame`
    """
    gcv().frame = frame

def get_delta():
    """
    Get frame increment rate
    """
    return gcv().delta

def set_delta(delta):
    """
    Set frame increment rate
    """
    gcv().delta = delta

def first():
    """
    Show the first frame (frame 0).
    """
    gcv().first()

def last():
    """
    Show the last frame, i.e. len(gcv())-1
    """
    gcv().last()

def forward(delta=None):
    """
    Move forward by `delta` frames (default value is gcv().delta).
    """
    gcv().forward(delta)

def backward(delta=None):
    """
    Move backward by `delta` frames (default values is gcv().delta).
    """
    gcv().backward(delta)

def load_atom_color(filename):
    """
    Load atom colours from a .clr file.
    """
    gcv().load_atom_color(filename)

def load_aux(filename):
    """
    Load aux property values from a .aux file.
    """
    gcv().load_aux(filename)

def look_at_the_anchor():
    """
    Equivalent to pressing the `a` key
    """
    gcv().look_at_the_anchor()

def observer_goto():
    """
    Prompt for fractional position and move the observer there

    Equivalent to pressing the `g` key.
    """
    gcv().observer_goto()

def xtal_origin_goto(s):
    r"""
    Move the crystal origin to fractional coordinates `s`

    For example, use ``s=[0.5, 0.5, 0.5]`` to shift by half the cell along
    the :math:`\mathbf{a}`, :math:`\mathbf{b}` and :math:`\mathbf{c}`
    lattice vectors.
    """
    gcv().xtal_origin_goto(s)

def find_atom(i):
    """
    Set the anchor to the atom with index `i`.
    """
    gcv().find_atom(i)

def resize(width, height):
    """
    Resize the current window to `width` x `height` pixels.
    """
    gcv().resize(width, height)

def change_aux_colormap(n):
    r"""
    Select the `n`\ -th auxiliary property colourmap. 
    """
    gcv().change_aux_colormap(n)

def draw_arrows(property, scale_factor=0.0, head_height=0.1,
                head_width=0.05, up=(0.0,1.0,0.0)):
    """
    Draw arrows on each atom, based on a vector property

    Parameters
    ----------
    property : string
       Name of the array to use for arrow vectors.
       Use ``None`` to turn off previous arrows.
    scale_factor : float
       Override length of arrows. 1 unit = 1 Angstrom; default
       value of 0.0 means autoscale.
    head_height : float
       Specify height of arrow heads in Angstrom. 
    head_width : float
    up : 3-vector (tuple, list or array)
       Specify the plane in which the arrow heads are
       drawn. Arrows are drawn in the plane which is common
       to their direction and this vector.
       Default is ``[0.,1.,0.]``.
    """
    gcv().draw_arrows(property, scale_factor, head_height,
                      head_width, up)

def wait():
    """Sleep until current AtomEye viewer has finished processing all queued events."""
    gcv().wait()

def display():
    """
    Display snapshot from current viewer in Jupyter notebook
    """
    gcv().display()


