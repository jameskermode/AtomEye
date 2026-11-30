# AtomEye 

Original version (c) Ju Li. 
See <http://mt.seas.upenn.edu/Archive/Graphics/A> for details.

Modifications to read Extended XYZ files and add Python interface
(c) James Kermode 2008-2015 <J.R.Kermode@warwick.ac.uk>. See below for more details of the new features.

## Installation

AtomEye builds with [Meson](https://mesonbuild.com). Clone with
submodules, so that the bundled
[extxyz](https://github.com/libAtoms/extxyz) reader is available:

    git clone --recursive https://github.com/jameskermode/AtomEye.git

(or run `git submodule update --init --recursive` in an existing clone).

AtomEye can be built for three window systems, chosen with
`-Dwindow_system=...`:

- `x11` (the default): Xlib, as in the original AtomEye. On macOS this
  needs [XQuartz](https://www.xquartz.org).
- `sdl3`: [SDL3](https://libsdl.org), giving native windows on macOS
  and on Wayland or X11 under Linux, with no X11 libraries needed.
- `none`: no window system at all. The viewer then only renders
  offscreen, driven by scripts, standard input or the Python module.

Common dependencies are libpng, libjpeg, a line-editing library
(libedit or GNU readline), GSL headers, LAPACK/BLAS, and for Extended
XYZ support PCRE2 plus Python with the `pyleri` package (only used at
build time). `x11` adds libX11, libXext
and libXpm; `sdl3` adds SDL3.

On Debian/Ubuntu:

    sudo apt install build-essential pkg-config libpng-dev libjpeg-dev \
        libedit-dev libgsl-dev liblapack-dev libblas-dev libpcre2-dev
    sudo apt install libx11-dev libxext-dev libxpm-dev   # for x11
    sudo apt install libsdl3-dev                         # for sdl3
    pip install meson ninja pyleri

On macOS (Apple Silicon or Intel) with [Homebrew](https://brew.sh):

    brew install pkgconf gsl libpng jpeg-turbo pcre2
    brew install sdl3                  # for sdl3: native windows
    brew install --cask xquartz        # for x11
    pip install meson ninja pyleri
    # Homebrew's keg-only jpeg-turbo (and XQuartz, for x11)
    export PKG_CONFIG_PATH="$(brew --prefix jpeg-turbo)/lib/pkgconfig:/opt/X11/lib/pkgconfig"

The libedit that is part of macOS is used for line editing.

Then build the standalone viewer, `build/A`:

    meson setup build -Dwindow_system=sdl3    # or x11, or none
    meson compile -C build
    meson install -C build     # optional

Options (`meson setup build -Dname=value`):

- `window_system` (`x11`, `sdl3` or `none`): see above.
- `line_editor` (`auto`, `libedit` or `readline`): the library behind
  the command prompt. `auto` prefers libedit, which is BSD licensed;
  GNU readline is GPL, which matters if you redistribute binaries.
- `extxyz` (`auto`, `enabled` or `disabled`): Extended XYZ support.
  With `auto` it is left out if the submodule, PCRE2 or pyleri is missing.
- `python` (`enabled` or `disabled`, the default): also build the Python
  module; see below.

`meson test -C build` loads an Extended XYZ trajectory and writes PNG
snapshots, and with `-Dpython=enabled` also drives the Python module
with ASE. The tests render offscreen, so they need no display. With
`sdl3` a third test opens a window using SDL's "dummy" video driver.

### Notes on the SDL3 and offscreen builds

- Commands and prompts use the terminal the viewer was started from;
  no xterm is started or needed. Start `A` from a terminal.
- `A -nowindow -f=script.txt config.xyz` renders offscreen with any
  window system, and with no display at all.
- The SDL3 viewer has one window, so the `clone` and `new` commands are
  not available. From Python, `atomeye.AtomEyeProcess` and the ASE
  plugin start one viewer process per window, so they are not limited
  by this. The in-process `atomeye.AtomEyeViewer` can have only one
  window with SDL, and on macOS none (a window can only be opened from
  the main thread): use `AtomEyeProcess`, or `nowindow=True`.
- Windows are not yet scaled for HiDPI ("Retina") displays.
- On macOS only one in-process `AtomEyeViewer` per Python process works
  at present; `AtomEyeProcess` has no such limit.

## Binaries

Some (unsupported!) binary exectuable, mostly for recent Mac OS X version
are available from 

<https://www.dropbox.com/sh/n5fzlze6fgh4pqo/AAATTvEDiPM6ujD5SbG85-97a?dl=0>

## Python extension module

The `atomeye` Python 3 module works directly with
[ASE](https://wiki.fysik.dtu.dk/ase/) `Atoms` objects. With the
dependencies above installed, build and install it from the top-level
directory with

    pip install .

This uses [meson-python](https://mesonbuild.com/meson-python/) and
installs only the module, not the standalone `A` binary. For
development, `meson setup build -Dpython=enabled` builds both in one
build directory.

`pip install .` also installs the standalone viewer inside the package,
and an `atomeye` command that runs it (`atomeye traj.xyz:last`). Use
`pip install . -Csetup-args=-Dwindow_system=sdl3` to choose the window
system.

Binary wheels for Linux (x86_64 and aarch64, X11) and macOS (arm64,
SDL3) are built by the `wheels` GitHub Actions workflow and attached to
each run as artifacts. They bundle the shared libraries the viewer
needs, and use libedit rather than GNU readline.

### With ASE

Once installed, AtomEye is an [ASE](https://wiki.fysik.dtu.dk/ase/)
viewer plugin:

    from ase.build import bulk
    from ase.visualize import view

    atoms = bulk("Si", cubic=True) * (4, 4, 4)
    view(atoms, viewer="atomeye")

A list of `Atoms` is loaded as a trajectory, and extra keyword arguments
such as `property="force0"` are passed on. The window stays open after
Python exits.

### Two ways to drive the viewer from Python

- `atomeye.AtomEyeProcess(atoms)` runs the viewer as a **separate
  process**, driven through a pipe. This is what the ASE plugin uses. It
  works with every window system, including native windows on macOS,
  allows any number of viewers, and a viewer that fails cannot take
  Python down with it. Commands are synchronous and errors from the
  viewer are raised as exceptions.
- `atomeye.AtomEyeViewer(atoms)`, or the convenience function
  `atomeye.view(atoms)`, runs the viewer **in the Python process** on
  its own thread. It adds callbacks when atoms are clicked and
  `get_visible()`, but see the limitations noted above for SDL and
  macOS.

Both take an ASE `Atoms` object or a list of them, and share the same
command methods (`capture`, `resize`, `aux_property_coloring`,
`draw_arrows`, ...). Every per-atom array in `atoms.arrays` is
available for colouring and arrows. Pass `nowindow=True` to render
offscreen.

    import atomeye
    v = atomeye.AtomEyeProcess(atoms, nowindow=True)
    v.aux_property_coloring("force0")
    v.capture("forces.png")
    v.close()

## Jupyter notebooks

The `atomeye` Python extension module can be used within 
[Jupyter](https://jupyter.org/) notebooks to pop open a viewer window and embed snapshots in the notebook (inspired by [iPyMol](https://github.com/cxhernandez/ipymol)).

    from ase.build import bulk
    at = bulk("Si")
    at *= (4, 4, 1)
    del at[len(at)//2]

    import atomeye
    v = atomeye.view(at)
    v.display()

![](./Python/example-notebook_2_0.png)

## Enhancements to standard AtomEye

### Extended XYZ Support

[Extended XYZ](https://github.com/libAtoms/extxyz) files with a `.xyz` extension are read using the C API of [libAtoms/extxyz](https://github.com/libAtoms/extxyz).

The atom species is inferred from either a `species` property if present, or from atomic numbers in `Z` if not. Masses are set from the periodic table. Real, integer and logical properties are loaded as auxiliary properties. Vector fields are mapped to a triplet of auxiliary properties with names like `force0`, `force1` and `force2`. If there is no `Lattice`, a bounding box with a 10 A margin is used.

You can step through the frames in the trajectory files as normal (insert/delete for forward/backward, ctrl+insert/ctrl+delete for first/last frame), or got to a particular frame by appending :frame_number to the filename:

    load_config traj.xyz:first
    load_config traj.xyz:last
    load_config traj.xyz:forward
    load_config traj.xyz:backward
    load_config traj.xyz:45          # go to frame 45
    load_config traj.xyz:forward:10  # go forward 10 frames
    set n->glob_advance 100          # change default increment to 100

These options also work from the command line, e.g.::

    A traj.xyz:last  # open traj.xyz in AtomEye and display the last frame
    A traj.xyz:340   # show frame 340

Reloading the configuration (`reload_config`, or press F10) will reopen the file, so if the simulation is currently running this will give access to the new frames.

Since XYZ files are text-based, the file is scanned once to find where each frame starts. This index is kept in memory and rebuilt if the file changes.

NetCDF trajectories are no longer read directly; convert them to Extended XYZ first, e.g. with [ASE](https://wiki.fysik.dtu.dk/ase/).

### New command ``draw_arrows``

The ``draw_arrows`` command can be used to visualise a vector field, e.g. force, velocity or a displacement field. The syntax is:

    draw_arrows off | number|name [scale factor] [head height] [head width] [up vector]

- `number/name` - aux prop index to use for drawing arrows. vector is taken as (arrow_idx,arrow_idx+1,arrow_idx+2). if aux prop names end in numbers (which they will if     loaded from xyz), e.g. force0 force1 force2, then the trailing number can be omitted, i.e. "draw_arrows force" will work.
- `scale factor` - multiplicative scale factor for arrow length. Default is zero which autoscales.
- `head height` - arrow head height, as fraction of arrow length. Default 0.1
- `head width` - arrow head half-width, as fraction of arrow length. Default 0.05
- `up` - up vector for arrow heads. arrow heads are drawn in the plane defined by their direction and this vector. Default is (0,1,0).

It's also possible to overlay multiple vector fields::

         set n->arrow_overlay 1
         draw_arrows first_vector_field [OPTIONS...]
         draw_arrows second_vector_field [OPTIONS...]

You can remove all the arrows with `draw_arrows off`.

### Choosing Auxiliary Properties

The Alt+ keyboard shortcuts still work as before, but now you can also type the name of a property::

    aux_property_coloring 2 # old style, lookup by number
    aux_property_coloring velocities0 # new style, lookup by name as well

I've increased the maximum number of auxiliary properties from 32 to 48, for NetCDF, XYZ and CFG input files.

### New command `xtal_origin_half`

The new command, `xtal_origin_half` centres the cell on the point with fractional coordinates (0.5,0.5,0.5). This is useful for cells with fractional coordinates in the range `0 < s < 1` rather than the `-0.5 < s < 0.5` which AtomEye expects. By default this command is bound to `Shift+z`.

### Small unit cells

The behaviour for small cells can now be changed in any of the following ways:

1. Setting `n->small_cell_err_handler`. The current value of this setting determines the action to take when loading future configurations; i.e. if you change it you won't see any effect unless you reload (type `reload_config` or press F10). The following values are permitted:

    * 0 -> `quit` - a small cell generates an error which quits AtomEye
    * 1 -> `multiply` - the cell is replicated so that size > 2*cutoff
    * 2 -> `nocheck` - the error is ignored. Some bonds will not be drawn.

2. Command `toggle_small_cell_mode`: convenience command to toggle between the `multiply` and `nocheck` behaviours, and then reload the current configuration and redraw the cell. This command has also been added to the Python interface.

3. Command line argument `-small-cell=[quit|multiply|nocheck]` overrides the default value of the `n->small_cell_err_handler` setting, e.g.:

    A small.xyz -small-cell=multiply

The default value of `n->small_cell_err_handler` is 2 (`nocheck`).

### Absolute ``rcut_patch``

There is now a new `absolute` option to the `rcut_patch` command, which allows the cutoff distance for a particular species pair to be set to an absolute value, e.g.::

    rcut_patch start Si Si
    rcut_patch 2.4 absolute
    rcut_patch finish

will set the cutoff for Si--Si bonds to 2.4 A.

### Colour patch files and user-defined bonds

`load_atom_color [file]` (F12) reads a colour patch file, by default
`<configuration>.usr` (for `traj.xyz:3` and every other frame of it,
`traj.usr`). A patch with that name is also applied whenever the
configuration is loaded. Each line is one of

    radius                      next atom: new radius
    r g b                       next atom: new colour
    r g b radius                next atom: both
    index r g b radius          the atom with this index (from 0)
    i j r g b radius            a bond between atoms i and j

Colours are 0-1 (or 0-255) and radii are in the units of the standard
atomic radii. If the file has rows for only the first *m* atoms, without
indices, and *m* divides the number of atoms, the pattern is repeated.

As soon as a patch defines bonds, they replace the bonds AtomEye works out
from the neighbour list, until a patch without bonds is loaded or the
cutoffs are changed with `rcut_patch`. They follow the atoms from frame to
frame. `change_atom_r_ratio` and `change_bond_radius` scale the radii that
are there, so radii set by a patch keep their proportions.

### Typing in colour thresholds

`typein_auxiliary_threshold [lower upper]` (Shift-T when colouring by a
property) sets both thresholds of the colour scale at once, asking for them
if they are not given. Thresholds set by hand stay fixed when other
configurations are loaded, until they are reset (Ctrl-R) or another
property is chosen.

(These two features, and a fix to `V3axialrotate`, come from the later
version of AtomEye 3 preserved in
[ray-shan/atomeye3-mac-m1](https://github.com/ray-shan/atomeye3-mac-m1).)

## Mac OS X Application

The `AtomEye.app.template` directory holds an old AppleScript 'droplet' wrapper that lets XYZ files be opened from the Finder. To use it, copy the template to `AtomEye.app` and copy the built `A` binary to `AtomEye.app/Contents/MacOS/A`. It has not been tested on current macOS.

On Mac OS X, an AtomEye startup script can be useful to set up appropriate key mappings for Macs that lack an "insert" key. Here's mine::

    $ cat ~/.A
    toggle_parallel_projection
    set n->atom_r_ratio 0.5
    set n->bond_mode 1
    resize 800 600
    redraw
    set key->BackSpace+C load_config_first
    set key->BackSpace load_config_backward
    xtal_origin_goto 0.5 0.5 0.5
