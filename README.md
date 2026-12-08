# AtomEye

AtomEye is a fast viewer for atomistic configurations and trajectories,
written by [Ju Li](http://li.mit.edu/Archive/Graphics/A/), with the
scripting interface and parallel rendering of AtomEye 3 by Futoshi
Shimizu. It draws large configurations as shaded spheres with its own
software renderer, and is driven by the mouse, the keyboard, typed
commands or scripts. If you use it in published work, please cite
J. Li, [Modelling Simul. Mater. Sci. Eng. 11 (2003) 173](https://doi.org/10.1088/0965-0393/11/2/305).

This fork brings it up to date. It adds Extended XYZ files, a Python
interface that works with [ASE](https://ase-lib.org), native windows on
Linux (X11 or Wayland), macOS and Windows, and a WebAssembly build that
runs in a web browser and in marimo and Jupyter notebooks.

- **Try it in your browser:** <https://jameskermode.github.io/AtomEye/>
  (a marimo notebook, with Python and ASE running in the browser too) or
  <https://jameskermode.github.io/AtomEye/app/> (the viewer alone, full
  screen; it opens your own `.xyz` files and can be installed on a tablet)
- **Download:** <https://github.com/jameskermode/AtomEye/releases>

Or in the terminal you are in, an ssh session included, with nothing
installed but [uv](https://docs.astral.sh/uv/): 2,000 atoms of silicon,
made with ASE and turned with the mouse (here in kitty, after Tab for a
view without perspective).

    uvx --from ase ase build -x diamond -r 10 Si si.xyz; uvx atomeye --tty si.xyz

![AtomEye turning a block of silicon in the kitty terminal](https://raw.githubusercontent.com/jameskermode/AtomEye/master/doc/tty-kitty.gif)

## Download

The viewer with its Python module is on [PyPI](https://pypi.org/project/atomeye/),
for Linux and macOS (Apple silicon), and so is the notebook widget, for
any platform:

    pip install atomeye
    pip install atomeye-widget

To have just the viewer as a command, without a Python environment of
your own to put it in, install it as a tool with
[uv](https://docs.astral.sh/uv/) (or `pipx install atomeye`):

    uv tool install atomeye
    atomeye config.xyz

With `uv tool install "atomeye[ase]"` the command also opens whatever
[ASE](https://wiki.fysik.dtu.dk/ase/) reads (`atomeye ase:OUTCAR`, see
below), using the ASE installed alongside it.

Or try them without installing anything:

    uv run --with atomeye atomeye config.xyz
    uv run --with atomeye-widget --with ase --with marimo marimo edit
    uv run --with atomeye-widget --with ase --with jupyterlab jupyter lab

The first opens the viewer on a file (without one, on a small built-in
example); the other two start a notebook in which `atomeye_widget` can be
imported, as [below](#notebook-widget).

The same wheels, and the viewer for use without Python, are on the
[releases page](https://github.com/jameskermode/AtomEye/releases).

| You want | Download | Then |
| --- | --- | --- |
| The viewer on Linux (X11) | `atomeye-linux-x86_64.tar.gz` or `-aarch64` | unpack; `./A example.xyz` |
| The viewer on Linux, Wayland without X11 | `atomeye-linux-sdl3-x86_64.tar.gz` or `-aarch64` | unpack; `./A example.xyz` |
| The viewer on Windows | `atomeye-windows-x86_64.zip` | unpack; `A.exe example.xyz` in a terminal. `atomeye-register.cmd` adds AtomEye to "Open with" for `.xyz`, `.extxyz`, `.cfg` and `.pdb` files |
| The viewer on macOS (Apple silicon) as an application | `AtomEye-macos-arm64.zip` | unpack; double-click a configuration and choose AtomEye, or drop one on the icon or the window |
| The viewer and Python module, Linux, macOS (Apple silicon) or Windows | nothing: `pip install atomeye` (or the `atomeye-…whl` for your Python and platform) | `atomeye example.xyz` |
| The notebook widget, any platform | nothing: `pip install atomeye-widget` | `from atomeye_widget import AtomEyeWidget` |

The Linux bundles need glibc 2.28 or later and carry their other
libraries with them (the X11 one uses the system's libX11 and libXext).
The macOS wheels and application are built for the macOS version of the
build machine (currently 26) and later; on older systems, build from
source. The application is not notarised by Apple: the first time, open
it with a right-click and "Open", or allow it under Privacy & Security
in System Settings. Started that way it has no terminal: use the keys
(`?` lists them); what it prints is in `~/Library/Logs/AtomEye.log`. For
the prompt, run `AtomEye.app/Contents/MacOS/A file.xyz` in a terminal.

## Using the viewer

    A config.xyz            # or .cfg, .pdb
    A traj.xyz:last         # the last frame of a trajectory
    A traj.xyz:340          # frame 340
    A cluster:run/traj.xyz  # a file on another computer, through ssh
    A https://example.org/config.xyz

(`atomeye` instead of `A` if you installed a wheel.) Start it from a
terminal: that is where commands are typed and where information is
printed.

- **Mouse:** drag to rotate, Shift- or Ctrl-drag to translate, right-drag
  or the wheel to move in and out, right-click an atom or bond for
  information about it.
- **Keyboard:** press `?` or F1 in the window for the list of shortcuts.
  A few to start with: `b` bonds, `k` colour by coordination,
  PgUp/PgDn atom size, Tab parallel or perspective projection,
  Delete/Insert next and previous frame, Alt+0…9 colour by a per-atom
  property.
- **Commands:** anything a key does can be typed at the prompt in the
  terminal, with arguments, e.g. `aux_property_coloring force0`,
  `rotate 0 0.1`, `capture_png shot.png 2000`, `resize 800 600`. Tab
  completes command names (when built with a line editor). `doc/A3.html` and `doc/atomeye.html` are Ju
  Li's manuals for AtomEye 3 and the original AtomEye.
- **Window size:** the window opens at 800x600; `A -geometry 1200x900
  config.xyz` asks for another size, and `resize` changes it later.
  Offscreen rendering (`-nowindow`) starts at 256x256, as it always has.
- **Scripts:** `A -f=script.txt config.xyz` runs a file of commands, and
  `~/.A` is run at startup if it exists. For example, to start with a
  larger window, smaller atoms and bonds, and to have BackSpace go back a
  frame on keyboards without an Insert key:

      resize 1200 900
      change_atom_r_ratio -2
      toggle_bond_mode
      set key->BackSpace load_config_backward
      set key->BackSpace+C load_config_first

- **Files elsewhere:** `host:path` (or `user@host:path`, with `:frame`
  after an Extended XYZ name as usual) is fetched with your own `ssh`,
  so whatever your `~/.ssh/config` sets up - keys, an agent, jump hosts -
  applies; a path is relative to your home directory there. `http://`
  and `https://` addresses are fetched with `curl`. Both work at startup
  and in `load_config`. The viewer shows a temporary copy, which
  `reload_config` (F10) fetches again. Log in with a key or an agent: a
  password can only be asked for before the viewer has started.
  Of an Extended XYZ trajectory of 4 MB or more through `ssh`, only the
  frames you look at are copied, with the two that further steps would
  show, and compressed on the way: one `ssh` stays connected for the
  file, and the other end needs nothing but `sh`, `awk`, `head`, `tail`
  and `wc`. So a few frames of a trajectory of many gigabytes can be
  looked at over a slow connection. `ATOMEYE_REMOTE_FRAMES_MB` in the
  environment sets another size (`-1`: always the whole file). On
  Windows the whole file is copied through `ssh`.
  A trajectory of that size at an `http://` or `https://` address is not
  fetched whole either, on any system, where the server gives the part
  of a file that is asked for (most do; if not, all is fetched as
  before). A NetCDF file or a `.zip` of frames says itself where its
  frames are, so only those you look at are fetched. A web server runs
  nothing for us, so an Extended XYZ file is fetched from its beginning,
  4 MB (that same size) at a time, as far as the frame you ask for: the
  first frames show at once, and the last one needs the whole file.
- **Watching a running simulation:** the command `watch` keeps showing the
  newest there is - the last frame of an Extended XYZ file, or the last
  of a numbered sequence of files - looking every second (every 10 s for
  a file elsewhere; `watch 30` for another interval, `watch off` to
  stop).
- **Drag and drop:** in the SDL3 build (the wheels, and the Windows and
  Wayland downloads), a file dropped on the window is opened.
- **Without a display:** `A -nowindow -f=script.txt config.xyz` renders
  offscreen, with any build.

## Python and ASE

The `atomeye` package (`pip install atomeye`, or `pip install .` from the source)
contains the viewer, an `atomeye` command that runs it, and a Python
module. It registers itself as an ASE viewer:

    from ase.build import bulk
    from ase.visualize import view

    atoms = bulk("Si", cubic=True) * (4, 4, 4)
    view(atoms, viewer="atomeye")

A list of `Atoms` is shown as a trajectory. Every real, integer or logical
per-atom array in `atoms.arrays` can be used for colouring and arrows.
The window stays open after Python exits.

There are two ways to drive the viewer yourself:

- `atomeye.AtomEyeProcess(atoms)` runs the viewer as a separate process,
  driven through a pipe. This is what the ASE plugin uses. It works on
  every platform, allows any number of viewers, and reports errors from
  the viewer as exceptions. An `Atoms`, or a list of them, reaches it
  through shared memory, each array copied once and nothing written to
  a file (a million atoms in under 2 s); the viewer steps through the
  frames of a list itself, and they may differ in their atoms.
- `atomeye.AtomEyeViewer(atoms)`, or `atomeye.view(atoms)`, runs the
  viewer inside the Python process on its own thread. It adds callbacks
  when atoms are clicked and `get_visible()`, and `display()` to put a
  snapshot in a Jupyter notebook. It is not available on Windows (the
  wheel for Windows has the viewer program without this module), nor
  with a Python newer than the wheels were built for (such a Python
  gets the same kind of wheel), and see the platform notes below for
  macOS and SDL.

Both have the same command methods (`capture`, `resize`,
`aux_property_coloring`, `draw_arrows`, ...) and take `nowindow=True` to
render offscreen:

    import atomeye
    v = atomeye.AtomEyeProcess(atoms, nowindow=True)
    v.aux_property_coloring("force0")
    v.capture("forces.png")
    v.close()

**Showing what Python works out.** Numbers computed for atoms on show
are sent on their own, without the atoms being loaded again:

    v.set_property("csp", csp)          # one value per atom, or n by k
    v.aux_property_coloring("csp")
    v.set_property("csp", csp_later)    # replaced; the colours follow
    v.set_positions(new_positions)      # and the cell, with cell=...

The in-process viewer reads the array where it is in memory, and
`AtomEyeProcess` through a block of shared memory; neither writes a
file. A million atoms: about 0.02 s for a property (0.2 s when it is the
one coloured by, which is drawn again) and under a second for new
positions, most of which is the neighbour list that the bonds and the
coordination need. The viewer keeps its own copy and the `Atoms` are
not changed, so a later `show()` or change of frame shows what the
`Atoms` have. `aux_property_coloring()` and `draw_arrows()` send the
named array of the `Atoms` the same way, as it is at that moment, and
take an array of values too (or atom indices, to pick those atoms out).
A viewer of more than `atomeye.BONDS_MAX_ATOMS` atoms (50,000) starts
with bonds off: `toggle_bond_mode()` turns them on.

A whole configuration, or a trajectory, can be given the same way, as
`A shm:NAME` or `load_config shm:NAME:3`: see AtomEye arrays below.

The commands behind these, `set_aux NAME SOURCE ROWS [COLS]` and
`set_positions SOURCE ROWS [the cell's nine numbers]`, take doubles row
by row from `shm:NAME`, a block of shared memory that another program
made (Python's `multiprocessing.shared_memory`: POSIX shared memory, or
a named file mapping on Windows). In the browser the page puts the
numbers in the viewer's own memory (`setProperty()` and `setPositions()`
of `wasm/atomeye.js`), and the notebook widget has the same two methods
as the Python viewers (below).

### Notebook widget

`atomeye-widget` is a separate, pure-Python package in which the viewer
runs in the browser as WebAssembly, so it needs no display and no
compiled extension. It works in [marimo](https://marimo.io) (including
WASM notebooks) and Jupyter:

    from atomeye_widget import AtomEyeWidget

    w = AtomEyeWidget(atoms)          # in marimo: mo.ui.anywidget(w)
    w.frame = 5
    w.run_command("aux_property_coloring 0")

Numbers worked out in the notebook are sent on their own, as with the
Python viewers, without the atoms going to the browser again:

    w.set_property("csp", csp)        # one per atom, or n by k
    w.aux_property_coloring("csp")
    w.set_positions(new_positions)    # and the cell, with cell=...

`show()` sends ASE `Atoms`, or a list of them (whose frames may differ
in their atoms), as AtomEye arrays rather than text: for 10 frames of
100,000 atoms, 0.03 s rather than 2.9 s to prepare, a third smaller, and
twice as fast for the browser to open and to step through. Extended XYZ
text given to the widget is shown as it is.

The numbers of `set_property()` go as binary (8 bytes a number) in the widget's state,
beside the commands, so a view of the widget made later shows them too.
They are for the frame on show: `show()` or another `frame` takes them
away. Each change sends all the numbers set for that frame, so with very
many atoms keep to the properties being looked at.

A complete marimo notebook to try it with: save this as `widget.py` and
run `uv run --with atomeye-widget --with ase --with marimo marimo run widget.py`.

    import marimo
    app = marimo.App()

    @app.cell
    def _():
        import marimo as mo
        from ase.build import bulk
        from atomeye_widget import AtomEyeWidget
        w = mo.ui.anywidget(AtomEyeWidget(bulk("Si", cubic=True) * (3, 3, 3)))
        w
        return

    if __name__ == "__main__":
        app.run()

Install it with `pip install atomeye-widget`; in a notebook that runs
in the browser itself (marimo WASM, JupyterLite), with
`micropip.install("atomeye-widget")`. It is also an ASE viewer:
`view(atoms, viewer="atomeye_widget")`. See
[`wasm/python/README.md`](wasm/python/README.md), and
[`wasm/README.md`](wasm/README.md) for the WebAssembly build and for
using the viewer in a web page of your own.

### On a tablet, or as a web application

<https://jameskermode.github.io/AtomEye/app/> is the viewer filling the
screen, made for touch: drag to rotate, two fingers to translate, pinch
to move in and out, hold a finger on an atom for information about it.
The **?** button lists the keyboard shortcuts, and tapping a key there
presses it, so nothing needs a keyboard. **Image** saves or shares a
picture of the view.

- *Install it:* on an iPad choose Share, then "Add to Home Screen"; in
  Chrome or Edge (Android, desktop) choose "Install app". It then starts
  like any other application, full screen, and works offline.
- *Open a file* from the device with **Open**, or by dropping it on the
  page: Extended XYZ, CFG, PDB, a NetCDF trajectory (the classic
  formats) or a LAMMPS text dump, gzipped or not. Several files chosen together are shown as a
  sequence, a frame each. Installed on Android, AtomEye is also offered
  when a file is shared from another application.
- *Other formats* (VASP, CIF, LAMMPS data files, an ASE `.traj`, ...) are read with
  ASE, which runs in the browser too. Python and ASE are fetched from the
  network the first time that is needed (a few tens of megabytes, which
  the browser keeps); the file itself stays on the device.
- *Frames:* a slider and **Play** appear when there is more than one.
- The view is drawn at the full resolution of the screen, and at a lower
  one if that proves too slow for a large configuration.
- *Open a file from the web* with **URL**, or by putting its address in
  the link: `.../app/?url=https://.../file.xyz&frame=3&commands=toggle_bond_mode`.
  Such a link can be shared; whoever follows it sees the same
  configuration. The server holding the file has to allow other sites to
  read it (CORS): files on GitHub and in gists work, and the address of a
  file's page on GitHub is understood. A long Extended XYZ trajectory
  shows as soon as its first frame has come (or the frame of the link),
  and the others can be stepped to as they arrive: the count beside the
  slider ends in `+` meanwhile.

#### Files on a computer you reach with ssh: `atomeye-serve`

A tablet has no `ssh host:file`, but the web application can be served
from the computer that has the files, and brought to the tablet through
an ssh tunnel. On that computer (Python 3.8 or later is all it needs):

    curl -fsSLO https://raw.githubusercontent.com/jameskermode/AtomEye/master/tools/atomeye-serve
    python3 atomeye-serve ~/runs

It fetches the application once, serves it together with the files under
that directory on a port of that computer only, and prints the ssh
command that forwards the port and the links to open: `…/files` lists
the configurations to choose from (the **Files** button in the viewer
goes back to it), and `…/?url=data/run1/traj.xyz` opens one. The address
contains a random word, so that other users of that computer cannot read
the files by guessing it.

With the Python package installed there (`pip install atomeye`), the
same server is `atomeye --serve ~/runs`, and it can also draw a
configuration itself and send the picture instead of the file: what to
use when the file is large and the line is slow, since a picture costs
the same whatever the number of atoms. The list then has a second link
beside each file, **as pictures** (`…/?view=run1/traj.xyz`), and names
files that ASE reads too, by the names they usually have (`POSCAR`,
`OUTCAR`, `.cif`, `.traj`, ...): in the browser those are converted
there, and as pictures they are read by the ASE of that computer
(`…/?view=ase:run1/OUTCAR`). The
application looks and works the same: dragging, touch gestures, the
wheel, every key, the frame slider and the console act on the viewer at
the other end, and a key that asks a question asks it in the browser.
Opening a file from the device or a URL goes back to drawing in the
browser. A view is asked for with
`POST …/view` (`{"file": "run1/traj.xyz", "width": 800, "height": 600}`),
read as a stream of pictures from `GET …/view/<id>` and driven by
commands sent to `POST …/view/<id>`; `atomeye.viewport.Client` does this
from Python. While the view moves the pictures are H.264 video if that computer has
`ffmpeg` with an encoder (`libx264` or `libopenh264`; it is run as a
program, nothing is linked) and the browser can decode it, about 10 kB a
picture at 800x600; JPEG otherwise, about six times that. Once the view
has been still for a third of a second a PNG that loses nothing follows.
Not on Windows.

For a quick look with no browser and no tunnel, the same view can be
drawn in the terminal you are in:

    atomeye --tty traj.xyz:10
    atomeye --tty ase:OUTCAR         # read with ASE, as by the viewer

Each character cell is two pixels (half blocks in two colours), which
works in any terminal with colours and through tmux; in kitty, Ghostty
and WezTerm, and in iTerm2 (also through ssh), the picture itself is
shown (`--tty=blocks`, `--tty=kitty` or `--tty=iterm` chooses). Half
blocks are UTF-8: where the locale is another (`LANG=en_GB`), the
terminal is asked whether it reads UTF-8, then asked to, and failing
that gets a coarser picture of one colour a cell. Drag
with the mouse to turn the view (Alt-drag for the viewer's Shift-drag,
which moves the atoms through the periodic cell: terminals keep Shift
with the mouse for selecting text), the wheel moves in and out, the keys
are the viewer's, and a key that needs an argument asks on the last
line. The backtick (`` ` ``) asks there for a command, as at the viewer's
prompt (`load_config other.xyz`, `rotate 1 0.2`); Tab completes its
name or shows the names it could be, as it does in the console of the
browser application, which the backtick opens and closes there too. What the viewer says
in answer, the properties of an atom that was right-clicked or a
distance, is shown over the foot of the picture, all its lines, until
the next key or click. On a screen that is touched and has no dragging (Blink on an
iPad sends a swipe as the wheel), the backslash has swipes turn the view
in place of moving in and out, and `ATOMEYE_TTY_SWIPE=1` starts that
way; the arrow keys turn it too. `q` or Ctrl-C leaves. With 20,000 atoms or fewer
it starts with small atoms and bonds, as the browser application does.
Not on Windows.

iPadOS stops a tunnel soon after its ssh application goes to the
background, so run the ssh command on a computer that is always on and
reachable from the tablet instead, and publish the port from there; with
Tailscale, `tailscale serve --bg 8000` gives an `https://` address, at
which the application can also be added to the Home Screen.

## Building from source

AtomEye builds with [Meson](https://mesonbuild.com). Clone with
submodules, for the [extxyz](https://github.com/libAtoms/extxyz) reader:

    git clone --recursive https://github.com/jameskermode/AtomEye.git

Choose a window system with `-Dwindow_system=...`:

- `x11` (the default): Xlib, as in the original AtomEye. On macOS this
  needs [XQuartz](https://www.xquartz.org).
- `sdl3`: [SDL3](https://libsdl.org), for native windows on macOS,
  Wayland or X11 on Linux, and Windows.
- `none`: no window system; offscreen rendering only.
- `wasm`: WebAssembly, with Emscripten; see `wasm/README.md`.

It needs libpng and libjpeg, plus for Extended XYZ support PCRE2 and
Python with the `pyleri` package (at build time only). Optional: a line
editor for the command prompt (libedit or GNU readline), and LAPACK and
GSL, which the viewer itself does not need.

On Debian or Ubuntu:

    sudo apt install build-essential pkg-config libpng-dev libjpeg-dev \
        libedit-dev libpcre2-dev libhdf5-dev
    sudo apt install libx11-dev libxext-dev libxpm-dev   # for x11 (libxpm: window icon, optional)
    sudo apt install libsdl3-dev                         # for sdl3
    pip install meson ninja pyleri

On macOS with [Homebrew](https://brew.sh):

    brew install pkgconf libpng jpeg-turbo pcre2 hdf5
    brew install sdl3                  # for sdl3: native windows
    brew install --cask xquartz        # for x11
    pip install meson ninja pyleri
    export PKG_CONFIG_PATH="$(brew --prefix jpeg-turbo)/lib/pkgconfig:/opt/X11/lib/pkgconfig"

On Windows, in an [MSYS2](https://www.msys2.org) UCRT64 shell (the result
is a native program that does not need MSYS2 to run):

    pacman -S mingw-w64-ucrt-x86_64-{gcc,meson,ninja,pkgconf,libpng,libjpeg-turbo,pcre2,hdf5,sdl3,python,python-pip}
    pip install --break-system-packages pyleri

Then:

    meson setup build -Dwindow_system=sdl3    # or x11, or none
    meson compile -C build                    # gives build/A
    meson test -C build
    meson install -C build                    # optional

Options (`meson setup build -Dname=value`):

- `window_system`: `x11`, `sdl3`, `none` or `wasm`, as above.
- `line_editor`: `auto`, `libedit`, `readline` or `none`. `auto` prefers
  libedit, which is BSD licensed; GNU readline is GPL, which matters if
  you redistribute binaries. Without a line editor, lines are read as
  they are (the default on Windows).
- `extxyz`: `auto`, `enabled` or `disabled`. With `auto`, Extended XYZ
  support is left out if the submodule, PCRE2 or pyleri is missing.
- `python`: `enabled` or `disabled` (the default). Also builds the Python
  module, which needs numpy.
- `lapack`, `gsl`: `auto`, `enabled` or `disabled`.

`pip install .` builds and installs the Python package with the viewer
inside it; add `-Csetup-args=-Dwindow_system=sdl3` to choose the window
system.

The tests render offscreen, so they need no display. GitHub Actions
builds and tests every combination on Linux, macOS and Windows, builds
the wheels and bundles, and publishes the browser demo.

## What this fork adds

### Extended XYZ

[Extended XYZ](https://github.com/libAtoms/extxyz) files (`.xyz` or `.extxyz`) are
read with the C library of libAtoms/extxyz. The species come from the
`species` property, or from atomic numbers in `Z`. Real, integer and
logical properties become auxiliary properties for colouring; a vector
such as `force` becomes `force0`, `force1` and `force2`. Without a
`Lattice`, a bounding box with a 10 Å margin is used.

Frames of a trajectory are stepped through as usual (Delete and Insert,
with Ctrl for the last and first), or chosen by adding `:frame` to the
file name:

    load_config traj.xyz:first
    load_config traj.xyz:last
    load_config traj.xyz:45          # frame 45
    load_config traj.xyz:forward:10  # ten frames on
    set n->glob_advance 100          # the step of Delete and Insert

`reload_config` (F10) reads the file again, so frames written by a
running simulation since it was opened become available.

**NetCDF trajectories** in the AMBER convention (`traj.nc`), as written
by ASE's `NetCDFTrajectory`, LAMMPS `dump netcdf` and QUIP, are opened
and stepped through in the same way (`A traj.nc`, `load_config
traj.nc:45`, `traj.nc:last`). Every frame of such a file is a record of
one size, so any of them is read at once however long the file is, with
nothing to count first; this is the format to choose for a long
trajectory, most of all one that is looked at from another computer,
where `A cluster:traj.nc` fetches the header and then only the frames
that are shown. What is read: `coordinates`, the cell from
`cell_lengths` and `cell_angles` (and `cell_origin`), the atoms from
`atom_types`, `type` or `Z` (atomic numbers) or else `species`
(symbols), and every other variable of numbers that has a value, or up
to nine, for each atom, as an auxiliary property. The cell is laid down
as ASE does it, the first edge along x and the second in the xy plane;
a file without a cell gets the box around its atoms. Both kinds of
NetCDF file are read. The classic formats (CDF-1, CDF-2 and CDF-5; what
ASE writes unless told otherwise) are read directly, with no library.
NetCDF-4 files (what QUIP writes, and LAMMPS and ASE when asked) are
HDF5 inside, usually compressed, and are read with the HDF5 library,
which the released binaries contain; a viewer you build yourself has
it if HDF5 was found (`-Dhdf5=enabled` insists), and otherwise says of
such a file that it cannot read it (`nccopy -k cdf5 in.nc out.nc`
converts one). Through `ssh` a NetCDF-4 file too is fetched in pieces:
what HDF5 needs to find its way, and the compressed block of each frame
shown. Not in the browser.

**AtomEye arrays** are configurations and trajectories as the numbers
they are, for a program that has them already: Python's viewer process
gets them in a block of shared memory (`shm:NAME`), the browser viewer as
the bytes of a file (`NAME.aeb`), and such a file can be written to disk
too. Lines of text say what is where (the number of atoms, the cell as
its three edges, and each array's name, type, columns and place), and
the arrays follow, doubles and 32-bit integers in the computer's own
byte order; a trajectory adds a table of where each frame begins.
Frames need not have the same atoms, or the same number of them (a
training set rather than a trajectory). They are stepped through as an
Extended XYZ file's are (`shm:NAME:3`, `:last`, Delete and Insert).
Shared memory stays mapped while it is shown, so the program that made
it can let it go as soon as the first frame has been read; it is
released when something else is loaded. `Atoms/Shared.c` has the
layout, and `atomeye_widget/_arrays.py` writes it (from ASE Atoms, or a
list of them).

**LAMMPS dumps** in text, as `dump atom` and `dump custom` write them,
are read directly and stepped through in the same way: files named
`*.lammpstrj`, `*.lammpsdump`, `*.dump` or `dump.*` (`A dump.melt`,
`A run.lammpstrj:last`). A frame's cell may be orthogonal, tilted
(`xy xz yz`) or general (`abc origin`); the positions are taken from
`x y z`, else `xu yu zu`, `xs ys zs` or `xsu ysu zsu`, as Angstrom
whatever the units of the run. Atoms are put in the order of their
`id`s, which LAMMPS does not keep from frame to frame unless told to.
The element of each atom is its `element` column where there is one.
Otherwise name the types in the environment:

    ATOMEYE_LAMMPS_TYPES="Fe Cr" A dump.alloy    # type 1 Fe, type 2 Cr

or the elements are those of nearest mass to a `mass` column, or type t
is shown as element t (type 1 as H), which is said. Every other column
is an auxiliary property to colour by, with `c_stress[1]` named
`c_stress_1`. Binary, YAML and gzipped dumps (`dump custom/gz`) are
not read this way: unpack a gzipped one first (the browser app does
that itself), and use ASE (below) or `dump netcdf` for the others.

**Anything else that ASE reads** is shown by having ASE write it out
again as Extended XYZ while you look:

    A ase:OUTCAR                      # a format ASE tells by itself
    A ase+lammps-data:data.lmp
    A md.traj                         # ASE's own trajectories need no prefix
    load_config ase:vasprun.xml:20

The viewer runs Python (`python3`, or the one named by the environment
variable `ATOMEYE_PYTHON`; from the `atomeye` Python package, and from
the `atomeye` command when the environment it was installed into has
ASE, the Python of that environment), which reads the file a frame at a time and adds each to a
temporary Extended XYZ file. The first frame is on show as soon as it
has been written, and the others can be stepped to as they arrive;
asking for one that has not been reached yet (`:last`, say) waits for
it. `reload_config` converts the file again if it has changed, and the
conversion stops when the viewer is quit. That Python needs `ase`, and
should have `ase-extxyz` (`pip install ase ase-extxyz`): frames are then
written by the same library that reads them here, to the letter of the
Extended XYZ specification. Without it ASE's own writer is used, and the
viewer says so. Only for files on this computer, and not in the browser.
On Windows the whole file is converted before the first frame is shown.

A trajectory may also be **a file for each frame**, with numbers in the
names (`md_0001.xyz`, `md_0002.xyz`, ...): the same keys and commands
then step from file to file, as they do for CFG and PDB files. That is
what happens when the file on show has one frame and there are others
named like it; a file of several frames is stepped through by its
frames whatever it is called.

Such files can be kept in **one `.zip` archive**, which is then opened
like a trajectory (`A run.zip`, `load_config run.zip:45`,
`run.zip:last`). Its frames are the `.xyz` and `.extxyz` files in it, in
the order of their names with numbers read as numbers (`md_9.xyz`
before `md_10.xyz`), and one frame is read of each. Unlike one long
Extended XYZ file, an archive says where each of its files is, so any
frame is reached at once without the file having to be read through
first, and each is compressed. Only the frames looked at are unpacked,
into a temporary copy. An archive on another computer
(`A cluster:run.zip`) is read through `ssh` in the same way: its list,
then each file as it is packed when you come to it, so that what is
sent is compressed and nothing has to be installed there. Not in the
browser.

    zip -r run.zip run/        # or: python -m zipfile -c run.zip run/

While a frame is looked at, the frames that further steps of the same
size would show are read and made ready in the background, and frames
that have been shown are kept, so that stepping on, and back again,
does not wait for a large configuration to be read each time. As many
frames are kept as fit in a quarter of the memory that is free when the
file is opened, and 2 GB at most; `ATOMEYE_FRAME_CACHE_MB` in the
environment sets another limit in megabytes (`0` keeps none but the one
frame ahead). A file that is written to again is read afresh.

### Arrows: `draw_arrows`

Draws a vector field, such as forces or displacements:

    draw_arrows off | number|name [scale factor] [head height] [head width] [up vector]

- `number|name`: the first of three consecutive auxiliary properties.
  For properties from an XYZ file the trailing number can be left out:
  `draw_arrows force`.
- `scale factor`: multiplies the arrow length; 0, the default, scales
  automatically.
- `head height`, `head width`: as fractions of the arrow length
  (defaults 0.1 and 0.05).
- `up vector`: arrow heads are drawn in the plane of the arrow and this
  vector (default 0 1 0).

`set n->arrow_overlay 1` keeps earlier arrows when more are drawn, to
show several fields at once.

### Colouring by a named property

`aux_property_coloring` takes the name of a property as well as its
number: `aux_property_coloring velocities0`.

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

As soon as a patch defines bonds, they replace the bonds AtomEye works
out from the neighbour list, until a patch without bonds is loaded or
the cutoffs are changed with `rcut_patch`. They follow the atoms from
frame to frame. `change_atom_r_ratio` and `change_bond_radius` scale the
radii that are there, so radii set by a patch keep their proportions.

### Typing in colour thresholds

`typein_auxiliary_threshold [lower upper]` (Shift-T when colouring by a
property) sets both thresholds of the colour scale at once, asking for
them if they are not given. Thresholds set by hand stay fixed when other
configurations are loaded, until they are reset (Ctrl-R) or another
property is chosen.

(Patch files with bonds and typed-in thresholds come from the later
version of AtomEye 3 preserved in
[ray-shan/atomeye3-mac-m1](https://github.com/ray-shan/atomeye3-mac-m1).)

### Remote files and `watch`

`A host:path`, `A https://...`, the `watch` command and drag and drop
(see [Using the viewer](#using-the-viewer)). Nothing is linked in for
the first two: they run the `ssh` and `curl` programs of the computer.

### Large configurations turn at the speed of a small one

Of a large configuration nearly all atoms are behind others, yet each
took its time in every picture: of a million atoms in a cube, about a
hundredth can be seen. While the view of 20,000 atoms or more is moved
(dragged, zoomed with the wheel, turned or shifted by key or command) it
is drawn from the atoms known to be seen from somewhere: those of the
whole pictures so far, and of looks from five other sides, which the
viewer takes when it has nothing else to do. The whole picture is drawn
again when the button is let go, or a third of a second after the view
has come to rest. A draft can lack atoms that the turn has just
uncovered; `draft off` has every picture whole.

`tools/bench_frames.py` measures the pictures a second of a dragged
view in an X11 window and in a terminal. On a 32-core machine with the
viewer on eight threads, with 95% of the pictures coming within the
time in brackets (the terminal draws the two smallest with bonds, the
window does not):

| atoms | X11 window | `--tty=blocks` | `--tty=kitty` |
| --- | --- | --- | --- |
| 1,024 | 51 (20 ms) | 39 (26 ms) | 44 (25 ms) |
| 8,192 | 44 (23 ms) | 25 (49 ms) | 28 (41 ms) |
| 54,000 | 58 (19 ms) | 62 (22 ms) | 49 (31 ms) |
| 432,000 | 48 (23 ms) | 49 (21 ms) | 64 (27 ms) |
| 1,024,000 | 40 (27 ms) | 39 (26 ms) | 64 (28 ms) |

The viewer uses as many threads as OpenMP gives it, which is one where
`OMP_NUM_THREADS=1` is set for the sake of other programs. The
environment variable `ATOMEYE_THREADS` sets the number for the viewer
alone; eight is as many as it gains from. Bonds gain most: a picture of
8,192 atoms with their bonds takes 92 ms on one thread and 26 ms on
eight.

### The picture as a stream: `stream` and `event`

For showing a viewer that runs on another machine without sending the
atoms: the offscreen viewer writes each picture it draws to a file or a
pipe, and takes mouse and key events as commands. A picture costs the
same whatever the number of atoms.

    stream /tmp/pictures jpg=80     # raw, jpg, jpg=<quality> or png
    event mouse 1 100 100 1 1 0     # left button pressed at (100, 100)
    event mouse 0 140 110 1 1 0     # dragged: the view turns
    event mouse 2 140 110 1 0 0     # released
    event wheel 100 100 1 0
    event key Tab 0                 # by name, or the X key symbol's number
    stream now png                  # the picture as it is, losing nothing
    stream off

The file receives records, each a line and, for a picture, its bytes:
`F <format> <width> <height> <bytes>`; `N` when an event changed nothing;
and `P <question><tab><default>` when a key needs an argument, which the
viewer then waits for as a line `answer ...` where its commands come
from. The arguments of `event` are those of a web page's events (buttons
held: 1 left, 2 right, 4 middle; modifiers: 1 Shift, 2 Control, 4 Alt,
8 Meta, 16 Caps Lock), with an optional time in milliseconds at the end,
by which a double click is told.

### Smaller additions

- `xtal_origin_half` (Shift-Z) centres the cell on fractional coordinates
  (0.5, 0.5, 0.5), for cells with coordinates in 0 to 1 rather than the
  -0.5 to 0.5 that AtomEye expects.
- Cells smaller than twice the bond cutoff: `n->small_cell_err_handler`
  chooses between quitting (0), replicating the cell (1) and carrying on
  without some bonds (2, the default) when a configuration is loaded.
  `toggle_small_cell_mode` switches between the last two and reloads;
  `A -small-cell=quit|multiply|nocheck` sets it from the command line.
- `rcut_patch 2.4 absolute` sets a bond cutoff to a value instead of
  changing it by an amount:

      rcut_patch start Si Si
      rcut_patch 2.4 absolute
      rcut_patch finish

- `toggle_help` (`?` or F1) shows the keyboard shortcuts.
- Captures (`capture_png`, `capture_jpg`, `capture_eps`) work offscreen,
  at any size.

## Platform notes

- **Terminal:** commands and messages use the terminal the viewer was
  started from. The X11 build may open an xterm for them, as the
  original did, when it cannot tell which terminal it was started from.
- **SDL3:** one window per viewer, so `clone` and `new` are not
  available; start another viewer. Windows are not scaled for HiDPI
  displays.
- **macOS:** in-process `AtomEyeViewer` windows cannot be opened with
  SDL (use `AtomEyeProcess`, the ASE plugin or `nowindow=True`), and
  only one in-process viewer per Python session works.
- **Windows:** `pip install atomeye` gives the `atomeye` command,
  `AtomEyeProcess` and the ASE plugin, but no extension module, so no
  in-process `AtomEyeViewer`. No line editing at the prompt, and no
  commands over a network port (`-listen`, `-c`).
- **Browser:** one view per widget; `close`, `quit`, `clone` and `new`
  are refused.

## Credits and licence

AtomEye was designed and written by Ju Li: the viewer, its software
renderer (the AX library) and the libraries under them. Please cite

> J. Li, "AtomEye: an efficient atomistic configuration viewer",
> Modelling Simul. Mater. Sci. Eng. 11 (2003) 173,
> [doi:10.1088/0965-0393/11/2/305](https://doi.org/10.1088/0965-0393/11/2/305)

if you use AtomEye in published work. The scripting interface (typed
commands, scripts, key bindings) and the parallel rendering of AtomEye 3
are by Futoshi Shimizu (2004-2005). Their manuals are in `doc/`, and the
original distribution is at <http://li.mit.edu/Archive/Graphics/A/>.

The Extended XYZ and Python support and the ports to current systems
and to the browser are by James Kermode, with contributions from
others; see the commit history.

AtomEye is distributed under the MIT licence, with the permission of
Ju Li, given also on behalf of Futoshi Shimizu:
see [`LICENSE`](LICENSE), which also lists the parts with terms of their
own. The bundled [extxyz](https://github.com/libAtoms/extxyz) library is
MIT licensed too, and the font of the keyboard shortcuts list is the
public domain X11 "fixed" font. The `Notes` and `Bugs` directories are
reference material from the original source, not part of the program and
not covered by the licence.
