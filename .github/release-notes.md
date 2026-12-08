AtomEye is by Ju Li, with the scripting interface of AtomEye 3 by Futoshi
Shimizu; with their permission it is now distributed under the MIT
licence. The viewer with its Python module and the notebook widget are
also on PyPI: `pip install atomeye` and `pip install atomeye-widget`.

New in 3.4.0:

- **A security fix: a gzip, bzip2 or compress file whose name has a `;`
  or `$(` in it no longer runs a command.** Such files were unpacked
  through the shell; the program is now run without one. Buffer
  overruns with long command arguments and script paths are fixed too.
- **LAMMPS text dumps are read directly** (`*.lammpstrj`, `*.dump`,
  `dump.*`): orthogonal and tilted cells, scaled or unwrapped
  positions, atoms put in the order of their ids, elements from an
  `element` column, a `mass` column or `ATOMEYE_LAMMPS_TYPES="Fe Cr"`,
  and every other column to colour by. In the browser too.
- **Numbers from Python without loading the atoms again**:
  `set_property(name, values)` and `set_positions(positions)` on both
  Python viewers and on the notebook widget. A new property of a
  million atoms takes 0.02 s where it took 17 s.
  `aux_property_coloring()` takes per-atom values again.
- **`AtomEyeProcess` (and so `view(atoms, viewer="atomeye")`) gets
  atoms through shared memory, not a text file**: a million atoms open
  in 1.8 s instead of 10 s, with the numbers exactly as they are. A
  list of `Atoms` is a trajectory there too, and its frames may differ
  in their atoms (a training set).
- **The notebook widget is sent ASE `Atoms` as numbers, not text**: 10
  frames of 100,000 atoms are ready in 0.03 s instead of 2.9 s and open
  twice as fast.
- **AtomEye arrays** (`NAME.aeb`, or `shm:NAME`): the layout all of this
  uses, which the viewer opens like any other file (`Atoms/Shared.c`).
- Viewers of more than 50,000 atoms start with bonds off
  (`toggle_bond_mode` turns them on): with them, each picture of a
  million atoms took seconds.
- An in-process viewer no longer crashes Python 3.14 when a script ends
  straight after `show()`.

New in 3.3.4:

- **`pip install atomeye` / `uv tool install atomeye` with Python
  3.15**, which had no wheel and fell back to building from source:
  there are now wheels for 3.15, and for any newer Python a wheel of
  the viewer without the in-process `AtomEyeViewer` (as on Windows),
  so that a new Python never means a build from source.
- **Building from source with X11 no longer needs libXpm**, which only
  gives the window its icon (it is often missing on macOS).

New in 3.3.3:

- **`atomeye --tty` in a terminal that does not read UTF-8** (a locale
  such as `LANG=en_GB`, as on a Raspberry Pi, where every half block
  was an â): the terminal is asked whether it reads UTF-8, then asked
  to, and failing that gets a coarser picture of one colour a cell.

New in 3.3.2:

- **`atomeye --tty` where there is no dragging** (Blink Shell on iOS,
  where a swipe is the scroll wheel): the backslash makes swipes turn
  the view, and again makes them move in and out as before.
  `ATOMEYE_TTY_SWIPE=1` starts that way.

New in 3.3.1:

- **Faster where it was sluggish.** Dragging a large configuration no
  longer stutters: the whole picture is drawn when the view rests, not
  every so often in between, and drafts are drawn from 20,000 atoms up.
  In a terminal, kitty pictures are sent as deflated pixels in place of
  a PNG each (2 a second became 50 to 65), and half blocks are made
  several times faster. `tools/bench_frames.py` measures it.
- **Bonds use every core**: a picture of 8,192 atoms with bonds takes
  26 ms on eight threads where it took 92 ms on any number.
  `ATOMEYE_THREADS` sets the viewer's number of threads where
  `OMP_NUM_THREADS` is 1 for the sake of other programs.
- **`atomeye --tty`**: `ase:file` is read with ASE, as by the viewer;
  Alt-drag does what Shift-drag does in a window (terminals keep Shift
  for selecting text); the backtick closes the command line and puts
  away what was written over the picture, which now clears properly;
  the first view fits a wide terminal; no flashes of blank in kitty.
- **`atomeye --serve`** lists files that ASE reads and draws them as
  pictures too.
- **Fixed**: `u` (the upright view) jumped nearer or further; it now
  keeps its distance.

New in 3.3:

- **A view drawn where the file is, shown where you are.** For a large
  file at the far end of a slow line: `atomeye --serve ~/runs` on the
  computer that has it, and the **as pictures** link in the browser. Only
  pictures cross the network, the same size whatever the number of
  atoms: H.264 video while the view moves if that computer has `ffmpeg`
  (about 12 kB a picture for 54,000 atoms at 800x600, JPEG at 97 kB
  otherwise), then a still that loses nothing. Mouse, touch, keys, the
  frame slider and the console work as before. Needs `pip install
  atomeye` there; not on Windows.
- **In a text terminal**: `atomeye --tty file.xyz` draws the view in the
  terminal you are in, an ssh session say, turned with the mouse. Half
  blocks anywhere (tmux too); the picture itself in kitty, Ghostty,
  WezTerm and iTerm2. The backtick asks for a command, with Tab to
  complete it, and answers of several lines are shown over the picture.
  Not on Windows.
- **Large configurations turn at the speed of small ones.** While the
  view of 100,000 atoms or more is dragged, zoomed with the wheel or
  moved by key, it is drawn from the atoms that can be seen from
  somewhere, and whole again at rest: a step with a million atoms takes
  16 ms in place of 175 ms. `draft off` has every picture whole.
- **Tab completes commands** in the console of the browser application,
  which the backtick opens and closes.
- **Fixed**: a cloned window closed with `q` stayed on the screen until
  the last window was closed (X11); a configuration whose cell is too
  small for its atoms never finished loading, and now says so.
- **`stream` and `event`**, the commands under both: the offscreen
  viewer writes each picture it draws to a pipe and takes mouse and key
  events as commands.
- **A trajectory at a web address** is fetched in parts where the server
  allows it (NetCDF and `.zip`: only the frames looked at), and through
  ssh a frame at a time on Windows too.
- **In the browser**: NetCDF trajectories (classic formats) with their
  frames; anything else ASE reads, converted in the page (Pyodide,
  fetched when first needed); and an Extended XYZ file from a URL shows
  as soon as its first frame has arrived.
- **`uv tool install "atomeye[ase]"`** (or pipx): `atomeye ase:file` now
  uses the ASE installed with it. In 3.2.0 it used the `python3` of the
  `PATH`, which usually has none.

New in 3.2:

- **Trajectories step at once.** The frames of an Extended XYZ file that
  have been shown are kept, and those a step would show next are built
  ahead on another thread (`ATOMEYE_FRAME_CACHE_MB` sets how much memory
  that may use).
- **Large configurations** load and draw faster: a million atoms to the
  first picture in about half the time, and a frame with bonds in a ninth
  of it.
- **A trajectory on another computer** (`host:run.xyz`, 4 MB or more) is
  fetched through ssh a frame at a time, not copied whole (not on
  Windows).
- **Numbered `.xyz` files** are stepped through file to file, and a `.zip`
  of them is a trajectory, also through ssh.
- **NetCDF trajectories** in the AMBER convention (`.nc`) are read again,
  a frame at a time, through ssh too: the classic formats everywhere, and
  NetCDF-4 in the downloads and wheels here (HDF5 is linked in; its
  licence is included).
- **Anything ASE reads**: `ase:file`, `ase+format:file` or a `.traj` is
  converted by the `ase` of your `python3` while the first frames are
  already on show.

| You want | Download | Then |
| --- | --- | --- |
| The viewer on Linux | `atomeye-linux-x86_64.tar.gz` or `atomeye-linux-aarch64.tar.gz` | unpack; `./A example.xyz`. Needs glibc 2.28 or later and the X11 libraries. |
| The viewer on Linux with Wayland, without X11 | `atomeye-linux-sdl3-x86_64.tar.gz` or `atomeye-linux-sdl3-aarch64.tar.gz` | unpack; `./A example.xyz`. Needs glibc 2.28 or later. Uses Wayland if there is a Wayland session, otherwise X11. |
| The viewer on Windows | `atomeye-windows-x86_64.zip` | unpack; in a terminal in that folder, `A.exe example.xyz`. `atomeye-register.cmd` adds it to "Open with". |
| The viewer on macOS (Apple silicon), as an application | `AtomEye-macos-arm64.zip` | unpack; right-click, "Open" the first time (it is not notarised). Double-click a configuration and choose AtomEye, or drop one on the window. Keys only (`?` lists them); for the prompt, run `AtomEye.app/Contents/MacOS/A file.xyz` in a terminal. |
| The viewer and Python module on Linux, macOS (Apple silicon) or Windows | `pip install atomeye`, or the `atomeye-…whl` for your Python version and platform (one `py3-none-win_amd64` wheel for Windows) | `atomeye file.xyz`, or from Python `ase.visualize.view(atoms, viewer="atomeye")` |
| The notebook widget (marimo, Jupyter; any platform) | `pip install atomeye-widget`, or `atomeye_widget-…-py3-none-any.whl` | `from atomeye_widget import AtomEyeWidget` |
| The viewer for a web page | `atomeye-core.mjs` | see `wasm/README.md` |

The viewer also runs in the browser, with nothing to install:
<https://jameskermode.github.io/AtomEye/app/> (full screen, made for
touch; on an iPad or Android tablet, "Add to Home Screen" installs it)
and <https://jameskermode.github.io/AtomEye/> (in a marimo notebook, with
ASE).

Mouse and keys: drag to rotate, Shift-drag to translate, wheel or right-drag
to move in and out, right-click an atom for information; `b` bonds,
`k` coordination colouring, `Delete`/`Insert` next/previous frame, `?`
for the full list.

Known gaps: on Windows the wheel has the viewer program only (no
in-process `AtomEyeViewer`), and there is no line editing at the prompt
or `-listen`/`-c`; on macOS only one in-process viewer per
Python session (the default subprocess viewer has no such limit); the
macOS wheel is for the macOS version of the build machine or later.
Please report problems at <https://github.com/jameskermode/AtomEye/issues>.
