# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

A modernised fork of Ju Li's AtomEye 3 atomistic viewer: C (pre-C99 in places) with its own software renderer, built with Meson. One set of C sources produces the terminal-driven viewer `A`, a Python extension, and a WebAssembly module for the browser. `README.md` is the user manual (commands, file formats, platform limits); `wasm/README.md` covers the browser build.

## Build and test

The `extxyz` directory is a git submodule (`git submodule update --init --recursive`). Without it, PCRE2, or Python's `pyleri`, `-Dextxyz=auto` silently drops Extended XYZ support and most tests then skip (exit 77) — use `-Dextxyz=enabled` to make a missing piece an error.

```sh
meson setup build -Dwindow_system=none -Dextxyz=enabled   # or x11 (default), sdl3
meson compile -C build                                    # build/A
meson test -C build --print-errorlogs
meson test -C build smoke                                 # one test: smoke, help, remote, usr, regress, terminal, window, ase, process
```

- Build directories match `/build*/` in `.gitignore`; keep one per configuration (`build-sdl3`, `build-wasm`, …).
- `-Dpython=enabled` (needs numpy) adds the `_atomeye` extension and the `ase` and `process` tests (`-Dpython_extension=false` leaves the extension out: the Windows wheel, built with MinGW-w64 by the `windows` job of `wheels.yml`, is the viewer program and its DLLs only, tagged `py3-none-win_amd64`). `pip install .` does the same via meson-python; pass options as `-Csetup-args=-Dwindow_system=sdl3`.
- Which tests exist depends on the configuration: `window` only with `sdl3`, `terminal` only with extxyz and not on Windows, `ase`/`process` only with Python. CI asserts the exact count of passing tests per matrix entry (`tests:` in `.github/workflows/build.yml`), so adding a test means updating those numbers.
- Tests are shell or Python scripts that take the viewer path as an argument, so they can be run directly: `tests/smoke.sh build/A extxyz`, `ATOMEYE_BINARY=build/A PYTHONPATH=Python python tests/test_process.py`. All render offscreen (`-nowindow`, or SDL's dummy video driver) and need no display. `tests/test_process_window.py` opens real windows and is run by CI under `xvfb-run` only.
- `tests/regress.py NEW [REF]` runs a corpus of command scripts (`CASES` in that file) through the viewer. With a second viewer built from another commit it requires the same pictures, byte for byte, and the same printed output: the check for a change that should not alter behaviour. The `regress` job of `build.yml` does this against a pull request's base commit (the label `changes-output` on the pull request says the difference is meant), and runs the corpus under the address, undefined-behaviour and thread sanitizers. Add a case when adding a command.

WebAssembly (needs an activated Emscripten SDK, Node with `npx`):

```sh
wasm/build.sh                         # build-wasm/atomeye-core.mjs + wasm/python/atomeye_widget/static/widget.js
node wasm/test.mjs build-wasm [outdir]
python wasm/compare_frames.py build-native/A outdir/frame-400x300.rgba   # must match the native viewer pixel for pixel
python wasm/test_browser.py build-wasm                                   # headless Chrome via playwright
cd wasm/python/tests && python -m pytest -v .                            # the widget package, after pip install wasm/python
```

The page tests (`test_app.py`, `test_viewer_page.py`, `test_serve.py`, `test_site.py`) run against the assembled `site/` directory; the "Export the marimo demo" step of `.github/workflows/wasm.yml` is the recipe for assembling it.

## Architecture

### Layered libraries, one static core

Ju Li's libraries, lowest first: `Timer`, `IO`, `Scalar`, `VecMat`, `VecMat3`, `Atoms` (configurations, neighbour lists, file readers, including `Atoms/Extxyz.c`), `AX` (windows, pixels, scan conversion, 3D primitives). Each directory's `meson.build` only lists sources; the top-level `meson.build` compiles them all into `atomeyecore` and links `A3/` (the viewer proper) against it. Headers are included across directories by bare name (`<IOlib.h>`, `"Atoms.h"`).

These directories contain many files that are *not* built (old drivers, `Notes/`, `Bugs/`, `*.c.old`, `A3/p3dp*.c`, `Atoms/Phonon`, …). Only what a `meson.build` lists is compiled — check there before editing a file.

`c_std=gnu99` is pinned because the code typedefs its own `bool` (a keyword in C23). Warnings are off (`warning_level=0`).

### Window backends: Xlib vocabulary everywhere

The viewer was written directly against Xlib and still is: event loops read `XEvent`s, key bindings are X keysyms. `-Dwindow_system` defines one of `AX_BACKEND_X11|SDL3|NONE|WASM`. For the non-X11 ones, `AX/AXcompat.h` supplies the subset of Xlib types, events and calls the code uses, `AX/AXcompat.c` implements them over a small `AXB_*` backend interface, and `AXsdl.c`, `AXnone.c`, `AXwasm.c` implement that interface (each file compiles to nothing unless its backend is selected). A `Display` is one backend window; `NULL` means offscreen. New code in `A3/` should keep using the Xlib names; a new Xlib call needs adding to AXcompat.

### `A3/cui.c`: commands, keys and the event loop

Almost all behaviour is reachable as a named command. `atomeye_commands[]` maps a name to a `proc_*(iw, instr, outstr)` function with a default argument string (`CUI_ARG_REQUIRED` makes it prompt when triggered from a key); `gui_key_table[]` binds keysym + modifier combinations to those commands. Typed input, `-f=` scripts, `~/.A`, the Python pipe and the browser all go through `cui_run_command()`. Adding a feature generally means adding a `proc_` function and a table entry, then optionally a key.

The keyboard shortcuts overlay is maintained by hand in two places that follow the key table: `A3/help.c` (native, drawn with the bitmap font in `A3/help_font.h`, generated by `tools/gen_help_font.py`) and `wasm/atomeye.js` (browser). Change a default binding and both need updating.

`A3/remote.c` handles `host:path` and URLs by running the system's `ssh` and `curl`, and `watch`. An Extended XYZ file through ssh of 4 MB or more (`ATOMEYE_REMOTE_FRAMES_MB`) is not copied whole: one `ssh -C` stays connected to a shell loop at the other end (`remote_frames_loop`: `wc`, `stat`, `tail`, `head`, `awk`) that says where the frames start and sends single frames, which are appended to a local copy as they come. `Atoms/Extxyz.c` asks through the `Config_extxyz_partial*` hooks for the index and for each frame before reading it, and is told where in the copy the frame is, so everything after that (the frame cache, building ahead, limited to two frames for such a file) is unchanged. The ssh channel is not built on Windows (`REMOTE_SSH_FRAMES`), where the whole file is copied. A local `.zip` of single-frame `.xyz` files is shown through the same hooks on every platform (`REMOTE_ZIP`): its central directory gives the index and a member is inflated with zlib onto the end of the copy when asked for. The archive's bytes come from a local file or, for `host:run.zip`, as byte ranges through the ssh channel (`remote_zip_read()`), so a remote archive needs no `unzip` there. A NetCDF trajectory in the AMBER convention (`.nc`, `Atoms/Netcdf.c`, which reads the classic formats itself and links no library) is a trajectory to the same machinery: `Config_extxyz_name_end()` accepts the name, the index is worked out from the header (all records are one size), `Config_extxyz_load_at()` hands the frame to `Config_netcdf_load_at()`, and every read goes through `nc_bytes()`, which for a file through ssh asks the fetch hook for just that range (the header, the per-file variables, one record), so the frame cache, building ahead and per-frame fetch apply unchanged. A NetCDF-4 file is HDF5 and is read, where the build has HDF5 (`-Dhdf5`, `HAVE_HDF5`; not netcdf-c), by the same file: `nc_h5_open()` fills the same table of variables from the datasets of the root group, frame k is "at offset" k, and HDF5 reads through a driver of ours (`nc_h5_class`, checked against HDF5 1.10, 1.14 and 2.3) whose `read` asks the fetch hook for 256 KiB blocks, so per-frame fetch works there too. HDF5 is not asked by two threads at once (`nc_h5_lock`, held from open to `nc_close()`, which is why errors there go through `NC_PE`). Released binaries link a static HDF5 built by `tools/build_hdf5.sh`, whose licence is `LICENSES/HDF5.txt`. `tests/make_nc.py` writes classic files for the tests without a library; `tests/nc4.nc` is a NetCDF-4 file kept in the repository (made by `tests/make_nc4.py`). `ase:file`, `ase+format:file` and `*.traj` (`REMOTE_ASE`, checked first in `Remote_localize()` because `ase:x` would otherwise be a host) run `python3` (or `ATOMEYE_PYTHON`) on a script kept as a string in `A3/remote.c`, which reads with `ase.io.iread` and appends each frame to the copy with `format='cextxyz'` (the ase-extxyz plugin; ASE's `extxyz` if it is missing), printing `F <size>` after each. The same three hooks answer from those lines, so the first frame shows while the rest are converted; `remote_frames_index()` waits for a frame not yet written with the lock released (`poll`), looking the entry up again afterwards. On Windows the conversion is run to its end first (`remote_ase_whole()`). A single-frame `.xyz` with numbered siblings is stepped file to file like CFG (`config_steps_frames()` in `A3/cui.c`).

### Three ways the same sources are driven

- **Standalone `A`** (`-DUSE_CUI`): terminal prompt plus window, or `-nowindow` offscreen.
- **Library mode** (`-DATOMEYE_LIB`, built only with `-Dpython=enabled`): the same sources recompiled with the C API in `A3/atomeyelib.h`, wrapped by `Python/atomeyemodule.c` as `_atomeye`. `Python/atomeye/__init__.py` offers `AtomEyeViewer` (in-process, on a thread, via `_atomeye`) and `AtomEyeProcess` (runs the `A` binary and talks over a pipe; this is what the ASE plugin uses and needs no extension module). With Python enabled, `A` is installed *inside* the package as `atomeye/bin/A` so wheel repair tools bundle its libraries.
- **WebAssembly** (`AX_BACKEND_WASM`): a browser cannot run the endless event loop, so `main()` returns after loading the first configuration and the page drives the viewer through exported `atomeye_wasm_*` functions — `step`/`command` in `A3/cui.c`, input and framebuffer access in `AX/AXwasm.c`. `wasm/atomeye.js` (`createViewer`) connects those to a canvas; `wasm/widget.js` is the anywidget front end, bundled by esbuild into the separate pure-Python package `wasm/python` (`atomeye-widget`); `wasm/app/` is the installable full-screen tablet application, and `tools/atomeye-serve` serves it alongside a directory of files. In the browser a file is bytes written to Emscripten's in-memory filesystem: `viewer.append()` adds to the one on show, which is how the application shows an Extended XYZ file from a URL while the rest of it arrives (`arrive()` in `wasm/app/index.html`, counting whole frames with `frameCounter()`), and `viewer.frames` asks the reader how many frames it found (`atomeye_wasm_frames()`), which is how a NetCDF trajectory gets its slider. A format the viewer does not read is converted in the page by ASE under Pyodide, fetched from a CDN when first needed (`withAse()`).

The configuration on show and everything worked out from it at load (cell, coordinates, chemical table, neighbour list, balls and cylinders, geometric measures) is one `Frame` (`A3/A.h`), reached through the global pointer `frame`: `frame->np`, `frame->H`, `frame->s`, `frame->N`, `frame->B`. `Config_of(f)` passes a frame to the `Atoms/` functions that take `Alib_Declare_Config`. Its auxiliary properties are `frame->aux`; the names `CONFIG_auxiliary[]`, `CONFIG_num_auxiliary` and so on (`Atoms/Atoms.h`) are views into the set `CONFIG_aux` stands for: the frame on show's (`CONFIG_aux_shared`, kept there by `frame_show()`), unless the thread has pointed its own `CONFIG_aux_mine` at another. Code inside `#ifdef USE_P3D`, which is not built, still uses the old global names.

A load is `frame_read()` then `config_build()` (`A3/load.c`); what the second works out is `frame_build()`, which uses nothing but the frame and a `BuildSettings` copy of the settings it depends on (cutoff patches, which measures are on) and prints only to the streams it is given. That is what lets the frames of an Extended XYZ file be built into `Frame`s of their own and kept (`kept` in `A3/load.c`, as many as fit `ATOMEYE_FRAME_CACHE_MB` or a quarter of free memory): one thread builds those that steps like the last would show next, nearest first, while the present one is looked at (one thread because the neighbour list already uses every core), and a load of a kept frame puts a *copy* of it on show (`frame_show_kept()`) and prints then what building it would have printed. A kept frame is never changed, so commands are free to change the frame on show; the kept frames are all of one file and one `BuildSettings`, and are forgotten when either changes (the reader notices a rewritten file by size and modification time). A pointer added to `Frame` or filled in a `Neighborlist` needs copying in `frame_show_kept()` and counting in `frame_bytes()`. Anything new that a load depends on belongs in `BuildSettings`, and code the build reaches must not keep scratch data in `static` variables (`static __thread` if it must) or call `pe()` expecting the program to end: on that thread `pe()` gives the frame up (`pe_catch`) and the load that follows reads it again and reports the error.

The cylinders of the bonds (`frame->C`) are made from the neighbour list only when a window is about to draw them (`bonds_ensure()` in `paint_scene()`), not at each load: while `frame->bonds_due` is set they are those of an earlier configuration. Code that reads or changes a cylinder outside the two update functions (`bond_xtal_origin_update()`, `bond_atom_color_update()`) calls `bonds_ensure(iw)` first.

Every window of the standalone viewer and of library mode is a thread running `thread_start()` (`A3/A.c`), and they all show the one configuration. A window's thread holds the viewer's lock (`viewer_lock()` in `A3/A.c`) except while it waits for an event, a command or a timeout, so code reached from the event loop needs no locking of its own; a new place where a window's thread blocks should give the lock up around the wait, and a thread that ends must use `viewer_thread_exit()`.

Code shared by all three is guarded with `#ifdef ATOMEYE_LIB` / `AX_BACKEND_*` inside the same files (mostly `A3/cui.c` and `A3/A.c`) rather than split out, so a change there should be checked against each mode.

## Conventions worth knowing

- `.gitattributes` forces LF everywhere (test data and shell scripts must survive Windows checkouts); `*.cmd` is CRLF.
- Versions live in two places that must agree (CI checks it): `meson.build` (`atomeye`; the Python package version is derived from it) and `__version__` in `wasm/python/atomeye_widget/__init__.py` (`atomeye-widget`). One `v*` tag releases both to PyPI.
- Releases are made by pushing a `v*` tag: the `build`, `wheels` and `wasm` workflows each attach their artifacts with `.github/release.sh` (a letter after the number, e.g. `v3.1.0a3`, makes it a pre-release), using `.github/release-notes.md` as the notes, and the `pypi` job of the `wheels` workflow publishes the wheels and sdist on PyPI as `atomeye` by trusted publishing (a version can be uploaded only once). The `wasm` workflow also publishes GitHub Pages from master.
- Line editing defaults to libedit rather than GNU readline so that no GPL library ends up in redistributed binaries.
- The code is MIT licensed (`LICENSE`). Do not add code adapted from GPL/LGPL sources or Numerical Recipes; the sorting routines were rewritten (`Scalar/IndexSort.h`) for that reason. `Notes`, `Bugs` and `*.old` are `export-ignore`d and so absent from the sdist.
