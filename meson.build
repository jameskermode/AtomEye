project('atomeye', 'c',
  version: '3.3.5',
  meson_version: '>=1.1.0',
  default_options: [
    # The code predates C99 in places and typedefs its own `bool`, which is
    # a keyword in C23 (the default from GCC 15), so pin the standard.
    'c_std=gnu99',
    'buildtype=release',
    'warning_level=0',
  ],
)

cc = meson.get_compiler('c')
fs = import('fs')

# ---------------------------------------------------------------- dependencies

is_wasm = host_machine.system() == 'emscripten'
if is_wasm
  # Emscripten builds its own ports of these on demand. No threads: a
  # threaded module needs cross-origin isolation, which notebooks lack.
  port_args = ['-sUSE_ZLIB=1', '-sUSE_LIBPNG=1', '-sUSE_LIBJPEG=1']
  deps = [declare_dependency(compile_args: port_args, link_args: port_args)]
  have_openmp = false
else
  deps = [
    dependency('threads'),
    cc.find_library('m', required: false),
    # shm_open, for set_aux and set_positions (in libc from glibc 2.34)
    cc.find_library('rt', required: false),
    dependency('libpng'),
    dependency('libjpeg'),
    dependency('zlib'),
  ]
  # OpenMP, where the compiler has it, for the loops over all atoms that
  # take the time with large configurations (the neighbour list)
  openmp_dep = dependency('openmp', language: 'c', required: get_option('openmp'))
  # (a compiler can accept -fopenmp without its library being installed,
  # as GCC of MSYS2 does without the libgomp package)
  have_openmp = openmp_dep.found() and cc.links('''
    #include <omp.h>
    int main(void) { return omp_get_max_threads() > 0 ? 0 : 1; }
    ''', dependencies: openmp_dep, name: 'OpenMP program links')
  if get_option('openmp').enabled() and not have_openmp
    error('OpenMP was asked for but a program using it does not link')
  endif
  if have_openmp
    deps += openmp_dep
  endif
endif

# GSL is only used by the spline routines in Scalar, which the viewer does
# not call, so only its headers matter and it can be left out altogether.
gsl_dep = dependency('gsl', required: get_option('gsl'))
if gsl_dep.found()
  deps += gsl_dep.partial_dependency(compile_args: true, includes: true)
  add_project_arguments('-DHAVE_GSL', language: 'c')
endif

# Window system backend; see AX/AX.h and AX/AXcompat.h
backend = get_option('window_system')
if backend == 'x11'
  deps += [dependency('x11'), dependency('xext')]
  backend_args = ['-DAX_BACKEND_X11']
  # libXpm only gives the window its icon, so it is not required (it is
  # often missing on macOS, where pip builds from the sdist with x11)
  xpm_dep = dependency('xpm', required: false)
  if xpm_dep.found()
    deps += xpm_dep
    backend_args += '-DHAVE_XPM'
  endif
elif backend == 'sdl3'
  deps += dependency('sdl3')
  backend_args = ['-DAX_BACKEND_SDL3']
elif backend == 'wasm'
  backend_args = ['-DAX_BACKEND_WASM']
else
  backend_args = ['-DAX_BACKEND_NONE']
endif
add_project_arguments(backend_args, language: 'c')

# Line editing for the command prompt. libedit (BSD licensed, and part of
# macOS) provides the readline interface the code uses; GNU readline is
# GPL, which matters when binaries are redistributed, e.g. in wheels.
line_editor = get_option('line_editor')
if line_editor == 'auto' and host_machine.system() == 'windows'
  # neither library is usually there; lines are read as they are
  line_editor = 'none'
endif
editor_dep = dependency('', required: false)
if line_editor == 'none'
  # plain line input from IO/lineedit.c
  add_project_arguments('-DAX_NO_LINE_EDITOR', language: 'c')
else
  if line_editor != 'readline'
    editor_dep = dependency('libedit', required: false)
    if not editor_dep.found()
      editor_dep = cc.find_library('edit', has_headers: ['editline/readline.h'],
                                   required: line_editor == 'libedit')
    endif
    if editor_dep.found()
      line_editor = 'libedit'
      add_project_arguments('-DHAVE_LIBEDIT', language: 'c')
    endif
  endif
  if not editor_dep.found()
    line_editor = 'readline'
    # Homebrew's readline is keg-only, so point PKG_CONFIG_PATH at
    # $(brew --prefix readline)/lib/pkgconfig there.
    editor_dep = dependency('readline', required: false)
    if not editor_dep.found()
      editor_dep = cc.find_library('readline', has_headers: ['readline/readline.h'])
    endif
  endif
  deps += editor_dep
endif

# LAPACK is used for 3x3 symmetric eigenproblems (and by matrix routines in
# VecMat that the viewer does not call). Without it a built-in routine
# takes over.
lapack_opt = get_option('lapack')
have_lapack = false
if not lapack_opt.disabled()
  if host_machine.system() == 'darwin'
    lapack_deps = [dependency('appleframeworks', modules: ['Accelerate'], required: lapack_opt)]
  else
    lapack_dep = dependency('lapack', required: false)
    if not lapack_dep.found()
      lapack_dep = cc.find_library('lapack', required: lapack_opt)
    endif
    blas_dep = dependency('blas', required: false)
    if not blas_dep.found()
      blas_dep = cc.find_library('blas', required: lapack_opt)
    endif
    lapack_deps = [lapack_dep, blas_dep]
  endif
  have_lapack = true
  foreach d : lapack_deps
    have_lapack = have_lapack and d.found()
  endforeach
  if have_lapack
    deps += lapack_deps
    add_project_arguments('-DHAVE_LAPACK', language: 'c')
  endif
endif

# ---------------------------------------------------- Extended XYZ (optional)
# Built from the libAtoms/extxyz git submodule:
#   git submodule update --init --recursive

extxyz_opt = get_option('extxyz')
have_extxyz = false
if not extxyz_opt.disabled()
  have_sources = fs.exists('extxyz/libextxyz/extxyz.c') and fs.exists('extxyz/libcleri/src/cleri.c')
  if not have_sources and extxyz_opt.enabled()
    error('extxyz sources not found: run `git submodule update --init --recursive`')
  endif
  pcre2_dep = dependency('libpcre2-8', required: extxyz_opt)
  # the key=value grammar is generated at build time with pyleri
  grammar_python = import('python').find_installation('python3', modules: ['pyleri'], required: extxyz_opt)
  have_extxyz = have_sources and pcre2_dep.found() and grammar_python.found()
endif

if have_extxyz
  extxyz_grammar = custom_target('extxyz_kv_grammar',
    input: 'extxyz/python/extxyz/extxyz_kv_grammar.py',
    output: ['extxyz_kv_grammar.c', 'extxyz_kv_grammar.h'],
    command: [grammar_python, files('tools/gen_extxyz_grammar.py'), '@INPUT@', '@OUTDIR@'],
  )

  cleri_names = [
    'choice', 'cleri', 'dup', 'expecting', 'grammar', 'keyword', 'kwcache',
    'list', 'node', 'olist', 'optional', 'parse', 'prio', 'ref', 'regex',
    'repeat', 'rule', 'sequence', 'this', 'token', 'tokens', 'version',
  ]
  extxyz_src = files(
    'extxyz/libextxyz/extxyz.c',
    'extxyz/libextxyz/extxyz_dispatch.c',
    'extxyz/libextxyz/fast_format.c',
  )
  foreach name : cleri_names
    extxyz_src += files('extxyz/libcleri/src' / name + '.c')
  endforeach

  extxyz_inc = include_directories('extxyz/libextxyz', 'extxyz/libcleri/inc')
  extxyz_lib = static_library('extxyz',
    extxyz_src, extxyz_grammar,
    include_directories: extxyz_inc,
    c_args: ['-DPCRE2_CODE_UNIT_WIDTH=8'],
    dependencies: [pcre2_dep],
    pic: true,
  )
  deps += declare_dependency(
    link_with: extxyz_lib,
    include_directories: extxyz_inc,
    sources: extxyz_grammar[1],
    compile_args: ['-DHAVE_EXTXYZ'],
    dependencies: [pcre2_dep],
  )
endif

# NetCDF-4 trajectories are HDF5 files, which only the HDF5 library reads
# (Atoms/Netcdf.c; classic NetCDF files are read without it). In a
# browser there is none.
have_hdf5 = false
if have_extxyz and backend != 'wasm'
  hdf5_dep = dependency('hdf5', language: 'c', required: get_option('hdf5'))
  if hdf5_dep.found()
    have_hdf5 = true
    deps += hdf5_dep
    deps += declare_dependency(compile_args: ['-DHAVE_HDF5'])
  endif
endif

# --------------------------------------------------------------------- sources

subdir('Timer')
subdir('IO')
subdir('Scalar')
subdir('VecMat')
subdir('VecMat3')
subdir('Atoms')
subdir('AX')
subdir('A3')

# The sources include each other's headers as <IOlib.h>, "Atoms.h" and so on.
core_src = timer_src + io_src + scalar_src + vecmat_src + vecmat3_src + atoms_src + ax_src
core_inc = [timer_inc, io_inc, scalar_inc, vecmat_inc, vecmat3_inc, atoms_inc, ax_inc]

# -------------------------------------------------------- standalone viewer, A

core_lib = static_library('atomeyecore',
  core_src,
  include_directories: core_inc,
  dependencies: deps,
)

# With the Python module, the viewer is installed inside the Python package
# (where wheel repair tools can bundle its shared libraries); otherwise in
# the usual bin directory.
if get_option('python').enabled()
  py = import('python').find_installation(pure: false)
  viewer_install_dir = py.get_install_dir() / 'atomeye' / 'bin'
  viewer_install_tag = 'python-runtime'
else
  viewer_install_dir = get_option('bindir')
  viewer_install_tag = 'runtime'
endif

viewer_link_args = []
viewer_name = 'A'
if is_wasm
  # One ES module with the WebAssembly embedded, so that it can be loaded
  # from anywhere, including a notebook widget. main() is run by the page
  # (wasm/atomeye.js) once it has written the configuration to the
  # in-memory filesystem.
  viewer_name = 'atomeye-core'
  viewer_link_args = [
    '-sMODULARIZE=1', '-sEXPORT_ES6=1', '-sEXPORT_NAME=createAtomEyeCore',
    '-sSINGLE_FILE=1', '-sSINGLE_FILE_BINARY_ENCODE=0',
    '-sENVIRONMENT=web,worker,node',
    '-sINVOKE_RUN=0', '-sEXIT_RUNTIME=0',
    '-sALLOW_MEMORY_GROWTH=1', '-sSTACK_SIZE=5MB',
    '-sFORCE_FILESYSTEM=1',
    '-sEXPORTED_RUNTIME_METHODS=FS,callMain,cwrap,HEAPU8,UTF8ToString',
  ]
endif

viewer = executable(viewer_name,
  viewer_src,
  include_directories: core_inc + [viewer_inc],
  c_args: ['-DUSE_CUI'],
  link_args: viewer_link_args,
  link_with: core_lib,
  dependencies: deps,
  name_suffix: is_wasm ? 'mjs' : [],
  install: true,
  install_dir: viewer_install_dir,
  install_tag: viewer_install_tag,
)

# ----------------------------------------------------------------------- tests

# The WebAssembly module is tested from Node instead (wasm/test.mjs)
if is_wasm
  subdir_done()
endif

# The tests render offscreen, so they need no display.
smoke = find_program('tests/smoke.sh')
test('smoke', smoke,
  args: [viewer, have_extxyz ? 'extxyz' : 'no-extxyz'],
  workdir: meson.current_build_dir(),
  timeout: 120,
)

# The keyboard shortcuts list drawn over the scene
test('help', find_program('tests/help.sh'),
  args: [viewer, have_extxyz ? 'extxyz' : 'no-extxyz'],
  workdir: meson.current_build_dir(),
  timeout: 120,
)

# Configurations fetched by ssh (a stand-in) and curl, and "watch"
remote_args = [viewer, have_extxyz ? 'extxyz' : 'no-extxyz']
if host_machine.system() == 'windows'
  # (the viewer starts "ssh" as a program there, so the stand-in is one)
  remote_args += executable('fake_ssh', 'tests/fake_ssh.c', install: false)
endif
test('remote', find_program('tests/remote.sh'),
  args: remote_args,
  workdir: meson.current_build_dir(),
  timeout: 300,
)

# Colour patch files with user-defined bonds, and typed-in thresholds
test('usr', find_program('tests/usr.sh'),
  args: [viewer, have_extxyz ? 'extxyz' : 'no-extxyz'],
  workdir: meson.current_build_dir(),
  timeout: 120,
)

# A corpus of command scripts: each has to run to its end and write its
# pictures. tests/regress.py also compares two builds of the viewer.
test('regress', import('python').find_installation('python3'),
  args: [files('tests/regress.py'), viewer, have_extxyz ? 'extxyz' : 'no-extxyz',
         get_option('window_system')],
  timeout: 600,
)

# The picture streamed to a file and events sent as commands: what
# showing the viewer somewhere else (a browser, a terminal) relies on.
if have_extxyz
  test('stream', import('python').find_installation('python3'),
    args: [files('tests/test_stream.py'), viewer, meson.current_source_dir() / 'tests'],
    timeout: 300,
  )
endif

# The interactive prompt, tab completion and history, through a
# pseudo-terminal (so not on Windows).
if have_extxyz and host_machine.system() != 'windows'
  test('terminal', import('python').find_installation('python3'),
    args: [files('tests/test_terminal.py'), viewer, line_editor],
    timeout: 120,
  )
endif

# With SDL, also exercise the window, presentation and event code using
# SDL's "dummy" video driver, which needs no display either.
if backend == 'sdl3' and have_extxyz
  test('window', find_program('tests/window.sh'),
    args: [viewer],
    env: {'SDL_VIDEODRIVER': 'dummy', 'SDL_RENDER_DRIVER': 'software'},
    workdir: meson.current_build_dir(),
    timeout: 120,
  )
endif

# --------------------------------------------- library mode and Python module
# The same sources compiled with -DATOMEYE_LIB give a viewer that is driven
# through the C API in A3/atomeyelib.h rather than from a terminal.

if get_option('python').enabled() and not get_option('python_extension')
  # The package with the viewer program in it and no compiled module: its
  # wheel does not depend on the version of Python (py3-none-<platform>).
  py.install_sources('Python/atomeye/__init__.py', 'Python/atomeye/viewport.py',
    'Python/atomeye/terminal.py',
    # one file for both packages: the packer of AtomEye arrays
    'wasm/python/atomeye_widget/_arrays.py',
    subdir: 'atomeye')
endif

if get_option('python').enabled() and get_option('python_extension')
  numpy_dep = dependency('numpy')

  core_lib_embedded = static_library('atomeyecore_embedded',
    core_src,
    include_directories: core_inc,
    c_args: ['-DATOMEYE_LIB'],
    dependencies: deps,
    pic: true,
  )
  viewer_lib_embedded = static_library('AtomEye',
    viewer_src,
    include_directories: core_inc + [viewer_inc],
    c_args: ['-DATOMEYE_LIB', '-DUSE_CUI'],
    dependencies: deps,
    pic: true,
  )

  atomeye_ext = py.extension_module('_atomeye',
    'Python/atomeyemodule.c',
    include_directories: core_inc + [viewer_inc],
    c_args: ['-DATOMEYE_LIB'],
    link_with: [viewer_lib_embedded, core_lib_embedded],
    dependencies: deps + [numpy_dep],
    # Python's headers want C11; this file has no `bool` clash under it
    override_options: ['c_std=gnu11'],
    install: true,
    install_tag: 'python-runtime',
  )
  py.install_sources('Python/atomeye/__init__.py', 'Python/atomeye/viewport.py',
    'Python/atomeye/terminal.py',
    # one file for both packages: the packer of AtomEye arrays
    'wasm/python/atomeye_widget/_arrays.py',
    subdir: 'atomeye')

  test('ase', py,
    args: [files('tests/test_ase.py')],
    env: {'PYTHONPATH': meson.current_build_dir() + ':' + meson.current_source_dir() / 'Python'},
    depends: atomeye_ext,
    timeout: 300,
  )
endif

# "atomeye --serve" is tools/atomeye-serve, which stays one file that can
# be copied to a machine and run there by itself: the package has a copy.
if get_option('python').enabled()
  import('fs').copyfile('tools/atomeye-serve', '_serve.py',
    install: true,
    install_dir: py.get_install_dir() / 'atomeye',
    install_tag: 'python-runtime',
  )
endif

# The viewer as a separate process, driven from Python through a pipe; this
# needs only the standalone binary, not the extension module.
if get_option('python').enabled() and have_extxyz
  # views drawn by the viewer here and sent as pictures, through
  # tools/atomeye-serve (not on Windows, which has no named pipes)
  if host_machine.system() != 'windows'
    # the same in a text terminal (atomeye --tty), through a pseudo-terminal
    test('tty', py,
      args: [files('tests/test_tty.py'), meson.current_source_dir()],
      env: {
        'PYTHONPATH': meson.current_source_dir() / 'Python',
        'ATOMEYE_BINARY': viewer.full_path(),
      },
      depends: viewer,
      timeout: 300,
    )
    test('viewport', py,
      args: [files('tests/test_viewport.py'), meson.current_source_dir()],
      env: {
        'PYTHONPATH': meson.current_source_dir() / 'Python',
        'ATOMEYE_BINARY': viewer.full_path(),
      },
      depends: viewer,
      timeout: 300,
    )
  endif
  test('process', py,
    args: [files('tests/test_process.py')],
    env: {
      'PYTHONPATH': meson.current_source_dir() / 'Python',
      'ATOMEYE_BINARY': viewer.full_path(),
    },
    depends: viewer,
    timeout: 300,
  )
endif

summary({
  'Window system backend': backend,
  'Line editor': line_editor,
  'LAPACK': have_lapack,
  'GSL splines': gsl_dep.found(),
  'Extended XYZ (extxyz)': have_extxyz,
  'NetCDF-4 (HDF5)': have_hdf5,
  'OpenMP threads': have_openmp,
  'Python module': get_option('python').enabled(),
}, bool_yn: true)
