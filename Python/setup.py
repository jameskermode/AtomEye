#!/usr/bin/env python
"""Build the atomeye Python module.

Run `make atomeyelib` in the top-level directory first: that builds the
static libraries in ../lib and records the system libraries and compiler
flags they need in ../lib/atomeye_libs.txt and ../lib/atomeye_cflags.txt.
"""

import os
import shlex
import sys

import numpy as np
from setuptools import Extension, setup

here = os.path.dirname(os.path.abspath(__file__))
top = os.path.dirname(here)
libdir = os.path.join(top, 'lib')


def read_flags(name):
    path = os.path.join(libdir, name)
    if not os.path.exists(path):
        sys.exit('%s not found: run `make atomeyelib` in %s first' % (path, top))
    with open(path) as f:
        return shlex.split(f.read())


syslibs = read_flags('atomeye_libs.txt')
cflags = read_flags('atomeye_cflags.txt')

# our own static libraries, in link order; libextxyz is optional
internal = ['AtomEye', 'AX', 'Atoms', 'VecMat3', 'VecMat', 'IO', 'Scalar', 'Timer']
static_libs = [os.path.join(libdir, 'lib%s.a' % lib) for lib in internal]
missing = [lib for lib in static_libs if not os.path.exists(lib)]
if missing:
    sys.exit('%s not found: run `make atomeyelib` in %s first' % (missing[0], top))

setup(
    name='atomeye',
    version='3.1.0.dev0',
    description='Python bindings to the AtomEye atomistic configuration viewer',
    author='James Kermode',
    url='https://github.com/jameskermode/AtomEye',
    py_modules=['atomeye'],
    python_requires='>=3.9',
    install_requires=['numpy'],
    ext_modules=[
        Extension(
            name='_atomeye',
            sources=['atomeyemodule.c'],
            include_dirs=[os.path.join(top, 'include'), np.get_include()],
            define_macros=[('ATOMEYE_LIB', None)],
            # -I and -D flags the libraries were built with (e.g. X11, Homebrew)
            extra_compile_args=['-std=gnu11'] + [f for f in cflags if f.startswith(('-I', '-D'))],
            extra_link_args=static_libs + ['-L' + libdir] + syslibs,
            depends=static_libs,
        )
    ],
)
