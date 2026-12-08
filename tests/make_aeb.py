#!/usr/bin/env python3
"""AtomEye arrays (Atoms/Shared.c) for the tests, from Extended XYZ:

    make_aeb.py in.xyz out.aeb

All frames of in.xyz, as a trajectory, read with ASE and laid out by the
packer that the Python packages use (atomeye_widget/_arrays.py).
"""
import importlib.util
import os
import sys

from ase.io import read

# (by its path: the widget package itself needs anywidget)
spec = importlib.util.spec_from_file_location("_arrays", os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "..", "wasm", "python",
    "atomeye_widget", "_arrays.py"))
_arrays = importlib.util.module_from_spec(spec)
spec.loader.exec_module(_arrays)
pack = _arrays.pack

frames = read(sys.argv[1], index=":")
with open(sys.argv[2], "wb") as f:
    f.write(pack(frames))
