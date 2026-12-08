#!/usr/bin/env python3
"""AtomEye arrays (Atoms/Shared.c) for the tests, from Extended XYZ:

    make_aeb.py in.xyz out.aeb

All frames of in.xyz, as a trajectory, read with ASE and laid out by the
packer that the Python packages use (atomeye_widget/_arrays.py).
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "wasm", "python"))
from ase.io import read                       # noqa: E402
from atomeye_widget._arrays import pack       # noqa: E402

frames = read(sys.argv[1], index=":")
with open(sys.argv[2], "wb") as f:
    f.write(pack(frames))
