#!/usr/bin/env python3
"""Check that the WebAssembly viewer draws what the native viewer draws.

    python wasm/compare_frames.py <native viewer A> <frame-WxH.rgba>

The .rgba file is written by `node wasm/test.mjs <build> <outdir>`; the
native viewer is run offscreen on the same configuration with the same
commands. Needs Pillow.
"""
import os
import re
import subprocess
import sys
import tempfile

from PIL import Image, ImageChops

here = os.path.dirname(os.path.abspath(__file__))
viewer, rgba = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
width, height = map(int, re.search(r"(\d+)x(\d+)\.rgba$", rgba).groups())
config = os.path.join(here, "..", "tests", "si.xyz")

with tempfile.TemporaryDirectory() as tmp:
    with open(os.path.join(tmp, "commands"), "w") as f:
        # the commands of test.mjs up to where it saves the frame
        f.write("rotate 0 0.3\ncapture_png native.png\nquit\n")
    subprocess.run(
        [viewer, "-nowindow", "-nostdin", "-geometry", "%dx%d" % (width, height),
         "-f=commands", config],
        cwd=tmp, check=True, timeout=120,
        stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    native = Image.open(os.path.join(tmp, "native.png")).convert("RGB")
    native.load()

with open(rgba, "rb") as f:
    wasm = Image.frombytes("RGBA", (width, height), f.read()).convert("RGB")

if native.size != wasm.size:
    sys.exit("sizes differ: native %s, WebAssembly %s" % (native.size, wasm.size))
difference = ImageChops.difference(native, wasm).convert("L")
n_different = sum(1 for value in difference.tobytes() if value)
fraction = n_different / float(width * height)
print("%d of %d pixels differ (largest difference %d of 255)"
      % (n_different, width * height, difference.getextrema()[1]))
# The two are normally identical; allow for a different libm rounding the
# odd pixel on an edge differently.
if fraction > 0.002:
    sys.exit("the WebAssembly viewer draws something else than the native one")
