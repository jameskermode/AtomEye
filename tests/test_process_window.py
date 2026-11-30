"""Open real viewer windows from Python with atomeye.AtomEyeProcess.

Needs a display (or SDL's dummy video driver) and ATOMEYE_BINARY; not part
of `meson test`. Two windows are open at the same time.
"""
import os
import sys
import tempfile

try:
    from ase.build import bulk
except ImportError:
    print('ASE is not installed, skipping')
    sys.exit(77)

import atomeye

out = tempfile.mkdtemp()
v = atomeye.AtomEyeProcess(bulk('Cu', cubic=True) * (4, 4, 4))
v2 = atomeye.AtomEyeProcess(bulk('Fe', cubic=True) * (3, 3, 3))
assert v.is_alive and v2.is_alive
for i, viewer in enumerate((v, v2)):
    viewer.resize(320, 240)
    path = os.path.join(out, 'window%d.png' % i)
    viewer.capture(path)
    assert os.path.getsize(path) > 0
v2.close()
v.close()
assert not v.is_alive and not v2.is_alive
print('process window test passed')
