"""AtomEye arrays: ASE Atoms, or a list of them, as numbers for the viewer.

The layout is that of Atoms/Shared.c in the AtomEye sources: lines of
text that say what is where, then the arrays as they are, so a
configuration or a whole trajectory reaches the viewer without being
written as text. The same layout goes into a block of shared memory
(the ``atomeye`` package's viewer process, "shm:NAME") and into the bytes
of a file that the browser viewer is given ("NAME.aeb").

This one file is part of both ``atomeye-widget`` and ``atomeye``.

    plan = Plan(atoms_or_frames)
    buffer = bytearray(plan.size)      # or a block of shared memory
    plan.write(buffer)
"""

import sys

import numpy as np

__all__ = ["Plan", "pack", "NAME_MAP"]

#: ASE's names of arrays, and what AtomEye calls them
NAME_MAP = {"positions": "pos", "masses": "mass", "numbers": "Z"}
_MAX_NAME = 60
_HEAD = "AtomEye arrays 1\nendian %s\n" % sys.byteorder


def _align(n):
    return (n + 7) // 8 * 8


def _is_frames(atoms):
    return not hasattr(atoms, "get_positions")


def padded_cell(atoms):
    """The cell, made large enough for the atoms in directions without PBC,
    so that a molecule has a cell to be shown in."""
    cell = np.array(atoms.get_cell(), dtype=float)
    pos = atoms.positions
    for i, p in enumerate(np.asarray(atoms.get_pbc(), dtype=bool)):
        if not p and len(atoms) > 0:
            cell[i, i] = max(cell[i, i],
                             max(1.0, 2 * (pos[:, i].max() - pos[:, i].min())))
    return cell


def _columns(atoms):
    """(name, kind, columns, array) of what the viewer can show of atoms:
    the positions, the atomic numbers, and every per-atom array of
    numbers whose name is a word. Arrays are not copied here."""
    n = len(atoms)
    columns = [("pos", "R", 3, np.asarray(atoms.positions)),
               ("Z", "I", 1, np.asarray(atoms.numbers))]
    for key, value in atoms.arrays.items():
        if key in ("positions", "numbers"):
            continue
        name = NAME_MAP.get(key, key)
        value = np.asarray(value)
        if (not name or len(name) > _MAX_NAME
                or any(c.isspace() for c in name)
                or value.ndim not in (1, 2) or value.shape[0] != n
                or (value.ndim == 2 and value.shape[1] == 0)):
            continue
        cols = 1 if value.ndim == 1 else value.shape[1]
        if value.dtype.kind == "f":
            columns.append((name, "R", cols, value))
        elif value.dtype.kind in "iub":
            columns.append((name, "I", cols, value))
    return columns


class _Frame:
    """Where everything of one frame goes, from the frame's beginning."""

    def __init__(self, atoms, head=""):
        self.n = len(atoms)
        self.columns = _columns(atoms)
        lattice = " ".join(repr(float(x)) for x in padded_cell(atoms).ravel())
        # offsets of a fixed width, so that the length of the text is
        # known before the offsets are
        lines = [head + "atoms %d" % self.n, "lattice " + lattice]
        lines += ["property %s %s %d %020d" % (name, kind, cols, 0)
                  for name, kind, cols, _ in self.columns]
        at = _align(len(("\n".join(lines) + "\nend\n").encode()))
        self.placed = []
        for name, kind, cols, value in self.columns:
            self.placed.append((kind, cols, value, at))
            at += _align(self.n * cols * (8 if kind == "R" else 4))
        lines[2:] = ["property %s %s %d %020d" % (name, kind, cols, offset)
                     for (name, kind, cols, _), (_, _, _, offset)
                     in zip(self.columns, self.placed)]
        self.text = ("\n".join(lines) + "\nend\n").encode()
        self.size = max(at, len(self.text))

    def write(self, buffer, start):
        buffer[start:start + len(self.text)] = self.text
        for kind, cols, value, offset in self.placed:
            view = np.ndarray((self.n, cols),
                              dtype=np.float64 if kind == "R" else np.int32,
                              buffer=buffer, offset=start + offset)
            view[...] = value.reshape(self.n, cols)   # the one copy
            del view


class Plan:
    """The layout of `atoms` (an Atoms, or a list of them: a trajectory).

    `size` is the number of bytes it takes; write(buffer) puts it in any
    writable buffer of that size or more (a bytearray, a memoryview, a
    block of shared memory), each array copied once, straight there.
    """

    def __init__(self, atoms):
        self.trajectory = _is_frames(atoms)
        if not self.trajectory:
            self.frames = [_Frame(atoms, _HEAD)]
            self.offsets = [0]
            self.size = self.frames[0].size
            return
        frames = list(atoms)
        if not frames:
            raise ValueError("no frames to show")
        head = (_HEAD + "frames %d %020d\nend\n" % (len(frames), 0)).encode()
        self.table = _align(len(head))
        head = (_HEAD + "frames %d %020d\nend\n"
                % (len(frames), self.table)).encode()
        self.head = head
        self.frames = [_Frame(a) for a in frames]
        at = self.table + 8 * len(frames)
        self.offsets = []
        for f in self.frames:
            at = _align(at)
            self.offsets.append(at)
            at += f.size
        self.size = at

    def write(self, buffer):
        buffer = memoryview(buffer).cast("B")
        if len(buffer) < self.size:
            raise ValueError("%d bytes are fewer than the %d needed"
                             % (len(buffer), self.size))
        if self.trajectory:
            buffer[:len(self.head)] = self.head
            table = np.ndarray(len(self.offsets), dtype=np.int64,
                               buffer=buffer, offset=self.table)
            table[:] = self.offsets
            del table
        for f, at in zip(self.frames, self.offsets):
            f.write(buffer, at)
        return self.size


def pack(atoms):
    """The layout of `atoms` as bytes (for a file, or the browser)."""
    plan = Plan(atoms)
    buffer = bytearray(plan.size)
    plan.write(buffer)
    return bytes(buffer)
