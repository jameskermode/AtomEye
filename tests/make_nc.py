#!/usr/bin/env python3
"""NetCDF trajectories in the AMBER convention for the tests, written with
nothing but Python: the classic formats (CDF-1, CDF-2, CDF-5) are simple.

    make_nc.py in.xyz out.nc [1|2|5] [d|f] [static|record|species]
    make_nc.py --demo out.xyz [frames [cells]]

The first makes a trajectory of the frames of an Extended XYZ file as
written here or by bcc() of regress.py (species, pos, and whole or real
numbers for each atom after that); the second makes such a file, of atoms
that are nowhere near the faces of a cell that is not a cuboid, so that
the cell made again from its lengths and angles shows the same picture.
"""
import math
import struct
import sys

TYPES = {"c": (2, 1, "c"), "i": (4, 4, ">i"), "f": (5, 4, ">f"), "d": (6, 8, ">d")}


def parse_xyz(text):
    """[(cell rows, [symbol], [[x, y, z]], {name: (kind, [values])})]"""
    lines = text.split("\n")
    frames, at = [], 0
    while at < len(lines) and lines[at].strip():
        n = int(lines[at])
        comment = lines[at + 1]
        c = [float(x) for x in comment.split('Lattice="')[1].split('"')[0].split()]
        cell = [c[0:3], c[3:6], c[6:9]]
        props = comment.split("Properties=")[1].split()[0].split(":")
        columns = [(props[i], props[i + 1], int(props[i + 2])) for i in range(0, len(props), 3)]
        symbols, pos, extra = [], [], {}
        for line in lines[at + 2:at + 2 + n]:
            f, k = line.split(), 0
            for name, kind, count in columns:
                if name == "species":
                    symbols.append(f[k])
                elif name == "pos":
                    pos.append([float(x) for x in f[k:k + 3]])
                elif count == 1 and kind in "IR":
                    extra.setdefault(name, (kind, []))[1].append(
                        int(f[k]) if kind == "I" else float(f[k]))
                k += count
        frames.append((cell, symbols, pos, extra))
        at += n + 2
    return frames


def cellpar(cell):
    length = [math.sqrt(sum(x * x for x in v)) for v in cell]

    def angle(u, v):
        return math.degrees(math.acos(sum(a * b for a, b in zip(cell[u], cell[v]))
                                      / (length[u] * length[v])))
    return length, [angle(1, 2), angle(0, 2), angle(0, 1)]


NUMBERS = {"H": 1, "C": 6, "N": 7, "O": 8, "Si": 14, "Fe": 26, "Cu": 29}


def netcdf(xyz_text, version=1, coords="d", types="static"):
    """The bytes of a NetCDF file of the frames of xyz_text"""
    frames = parse_xyz(xyz_text)
    n = len(frames[0][1])
    wide = ">q" if version == 5 else ">i"
    dims = [("frame", 0), ("spatial", 3), ("atom", n), ("cell_spatial", 3),
            ("cell_angular", 3), ("label", 5)]
    dim_id = {name: i for i, (name, _) in enumerate(dims)}
    # name, type, dimensions, attributes, values for (each frame or) the file
    variables = [
        ("spatial", "c", ("spatial",), {}, lambda f: list("xyz")),
        ("coordinates", coords, ("frame", "atom", "spatial"), {"units": "angstrom"},
         lambda f: [x for p in f[2] for x in p]),
        ("cell_lengths", "d", ("frame", "cell_spatial"), {"units": "angstrom"},
         lambda f: cellpar(f[0])[0]),
        ("cell_angles", "d", ("frame", "cell_angular"), {"units": "degree"},
         lambda f: cellpar(f[0])[1]),
        ("time", "d", ("frame",), {}, lambda f: [frames.index(f) * 1.0]),
    ]
    if types == "static":
        variables.append(("atom_types", "i", ("atom",), {},
                          lambda f: [NUMBERS[s] for s in f[1]]))
    elif types == "record":
        variables.append(("Z", "i", ("frame", "atom"), {},
                          lambda f: [NUMBERS[s] for s in f[1]]))
    else:
        variables.append(("species", "c", ("atom", "label"), {},
                          lambda f: [c for s in f[1] for c in s.ljust(5)]))
    for name, (kind, _) in sorted(frames[0][3].items()):
        variables.append((name, "i" if kind == "I" else "d", ("frame", "atom"), {},
                          lambda f, name=name: f[3][name][1]))

    def size(x):
        return struct.pack(wide, x)

    def text(s):
        b = s.encode()
        return size(len(b)) + b + b"\0" * (-len(b) % 4)

    def attributes(a):
        if not a:
            return struct.pack(">i", 0) + size(0)
        out = struct.pack(">i", 0x0C) + size(len(a))
        for name, value in sorted(a.items()):
            b = value.encode()
            out += text(name) + struct.pack(">i", 2) + size(len(b)) + b + b"\0" * (-len(b) % 4)
        return out

    def values(kind, data):
        fmt = TYPES[kind][2]
        b = b"".join(struct.pack(fmt, x.encode() if kind == "c" else x) for x in data)
        return b + b"\0" * (-len(b) % 4)

    def vsize(kind, shape):
        count = 1
        for d in shape:
            if d != "frame":
                count *= dims[dim_id[d]][1]
        return (count * TYPES[kind][1] + 3) // 4 * 4

    def header(begins):
        h = b"CDF" + bytes([version]) + size(len(frames))
        h += struct.pack(">i", 0x0A) + size(len(dims))
        for name, length in dims:
            h += text(name) + size(length)
        h += attributes({"Conventions": "AMBER", "ConventionVersion": "1.0",
                         "program": "make_nc.py"})
        h += struct.pack(">i", 0x0B) + size(len(variables))
        for (name, kind, shape, atts, _), begin in zip(variables, begins):
            h += text(name) + size(len(shape))
            h += b"".join(size(dim_id[d]) for d in shape)
            h += attributes(atts) + struct.pack(">i", TYPES[kind][0])
            h += size(vsize(kind, shape))
            h += struct.pack(">i" if version == 1 else ">q", begin)
        return h

    # the variables that are the same for every frame, then the records
    at = len(header([0] * len(variables)))
    begins = [0] * len(variables)
    fixed = [i for i, v in enumerate(variables) if v[2][0] != "frame"]
    record = [i for i, v in enumerate(variables) if v[2][0] == "frame"]
    for i in fixed + record:
        begins[i] = at
        at += vsize(variables[i][1], variables[i][2])
    out = header(begins)
    for i in fixed:
        out += values(variables[i][1], variables[i][4](frames[0]))
    for f in frames:
        for i in record:
            out += values(variables[i][1], variables[i][4](f))
    return out


def demo(frames=4, n=3, a=2.87):
    """Extended XYZ text: bcc iron in a sheared cell, every atom moved off
    the faces and jiggled, differently in each frame"""
    seed = [12345]

    def rand():
        seed[0] = (1103515245 * seed[0] + 12345) % 2 ** 31
        return seed[0] / 2 ** 31 - 0.5
    out = []
    for f in range(frames):
        cell = [[n * a, 0, 0], [0.3 + 0.1 * f, n * a, 0], [0.5, 0.2, n * a + 0.05 * f]]
        out.append("%d" % (2 * n ** 3))
        out.append('Lattice="%s" Properties=species:S:1:pos:R:3:tag:I:1:w:R:1 pbc="T T T"'
                   % " ".join("%.6f" % x for v in cell for x in v))
        for i in range(n):
            for j in range(n):
                for k in range(n):
                    for d in (0.0, 0.5):
                        s = [(i + d + 0.25) / n, (j + d + 0.25) / n, (k + d + 0.25) / n]
                        x = [sum(s[m] * cell[m][c] for m in range(3)) + 0.1 * rand()
                             for c in range(3)]
                        out.append("%s %.6f %.6f %.6f %d %.4f"
                                   % ("Fe" if d == 0 else "Cu", x[0], x[1], x[2],
                                      (i + j + k) % 3, 0.1 * i - 0.05 * k + f))
    return "\n".join(out) + "\n"


if __name__ == "__main__":
    if len(sys.argv) > 2 and sys.argv[1] == "--demo":
        with open(sys.argv[2], "w", newline="\n") as f:
            f.write(demo(int(sys.argv[3]) if len(sys.argv) > 3 else 4,
                         int(sys.argv[4]) if len(sys.argv) > 4 else 3))
    elif len(sys.argv) > 2:
        with open(sys.argv[1]) as f:
            xyz = f.read()
        with open(sys.argv[2], "wb") as f:
            f.write(netcdf(xyz, int(sys.argv[3]) if len(sys.argv) > 3 else 1,
                           sys.argv[4] if len(sys.argv) > 4 else "d",
                           sys.argv[5] if len(sys.argv) > 5 else "static"))
    else:
        sys.exit(__doc__)
