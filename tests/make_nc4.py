#!/usr/bin/env python3
"""A NetCDF-4 trajectory in the AMBER convention of the frames of an
Extended XYZ file, written with the netCDF4 library (needs netCDF4 and
ase): what tests/nc4.nc was made with, for when it has to be made again.

    make_nc.py --demo small.xyz 4 3
    make_nc4.py small.xyz nc4.nc zlib [float] [static|species]

The tests do not run this: they read nc4.nc, and compare it with the
frames make_nc.py --demo writes.
"""
import sys, numpy as np, netCDF4
from ase.io import read
src, out = sys.argv[1], sys.argv[2]
opts = sys.argv[3:]
frames = read(src, ":")
n = len(frames[0])
z = dict(zlib=True, complevel=4, shuffle=True) if "zlib" in opts else {}
f = netCDF4.Dataset(out, "w", format="NETCDF4")
f.Conventions = "AMBER"; f.ConventionVersion = "1.0"; f.program = "make_nc4.py"
f.createDimension("frame", None); f.createDimension("spatial", 3); f.createDimension("atom", n)
f.createDimension("cell_spatial", 3); f.createDimension("cell_angular", 3); f.createDimension("label", 5)
c = f.createVariable("coordinates", "f4" if "float" in opts else "f8", ("frame", "atom", "spatial"), **z)
cl = f.createVariable("cell_lengths", "f8", ("frame", "cell_spatial"))
ca = f.createVariable("cell_angles", "f8", ("frame", "cell_angular"))
t = f.createVariable("time", "f8", ("frame",))
if "species" in opts:
    sp = f.createVariable("species", "S1", ("atom", "label"))
    sp[:] = netCDF4.stringtochar(np.array([s.ljust(5) for s in frames[0].get_chemical_symbols()], "S5"))
elif "static" in opts:
    zz = f.createVariable("atom_types", "i4", ("atom",)); zz[:] = frames[0].numbers
else:
    zz = f.createVariable("Z", "i4", ("frame", "atom"), **z)
extra = {k: f.createVariable(k, "i4" if v.dtype.kind == "i" else "f8", ("frame", "atom"), **z)
         for k, v in frames[0].arrays.items() if k not in ("numbers", "positions") and v.ndim == 1}
for k, a in enumerate(frames):
    c[k] = a.positions; cl[k] = a.cell.cellpar()[:3]; ca[k] = a.cell.cellpar()[3:]; t[k] = k
    if "species" not in opts and "static" not in opts: zz[k] = a.numbers
    for name, var in extra.items(): var[k] = a.arrays[name]
f.close()
