#!/bin/sh
# Build the HDF5 library for the binaries AtomEye is released as: a static
# library of the C interface alone, with zlib for packed data and nothing
# else (no szip, no network drivers, no tools), so that the viewer reads
# NetCDF-4 trajectories without another library to carry along.
#
#     tools/build_hdf5.sh [prefix]      (default /usr/local)
#
# then configure AtomEye with
#     PKG_CONFIG_PATH=prefix/lib/pkgconfig  -Dhdf5=enabled
#
# HDF5 is under a BSD-style licence (LICENSES/HDF5.txt), which has to go
# with a binary that contains it. For a build of your own the HDF5 of the
# system does as well: this is not needed then.
set -e
HDF5_VERSION=${HDF5_VERSION:-1.14.6}
HDF5_SHA256=${HDF5_SHA256:-e4defbac30f50d64e1556374aa49e574417c9e72c6b1de7a4ff88c4b1bea6e9b}
prefix=${1:-/usr/local}

work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
curl --fail --silent --show-error --location --retry 3 \
    --output "$work/hdf5.tar.gz" \
    "https://github.com/HDFGroup/hdf5/releases/download/hdf5_$HDF5_VERSION/hdf5-$HDF5_VERSION.tar.gz"
if command -v sha256sum > /dev/null; then
    sum=$(sha256sum "$work/hdf5.tar.gz" | cut -d' ' -f1)
else
    sum=$(shasum -a 256 "$work/hdf5.tar.gz" | cut -d' ' -f1)
fi
if [ "$sum" != "$HDF5_SHA256" ]; then
    echo "hdf5-$HDF5_VERSION.tar.gz is not the file expected ($sum)" >&2
    exit 1
fi
tar -xzf "$work/hdf5.tar.gz" -C "$work"

# (without 16-bit floating point numbers, which MinGW-w64 has the type
# for but not the limits of, and no trajectory is written in)
generator=
if command -v ninja > /dev/null; then generator="-G Ninja"; fi
cmake $generator -S "$work/hdf5-$HDF5_VERSION" -B "$work/build" \
    -DCMAKE_INSTALL_PREFIX="$prefix" -DCMAKE_INSTALL_LIBDIR=lib \
    -DCMAKE_BUILD_TYPE=Release -DCMAKE_POSITION_INDEPENDENT_CODE=ON \
    -DBUILD_SHARED_LIBS=OFF -DBUILD_STATIC_LIBS=ON -DONLY_SHARED_LIBS=OFF \
    -DBUILD_TESTING=OFF -DHDF5_BUILD_TOOLS=OFF -DHDF5_BUILD_UTILS=OFF \
    -DHDF5_BUILD_EXAMPLES=OFF -DHDF5_BUILD_HL_LIB=OFF \
    -DHDF5_BUILD_CPP_LIB=OFF -DHDF5_BUILD_FORTRAN=OFF -DHDF5_BUILD_JAVA=OFF \
    -DHDF5_ENABLE_Z_LIB_SUPPORT=ON -DHDF5_ENABLE_SZIP_SUPPORT=OFF \
    -DHDF5_ENABLE_PARALLEL=OFF -DHDF5_ENABLE_ROS3_VFD=OFF \
    -DHDF5_ENABLE_HDFS=OFF -DHDF5_ENABLE_THREADSAFE=OFF \
    -DHDF5_ENABLE_NONSTANDARD_FEATURE_FLOAT16=OFF > "$work/cmake.log" 2>&1 ||
    { cat "$work/cmake.log"; exit 1; }
cmake --build "$work/build" --parallel > "$work/build.log" 2>&1 ||
    { tail -n 60 "$work/build.log"; exit 1; }
cmake --install "$work/build" > "$work/install.log" 2>&1 ||
    { tail -n 20 "$work/install.log"; exit 1; }

# what HDF5 writes for pkg-config leaves the library itself out when only
# the static one is built: say it here, with what it needs in turn (as
# libraries to link like any other: asked for as "static", zlib would be
# linked a second time beside the one the viewer already has)
case "$(uname -s)" in
    MINGW*|MSYS*|CYGWIN*) needs="-lz -lws2_32 -lwsock32 -lshlwapi";;
    Darwin) needs="-lz -lm";;
    *) needs="-lz -ldl -lm";;
esac
mkdir -p "$prefix/lib/pkgconfig"
cat > "$prefix/lib/pkgconfig/hdf5.pc" <<PC
prefix=$prefix
libdir=\${prefix}/lib
includedir=\${prefix}/include

Name: hdf5
Description: HDF5 (Hierarchical Data Format 5) Software Library
Version: $HDF5_VERSION
Cflags: -I\${includedir}
Libs: -L\${libdir} -lhdf5 $needs
PC
echo "HDF5 $HDF5_VERSION (static) installed in $prefix"
