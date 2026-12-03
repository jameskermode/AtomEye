#!/bin/sh
# Prepare a manylinux_2_28 container (AlmaLinux 8) for building AtomEye
# with the SDL3 backend: the usual dependencies, and SDL3 itself, built
# from source with its Wayland and X11 drivers. SDL loads the Wayland and
# X11 libraries when it starts, so they come from the system it runs on
# and only SDL itself is bundled with the viewer.
#
# Used as cibuildwheel's before-all by the "linux-sdl3" job of the wheels
# workflow.
set -e
SDL_TAG=${SDL_TAG:-release-3.4.20}

dnf -y install dnf-plugins-core
dnf config-manager --set-enabled powertools || dnf config-manager --set-enabled crb || true
dnf -y install libpng-devel libjpeg-turbo-devel libedit-devel \
    lapack-devel blas-devel pcre2-devel git cmake \
    wayland-devel wayland-protocols-devel libxkbcommon-devel \
    mesa-libEGL-devel mesa-libGL-devel \
    libX11-devel libXext-devel libXcursor-devel libXi-devel libXrandr-devel \
    libXfixes-devel libXrender-devel libXScrnSaver-devel libXtst-devel \
    dbus-devel pango-devel cairo-devel zlib-devel

# HDF5, for NetCDF-4 trajectories: static, so nothing of it to bundle
sh "$(dirname "$0")/build_hdf5.sh" /usr/local

# libdecor draws the title bar on desktops that leave window decorations
# to the program (GNOME). SDL loads it at run time from the system if it
# is there, and needs it here only to be built with support for it; this
# distribution has no package, so build it. Carry on without if that fails.
LIBDECOR_TAG=${LIBDECOR_TAG:-0.2.2}
PY=/opt/python/cp313-cp313/bin
if "$PY/python" -m pip install --quiet meson ninja &&
   git clone --depth 1 --branch "$LIBDECOR_TAG" \
       https://gitlab.freedesktop.org/libdecor/libdecor.git /tmp/libdecor &&
   PATH="$PY:$PATH" meson setup /tmp/libdecor/build /tmp/libdecor \
       --prefix=/usr/local --libdir=lib64 --buildtype=release \
       -Ddemo=false -Dgtk=disabled > /tmp/libdecor-setup.log 2>&1 &&
   PATH="$PY:$PATH" meson install -C /tmp/libdecor/build > /dev/null 2>&1
then
    echo "libdecor $LIBDECOR_TAG built"
else
    tail -n 20 /tmp/libdecor-setup.log 2>/dev/null || true
    echo "libdecor could not be built: no client-side window decorations"
fi
export PKG_CONFIG_PATH=/usr/local/lib64/pkgconfig

git clone --depth 1 --branch "$SDL_TAG" https://github.com/libsdl-org/SDL.git /tmp/SDL
cmake -S /tmp/SDL -B /tmp/SDL/build -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_INSTALL_PREFIX=/usr/local -DCMAKE_INSTALL_LIBDIR=lib64 \
    -DSDL_WAYLAND=ON -DSDL_X11=ON -DSDL_TESTS=OFF -DSDL_EXAMPLES=OFF \
    > /tmp/SDL/configure.log
grep -E 'SDL_WAYLAND |SDL_WAYLAND_LIBDECOR |SDL_X11 ' /tmp/SDL/configure.log
# a viewer for Wayland without the Wayland driver would be no use
grep -Eq 'SDL_WAYLAND +\(Wanted: ON\): ON' /tmp/SDL/configure.log
cmake --build /tmp/SDL/build -j "$(nproc)" > /dev/null
cmake --install /tmp/SDL/build > /dev/null
echo /usr/local/lib64 > /etc/ld.so.conf.d/usr-local-lib64.conf
ldconfig
PKG_CONFIG_PATH=/usr/local/lib64/pkgconfig pkg-config --modversion sdl3
