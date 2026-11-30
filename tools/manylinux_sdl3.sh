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
dnf -y install libpng-devel libjpeg-turbo-devel libedit-devel gsl-devel \
    lapack-devel blas-devel pcre2-devel git cmake \
    wayland-devel wayland-protocols-devel libxkbcommon-devel \
    mesa-libEGL-devel mesa-libGL-devel \
    libX11-devel libXext-devel libXcursor-devel libXi-devel libXrandr-devel \
    libXfixes-devel libXrender-devel libXScrnSaver-devel dbus-devel
# window decorations on desktops that leave them to the program (GNOME)
dnf -y install epel-release || true
dnf -y install libdecor-devel || echo "libdecor not available: no client-side decorations"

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
