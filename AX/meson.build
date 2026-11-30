# Sources for the AX library, compiled into the core library by the
# top-level meson.build.
ax_src = files(
  'AX.c',
  'pixel.c',
  'jpg2eps.c',
  'Sorter.c',
  'Scan.c',
  '3D.c',
  # Xlib-free backends; each file is empty unless its backend is selected
  'AXcompat.c',
  'AXnone.c',
  'AXsdl.c',
  'AXwasm.c',
)
ax_inc = include_directories('.')
