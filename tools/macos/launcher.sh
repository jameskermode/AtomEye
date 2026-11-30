#!/bin/sh
# What AtomEye.app runs. A file double-clicked in the Finder, or dropped
# on the icon, comes to the viewer as an event, which it waits a moment
# for; there is no terminal, so what the viewer prints goes to a log
# (Console.app shows it) and commands cannot be typed: press ? in the
# window for what the keys do.
here=$(cd "$(dirname "$0")" && pwd)
log="$HOME/Library/Logs/AtomEye.log"
mkdir -p "$HOME/Library/Logs" 2>/dev/null
cd "$HOME" || true
ATOMEYE_WAIT_FOR_FILE=1500 exec "$here/A" -nostdin "$@" > "$log" 2>&1
