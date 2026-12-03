#!/bin/sh
# Configurations from elsewhere (host:path through ssh, URLs through
# curl), and "watch", which keeps showing the newest of a file that is
# being written.
#
# usage: remote.sh <path to A binary> [extxyz|no-extxyz]
#
# There is no other computer here: a stand-in for ssh, first on the PATH,
# runs what it is asked to in a directory that plays the home directory
# there, and a web server of Python's serves the same directory.
set -e
A=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
tests=$(cd "$(dirname "$0")" && pwd)
# (on Windows: a program that stands in for ssh.exe, see below)
fake_ssh=
[ -z "$3" ] || fake_ssh=$(cd "$(dirname "$3")" && pwd)/$(basename "$3")
if [ "$2" = "no-extxyz" ]; then
    echo "built without Extended XYZ support, skipping"
    exit 77
fi
# (a shell script cannot stand in for ssh.exe: on Windows only "watch"
# and URLs are tested)
PYTHON=$(command -v python3 || command -v python || true)
windows=
case "$(uname -s)" in
    MINGW*|MSYS*|CYGWIN*) windows=yes;;
esac
out=$(mktemp -d)
server=
ranges=
why="a check without a message (run with sh -x)"
trap 'st=$?; [ -n "$server$ranges" ] && kill $server $ranges 2>/dev/null; if [ $st -ne 0 ] && [ $st -ne 77 ]; then echo "--- the end of the last log:"; tail -n 12 "$(ls -t "$out"/here/*.log | head -n 1)"; echo "--- FAILED: $why"; fi; cd /; rm -rf "$out" 2>/dev/null || true; exit $st' EXIT
cd "$out"
mkdir bin there tmp here "there/my dir" there/run
export TMPDIR="$out/tmp"
export FAKE_REMOTE_HOME="$out/there" FAKE_SSH_LOG="$out/ssh.asked"
cat > bin/ssh <<'SSH'
#!/bin/sh
while [ $# -gt 0 ]; do case "$1" in -T|-n|-C) shift;; *) break;; esac; done
host=$1; shift
echo "$host: $*" >> "$FAKE_SSH_LOG"
if [ "$host" = "nowhere" ]; then echo "ssh: Could not resolve hostname nowhere" >&2; exit 255; fi
cd "$FAKE_REMOTE_HOME" && HOME=$FAKE_REMOTE_HOME exec sh -c "$*"
SSH
chmod +x bin/ssh
PATH="$out/bin:$PATH"
cp "$tests/si.xyz" there/si.xyz
cp "$tests/si.xyz" "there/my dir/it's here.xyz"
cp "$tests/fe.cfg" there/run/00001.cfg
cp "$tests/si.xyz" "$tests/fe.cfg" here/
cd here

# what the same files give when they are here
cat > local.script <<'SCRIPT'
capture_png xyz1.png
load_config fe.cfg
capture_png cfg.png
quit
SCRIPT
"$A" -nowindow -f=local.script si.xyz:1 < /dev/null > local.log 2>&1

if [ -z "$windows" ]; then
# through ssh: at the start with a frame, by command, with a name that
# needs quoting at the other end, and from the home directory there
cat > ssh.script <<'SCRIPT'
capture_png ssh_xyz1.png
load_config someone@there.example:run/00001.cfg
capture_png ssh_cfg.png
load_config there.example:my dir/it's here.xyz:1
capture_png ssh_quoted.png
load_config there.example:~/si.xyz:1
capture_png ssh_home.png
load_config nowhere:si.xyz
load_config there.example:not/there.xyz
capture_png ssh_after_errors.png
quit
SCRIPT
"$A" -nowindow -f=ssh.script there.example:si.xyz:1 < /dev/null > ssh.log 2>&1
for f in xyz1 cfg; do
    cmp $f.png ssh_$f.png || { why="$f through ssh differs"; exit 1; }
done
cmp xyz1.png ssh_quoted.png || { why="a name with a space and a quote"; exit 1; }
cmp xyz1.png ssh_home.png || { why="a name starting with ~/"; exit 1; }
cmp xyz1.png ssh_after_errors.png || { why="the viewer did not carry on after a failure"; exit 1; }
grep -q "Fetching there.example:si.xyz" ssh.log
grep -q "nowhere:si.xyz" ssh.log && grep -q "ssh could not get it (status 255)" ssh.log
grep -q "there.example:not/there.xyz" ssh.log
grep -q "^someone@there.example: cat 'run/00001.cfg'$" "$FAKE_SSH_LOG"
test -z "$(ls "$TMPDIR")" || { echo "copies were left behind:"; ls -R "$TMPDIR"; exit 1; }

# a file here whose name looks like host:path is a file here
cp fe.cfg "odd:name.cfg"
printf 'capture_png direct.png\nquit\n' > direct.script
"$A" -nowindow -f=direct.script fe.cfg < /dev/null > direct.log 2>&1
printf 'capture_png odd.png\nquit\n' > odd.script
: > "$FAKE_SSH_LOG"
"$A" -nowindow -f=odd.script "odd:name.cfg" < /dev/null > odd.log 2>&1
cmp direct.png odd.png || { why="a local file with a colon in its name"; exit 1; }
test ! -s "$FAKE_SSH_LOG" || { why="ssh was asked for a local file"; exit 1; }

# without ssh at all, it says so
printf 'quit\n' > quit.script
if PATH=/nonexistent "$A" -nowindow -f=quit.script there.example:si.xyz < /dev/null > nossh.log 2>&1; then
    echo "started without the file"; exit 1
fi
grep -q 'needs the program "ssh"' nossh.log

# reload_config fetches again
head -n 66 "$tests/si.xyz" > "$FAKE_REMOTE_HOME/growing.xyz"
cat > reload.script <<'SCRIPT'
capture_png reload_before.png
shell_marker
reload_config
load_config_last
capture_png reload_after.png
quit
SCRIPT
# (the file there grows while the viewer is running: done by the stand-in
# the second time it is asked)
cat > "$out/bin/ssh" <<'SSH'
#!/bin/sh
while [ $# -gt 0 ]; do case "$1" in -T|-n|-C) shift;; *) break;; esac; done
shift
n=$(cat "$FAKE_SSH_LOG.count" 2>/dev/null || echo 0); n=$((n+1)); echo $n > "$FAKE_SSH_LOG.count"
if [ $n -ge 2 ]; then cat "$FAKE_REMOTE_HOME/si.xyz"; else cat "$FAKE_REMOTE_HOME/growing.xyz"; fi
SSH
grep -v shell_marker reload.script > r.script
"$A" -nowindow -f=r.script there.example:growing.xyz < /dev/null > reload.log 2>&1
cmp xyz1.png reload_after.png || { why="reload_config did not fetch the file again"; exit 1; }
if cmp -s reload_before.png reload_after.png; then echo "nothing changed on reload"; exit 1; fi


# a trajectory of some size (here: of any size) is fetched frame by frame
# through one ssh that stays: the same pictures as from the file here, far
# fewer bytes than the file has, and frames written since are found
cat > "$out/bin/ssh" <<'SSH'
#!/bin/sh
while [ $# -gt 0 ]; do case "$1" in -T|-n|-C) shift;; *) break;; esac; done
host=$1; shift
echo "$host: asked" >> "$FAKE_SSH_LOG"
cd "$FAKE_REMOTE_HOME" && HOME=$FAKE_REMOTE_HOME sh -c "$*" | tee -a "$FAKE_SSH_LOG.bytes"
SSH
i=0; while [ $i -lt 20 ]; do cat "$tests/si.xyz"; i=$((i+1)); done > traj.xyz
head -n 2046 traj.xyz > "$FAKE_REMOTE_HOME/traj.xyz"
cat > frames.script <<'SCRIPT'
capture_png NAME_3.png
load_config_forward
capture_png NAME_4.png
load_config_backward
capture_png NAME_3again.png
load_config WHERE:21
capture_png NAME_21.png
load_config_last
capture_png NAME_last.png
shell_marker
reload_config
load_config_last
capture_png NAME_grown.png
quit
SCRIPT
sed -e 's/NAME/here/' -e 's/WHERE/traj.xyz/' -e 's/shell_marker//' frames.script > frames_here.script
"$A" -nowindow -f=frames_here.script traj.xyz:3 < /dev/null > frames_here.log 2>&1
sed -e 's/NAME/far/' -e 's/WHERE/there.example:traj.xyz/' -e 's/shell_marker/pause 4/' frames.script > frames_far.script
: > "$FAKE_SSH_LOG"; rm -f "$FAKE_SSH_LOG.bytes"
(sleep 2; cp traj.xyz "$FAKE_REMOTE_HOME/traj.xyz") &
ATOMEYE_REMOTE_FRAMES_MB=0 "$A" -nowindow -f=frames_far.script there.example:traj.xyz:3 < /dev/null > frames_far.log 2>&1
wait
grep -q "its frames are fetched as they are asked for" frames_far.log || { why="the frames were not fetched one by one"; exit 1; }
for f in 3 4 3again 21; do
    cmp here_$f.png far_$f.png || { why="frame $f fetched by itself differs"; exit 1; }
done
# (the last frame there was number 30 when it was asked for, then 39)
cmp here_last.png far_grown.png || { why="frames written since were not found by reload_config"; exit 1; }
if cmp -s far_last.png far_grown.png; then why="reload_config changed nothing"; exit 1; fi
test "$(wc -l < "$FAKE_SSH_LOG")" -eq 1 || { why="ssh was run $(wc -l < "$FAKE_SSH_LOG") times for one file"; exit 1; }
sent=$(wc -c < "$FAKE_SSH_LOG.bytes"); all=$(wc -c < traj.xyz)
test "$sent" -lt $((all/2)) || { why="$sent bytes were sent of a file of $all"; exit 1; }
test -z "$(ls "$TMPDIR")" || { why="copies were left behind"; exit 1; }

fi

# a .zip of files of a frame each is a trajectory: the frames are its
# .xyz files in the order of the numbers in their names, each unpacked
# when it is asked for (packed and not, and with the 64-bit records of a
# large archive); Python makes the archives
if [ -n "$PYTHON" ]; then
head -n 66 "$tests/si.xyz" > one.xyz
tail -n +67 "$tests/si.xyz" > two.xyz
$PYTHON - <<'PY'
import zipfile
one, two = open("one.xyz").read(), open("two.xyz").read()
def archive(name, how, large=False, strip=False):
    with zipfile.ZipFile(name, "w", how) as z:
        z.writestr("README.txt", "not a frame")
        z.writestr("__MACOSX/run/._md_1.xyz", "nor this")
        for k in (10, 2, 1, 9, 3):
            text = one if k % 2 else two
            info = zipfile.ZipInfo("run/md_%d.xyz" % k)
            info.compress_type = how
            with z.open(info, "w", force_zip64=large) as f:
                f.write((text.rstrip("\n") if strip else text).encode())
archive("packed.zip", zipfile.ZIP_DEFLATED)
archive("stored.zip", zipfile.ZIP_STORED)
archive("large.zip", zipfile.ZIP_DEFLATED, large=True)
archive("noend.zip", zipfile.ZIP_DEFLATED, strip=True)
with zipfile.ZipFile("none.zip", "w") as z:
    z.writestr("a.txt", "x")
PY
# (md_1 md_2 md_3 md_9 md_10 are one two one one two)
cat > zip.script <<'SCRIPT'
capture_png zip_0.png
load_config_forward
capture_png zip_1.png
load_config_last
capture_png zip_4.png
load_config_backward
capture_png zip_3.png
load_config none.zip
load_config NAME.zip:2
capture_png zip_2.png
quit
SCRIPT
printf 'capture_png one.png\nload_config two.xyz\ncapture_png two.png\nquit\n' > onetwo.script
"$A" -nowindow -f=onetwo.script one.xyz < /dev/null > onetwo.log 2>&1
for z in packed stored large noend; do
    rm -f zip_?.png
    sed "s/NAME/$z/" zip.script > z.script
    "$A" -nowindow -f=z.script $z.zip < /dev/null > zip_$z.log 2>&1
    grep -q "$z.zip: 5 frames" zip_$z.log || { why="$z.zip: its frames were not found"; exit 1; }
    for f in 0:one 1:two 4:two 3:one 2:one; do
        cmp zip_${f%:*}.png ${f#*:}.png || { why="$z.zip: frame ${f%:*} is not the file it should be"; exit 1; }
    done
    grep -q "no .xyz or .extxyz files in it" zip_$z.log || { why="an archive without frames was not refused"; exit 1; }
done
# an archive on another computer: its list and then each file as it is
# asked for come through the one ssh, and are unpacked here
if [ -z "$windows" ]; then
    cp packed.zip large.zip "$FAKE_REMOTE_HOME/"
    for z in packed large; do
        rm -f zip_?.png
        sed -e "s/NAME/there.example:$z/" -e "s/load_config none.zip//" zip.script > z.script
        : > "$FAKE_SSH_LOG"
        ATOMEYE_REMOTE_FRAMES_MB=0 "$A" -nowindow -f=z.script there.example:$z.zip < /dev/null > zip_far_$z.log 2>&1
        grep -q "an archive of 5 frames" zip_far_$z.log || { why="$z.zip there was not opened as an archive"; exit 1; }
        for f in 0:one 1:two 4:two 3:one 2:one; do
            cmp zip_${f%:*}.png ${f#*:}.png || { why="$z.zip there: frame ${f%:*} is not the file it should be"; exit 1; }
        done
        test "$(wc -l < "$FAKE_SSH_LOG")" -eq 1 || { why="ssh was run $(wc -l < "$FAKE_SSH_LOG") times for one archive"; exit 1; }
    done
    # (a small one is copied whole and opened here)
    rm -f zip_?.png
    sed -e "s/NAME/there.example:packed/" -e "s/load_config none.zip//" zip.script > z.script
    "$A" -nowindow -f=z.script there.example:packed.zip < /dev/null > zip_far_small.log 2>&1
    cmp zip_4.png two.png && cmp zip_2.png one.png || { why="a small archive there was not opened"; exit 1; }
fi
test -z "$(ls "$TMPDIR")" || { why="what was unpacked was left behind"; exit 1; }
fi

# files of one frame each with numbers in their names are stepped through
# as a sequence, as files of other kinds are; a file of several frames is
# stepped through by its frames, whatever its name
head -n 66 "$tests/si.xyz" > seq_1.xyz
tail -n +67 "$tests/si.xyz" > seq_2.xyz
cp seq_1.xyz seq_10.xyz
cp "$tests/si.xyz" both_1.xyz
cp "$tests/si.xyz" both_2.xyz
cat > seq.script <<'SCRIPT'
capture_png seq_a.png
load_config_forward
capture_png seq_b.png
load_config_last
load_config_backward
capture_png seq_c.png
load_config_forward
load_config_forward
capture_png seq_d.png
quit
SCRIPT
"$A" -nowindow -f=seq.script seq_1.xyz < /dev/null > seq.log 2>&1
grep -q 'reading from "seq_2.xyz"' seq.log && grep -q 'reading from "seq_10.xyz"' seq.log || { why="a sequence of .xyz files was not stepped through"; exit 1; }
if cmp -s seq_a.png seq_b.png; then why="stepping on in a sequence of .xyz files changed nothing"; exit 1; fi
cmp seq_b.png seq_c.png || { why="back from the last of a sequence of .xyz files"; exit 1; }
cmp seq_a.png seq_d.png || { why="on from the last of a sequence of .xyz files"; exit 1; }
"$A" -nowindow -f=seq.script both_1.xyz < /dev/null > both.log 2>&1
if grep -q 'reading from "both_2.xyz"' both.log; then why="a file of two frames was stepped past"; exit 1; fi
grep -q 'reading from "both_1.xyz" frame 1 of 2' both.log || { why="the frames of a numbered file were not stepped through"; exit 1; }

# (The viewer is given ten seconds in which to notice a change made after
# one: on a busy machine the change itself can come seconds late.)
# watch: a file here that grows by a frame is followed
head -n 66 "$tests/si.xyz" > grow.xyz
cat > watch.script <<'SCRIPT'
watch 0.2
capture_png watch_before.png
pause 10
capture_png watch_after.png
watch off
quit
SCRIPT
(sleep 1; tail -n +67 "$tests/si.xyz" >> grow.xyz) &
"$A" -nowindow -f=watch.script grow.xyz < /dev/null > watch.log 2>&1
wait
cmp xyz1.png watch_after.png || { grep -n "watch\|Config_load_arrays\|png\|frame" watch.log | tail -n 20; why="watch did not show the new frame ($(grep -c "Config_load_arrays" watch.log) loads, $(cmp -l xyz1.png watch_after.png | wc -l) bytes differ, before: $(cmp -l watch_before.png watch_after.png | wc -l))"; exit 1; }
if cmp -s watch_before.png watch_after.png; then echo "watch: nothing changed"; exit 1; fi

# watch: the newest of a numbered sequence
cp fe.cfg seq001.cfg
cat > watchseq.script <<'SCRIPT'
watch 0.2
pause 10
capture_png watchseq_after.png
quit
SCRIPT
printf 'load_config water.pdb\ncapture_png pdb.png\nquit\n' > pdb.script
cp "$tests/water.pdb" . && "$A" -nowindow -f=pdb.script si.xyz < /dev/null > pdb.log 2>&1
# (a second configuration in CFG format: the first with an atom moved)
sed 's/^0.000000 0.000000 0.000000$/0.050000 0.050000 0.050000/' fe.cfg > moved.cfg
printf 'capture_png moved.png\nquit\n' > moved.script
"$A" -nowindow -f=moved.script moved.cfg < /dev/null > moved.log 2>&1
(sleep 1; cp moved.cfg seq002.cfg) &
"$A" -nowindow -f=watchseq.script seq001.cfg < /dev/null > watchseq.log 2>&1
wait
cmp moved.png watchseq_after.png || { why="watch did not show the new file of the sequence"; exit 1; }

# a URL, through curl
python=$(command -v python3 || command -v python || true)
if command -v curl > /dev/null && [ -n "$python" ]; then
    "$python" -u -m http.server --bind 127.0.0.1 --directory "$out/there" 0 > "$out/server.out" 2>&1 &
    server=$!
    port=
    for i in 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20; do
        port=$(sed -n 's/.*port \([0-9][0-9]*\).*/\1/p' "$out/server.out" | head -n 1)
        [ -n "$port" ] && break
        sleep 0.25
    done
    if [ -n "$port" ]; then
        cat > url.script <<SCRIPT
capture_png url_xyz1.png
load_config http://127.0.0.1:$port/run/00001.cfg?download=1
capture_png url_cfg.png
load_config http://127.0.0.1:$port/missing.xyz
capture_png url_after_error.png
quit
SCRIPT
        env -u http_proxy -u HTTP_PROXY -u all_proxy -u ALL_PROXY NO_PROXY=127.0.0.1 no_proxy=127.0.0.1 \
            "$A" -nowindow -f=url.script "http://127.0.0.1:$port/si.xyz:1" < /dev/null > url.log 2>&1
        cmp xyz1.png url_xyz1.png || { why="a URL with a frame"; exit 1; }
        cmp cfg.png url_cfg.png || { why="a URL by command"; exit 1; }
        cmp cfg.png url_after_error.png || { why="the viewer did not carry on after a URL that is not there"; exit 1; }
        grep -q "curl could not get it" url.log
    else
        echo "(no web server: URLs not tested)"
    fi
else
    echo "(no curl or python: URLs not tested)"
fi
# a NetCDF trajectory in the AMBER convention shows what the Extended XYZ
# file it was made from does: each of the classic formats, coordinates in
# double precision, the atoms said by number or by symbol, for all frames
# or for each
if [ "$2" != "no-extxyz" ] && [ -n "$PYTHON" ]; then
    "$PYTHON" "$tests/make_nc.py" --demo nc.xyz 12 8
    "$PYTHON" "$tests/make_nc.py" --demo nc3.xyz 3 8
    "$PYTHON" "$tests/make_nc.py" nc.xyz nc_1.nc 1 d static
    "$PYTHON" "$tests/make_nc.py" nc.xyz nc_2.nc 2 d record
    "$PYTHON" "$tests/make_nc.py" nc.xyz nc_5.nc 5 d species
    "$PYTHON" "$tests/make_nc.py" nc.xyz nc_f.nc 1 f static
    cat > nc.script <<'SCRIPT'
resize 200 150
capture_png NAME_0.png
load_config_forward
capture_png NAME_1.png
load_config_last
aux_property_coloring w
capture_png NAME_last.png
load_config_backward
aux_property_coloring tag
capture_png NAME_10.png
load_config WHERE:4
capture_png NAME_4.png
quit
SCRIPT
    sed -e 's/NAME/ncx/' -e 's/WHERE/nc.xyz/' nc.script > ncx.script
    "$A" -nowindow -f=ncx.script nc.xyz < /dev/null > ncx.log 2>&1
    for v in 1 2 5 f; do
        sed -e "s/NAME/nc$v/" -e "s/WHERE/nc_$v.nc/" nc.script > nc$v.script
        "$A" -nowindow -f=nc$v.script nc_$v.nc < /dev/null > nc$v.log 2>&1 || { why="nc_$v.nc was not shown"; exit 1; }
        grep -q 'reading from "nc_'$v'.nc" frame 11 of 12' nc$v.log || { why="nc_$v.nc: its 12 frames were not found"; exit 1; }
        [ $v = f ] && continue
        for f in 0 1 last 10 4; do
            cmp ncx_$f.png nc${v}_$f.png || { why="nc_$v.nc: frame $f is not that of the .xyz file"; exit 1; }
        done
    done
    # (single precision is not the same picture to the last pixel, but is
    # the same frames)
    if cmp -s ncf_0.png ncf_last.png; then why="nc_f.nc: its frames are all one"; exit 1; fi
    # a file that has grown is read again from its header
    "$PYTHON" "$tests/make_nc.py" nc3.xyz grow.nc 2 d static
    printf 'resize 200 150\nload_config_last\nshell_marker\nreload_config\nload_config_last\naux_property_coloring w\ncapture_png grow_last.png\nquit\n' | sed 's/shell_marker/pause 2/' > grow.script
    (sleep 1; "$PYTHON" "$tests/make_nc.py" nc.xyz grow.tmp 2 d static; mv grow.tmp grow.nc) &
    grower=$!
    "$A" -nowindow -f=grow.script grow.nc < /dev/null > grow.log 2>&1
    wait $grower
    grep -q 'frame 2 of 3' grow.log || { why="grow.nc: its first 3 frames were not found"; exit 1; }
    cmp ncx_last.png grow_last.png || { why="the frames written to a NetCDF file since were not found"; exit 1; }
    # what is not one says so
    printf '\211HDF\r\n\032\n and so on' > four.nc
    cp nc.xyz not.nc
    "$A" -nowindow -f=ncx.script four.nc < /dev/null > ncbad.log 2>&1 || true
    grep -q "is a NetCDF-4 (HDF5) file" ncbad.log || { why="a NetCDF-4 file was not named as one"; exit 1; }
    # NetCDF-4, which is HDF5 and read with that library where the viewer
    # has it: a file written by the NetCDF library, packed, of the frames
    # make_nc.py --demo makes
    "$PYTHON" "$tests/make_nc.py" --demo nc4.xyz 4 3
    cp "$tests/nc4.nc" nc4.nc
    cat > nc4.script <<'SCRIPT'
resize 200 150
capture_png NAME_0.png
load_config_forward
capture_png NAME_1.png
load_config_last
aux_property_coloring w
capture_png NAME_last.png
load_config_backward
aux_property_coloring tag
capture_png NAME_2.png
reload_config
quit
SCRIPT
    sed -e 's/NAME/nc4x/' nc4.script > nc4x.script
    "$A" -nowindow -f=nc4x.script nc4.xyz < /dev/null > nc4x.log 2>&1
    sed -e 's/NAME/nc4/' nc4.script > nc4n.script
    if "$A" -nowindow -f=nc4n.script nc4.nc < /dev/null > nc4.log 2>&1; then
        grep -q 'reading from "nc4.nc" frame 3 of 4' nc4.log || { why="nc4.nc: its 4 frames were not found"; exit 1; }
        for f in 0 1 last 2; do
            cmp nc4x_$f.png nc4_$f.png || { why="nc4.nc: frame $f is not that of the .xyz file"; exit 1; }
        done
        if [ -z "$windows" ]; then
            # on another computer: HDF5 asks for the pieces it reads
            cp nc4.nc "$FAKE_REMOTE_HOME/far4.nc"
            sed -e 's/NAME/nc4far/' nc4.script > nc4far.script
            : > "$FAKE_SSH_LOG"
            ATOMEYE_REMOTE_FRAMES_MB=0 "$A" -nowindow -f=nc4far.script there.example:far4.nc < /dev/null > nc4far.log 2>&1
            grep -q "its frames are fetched as they are asked for" nc4far.log || { why="the frames of a NetCDF-4 file there were not fetched one by one"; exit 1; }
            for f in 0 1 last 2; do
                cmp nc4x_$f.png nc4far_$f.png || { why="far4.nc: frame $f fetched by itself differs"; exit 1; }
            done
            test "$(wc -l < "$FAKE_SSH_LOG")" -eq 1 || { why="ssh was run $(wc -l < "$FAKE_SSH_LOG") times for one NetCDF-4 file"; exit 1; }
        fi
        echo "(NetCDF-4 read with HDF5)"
    else
        grep -q "built without the HDF5" nc4.log || { why="nc4.nc was not shown"; exit 1; }
        echo "(no HDF5 in this viewer: NetCDF-4 not tested)"
    fi
    "$A" -nowindow -f=ncx.script not.nc < /dev/null > ncbad.log 2>&1 || true
    grep -q "is not a NetCDF file" ncbad.log || { why="a file that is not NetCDF was not refused"; exit 1; }
    # on another computer: the header, then the record of each frame asked for
    if [ -z "$windows" ]; then
        cp nc_2.nc "$FAKE_REMOTE_HOME/far.nc"
        # (three of its twelve frames, and those built ahead)
        sed -e 's/NAME/ncfar/' -e '/load_config_backward/,$d' nc.script > ncfar.script
        echo quit >> ncfar.script
        : > "$FAKE_SSH_LOG"; rm -f "$FAKE_SSH_LOG.bytes"
        ATOMEYE_REMOTE_FRAMES_MB=0 "$A" -nowindow -f=ncfar.script there.example:far.nc < /dev/null > ncfar.log 2>&1
        grep -q "its frames are fetched as they are asked for" ncfar.log || { why="the frames of a NetCDF file there were not fetched one by one"; exit 1; }
        for f in 0 1 last; do
            cmp ncx_$f.png ncfar_$f.png || { why="far.nc: frame $f fetched by itself differs"; exit 1; }
        done
        test "$(wc -l < "$FAKE_SSH_LOG")" -eq 1 || { why="ssh was run $(wc -l < "$FAKE_SSH_LOG") times for one NetCDF file"; exit 1; }
        sent=$(wc -c < "$FAKE_SSH_LOG.bytes"); all=$(wc -c < nc_2.nc)
        test "$sent" -lt $((all*3/4)) || { why="$sent bytes were sent of a NetCDF file of $all"; exit 1; }
    fi
fi

# a file that ASE reads is written out again by it, frame by frame, as
# Extended XYZ: the pictures are those of the file ASE itself makes of it
if [ "$2" != "no-extxyz" ] && [ -n "$PYTHON" ] && "$PYTHON" -c "import ase" 2> /dev/null; then
    "$PYTHON" "$tests/make_nc.py" --demo ase_in.xyz 6 3
    "$PYTHON" - <<'PY'
from ase.io import read, write
from ase.io.trajectory import Trajectory
frames = read("ase_in.xyz", ":")
with Trajectory("ase_run.traj", "w") as t:
    for atoms in frames:
        t.write(atoms)
write("ase_run.xdatcar", frames, format="vasp-xdatcar")
try:
    import ase_extxyz
    out = "cextxyz"
except ImportError:
    out = "extxyz"
write("ase_ref.xyz", read("ase_run.traj", ":"), format=out)
write("ase_refx.xyz", read("ase_run.xdatcar", ":", format="vasp-xdatcar"), format=out)
PY
    cat > ase.script <<'SCRIPT'
resize 200 150
capture_png NAME_0.png
load_config_forward
capture_png NAME_1.png
load_config_last
capture_png NAME_last.png
reload_config
quit
SCRIPT
    for c in ref:ase_ref.xyz traj:ase_run.traj pre:ase:ase_run.traj refx:ase_refx.xyz x:ase+vasp-xdatcar:ase_run.xdatcar; do
        sed "s/NAME/ase_${c%%:*}/" ase.script > ase1.script
        ATOMEYE_PYTHON="$PYTHON" "$A" -nowindow -f=ase1.script "${c#*:}" < /dev/null > ase_${c%%:*}.log 2>&1 || { why="${c#*:} was not shown"; exit 1; }
    done
    grep -q "Reading ase_run.traj with ASE" ase_traj.log || { why="a .traj file was not given to ASE"; exit 1; }
    grep -q "frame 5 of 6" ase_pre.log || { why="ase:ase_run.traj: its 6 frames were not found"; exit 1; }
    for f in 0 1 last; do
        cmp ase_ref_$f.png ase_traj_$f.png || { why="ase_run.traj: frame $f is not what ASE makes of it"; exit 1; }
        cmp ase_ref_$f.png ase_pre_$f.png || { why="ase:ase_run.traj: frame $f is not what ASE makes of it"; exit 1; }
        cmp ase_refx_$f.png ase_x_$f.png || { why="ase+vasp-xdatcar: frame $f is not what ASE makes of it"; exit 1; }
    done
    # a frame asked for by number, and what cannot be converted
    printf 'resize 200 150\ncapture_png ase_at.png\nquit\n' > ase_at.script
    "$A" -nowindow -f=ase_at.script ase_ref.xyz:1 < /dev/null > ase_at_ref.log 2>&1
    mv ase_at.png ase_at_ref.png
    ATOMEYE_PYTHON="$PYTHON" "$A" -nowindow -f=ase_at.script ase_run.traj:1 < /dev/null > ase_at.log 2>&1
    cmp ase_at_ref.png ase_at.png || { why="ase_run.traj:1 is not its frame 1"; exit 1; }
    ATOMEYE_PYTHON="$PYTHON" "$A" -nowindow -f=ase_at.script ase:nothere.traj < /dev/null > ase_bad.log 2>&1 || true
    grep -q "there is no such file here for ASE to read" ase_bad.log || { why="a file that is not there was not said to be"; exit 1; }
    ATOMEYE_PYTHON="$PYTHON" "$A" -nowindow -f=ase_at.script ase:ase.script < /dev/null > ase_bad.log 2>&1 || true
    grep -q "ASE could not read it" ase_bad.log || { why="a file ASE cannot read was not said to be"; exit 1; }
    ATOMEYE_PYTHON=/nonexistent/python "$A" -nowindow -f=ase_at.script ase:ase_run.traj < /dev/null > ase_bad.log 2>&1 || true
    grep -q "this needs Python" ase_bad.log || { why="a Python that is not there was not said to be"; exit 1; }
else
    echo "(no ASE: conversion by it not tested)"
fi

# a trajectory at a URL whose server gives the part of a file that is
# asked for is shown without all of it being fetched, and shows what the
# file does here: an Extended XYZ file a piece at a time as far as the
# frame wanted, a NetCDF file and an archive just what is looked at
if [ -f nc.xyz ] && [ -f packed.zip ] && command -v curl > /dev/null; then
    mkdir "$out/web"
    cp nc.xyz nc_2.nc packed.zip "$out/web/"
    [ -f nc4.nc ] && cp nc4.nc "$out/web/"
    "$PYTHON" -u "$tests/range_server.py" "$out/web" "$out/web.asked" > "$out/ranges.out" 2>&1 &
    ranges=$!
    port=
    i=0
    while [ $i -lt 120 ]; do
        port=$(sed -n 's/.*port \([0-9][0-9]*\).*/\1/p' "$out/ranges.out" | head -n 1)
        [ -n "$port" ] && break
        sleep 0.25
        i=$((i+1))
    done
    [ -n "$port" ] || { why="the web server of the tests did not start: $(cat "$out/ranges.out")"; exit 1; }
    web="http://127.0.0.1:$port"
    viewer() { env -u http_proxy -u HTTP_PROXY -u all_proxy -u ALL_PROXY NO_PROXY=127.0.0.1 no_proxy=127.0.0.1 ATOMEYE_REMOTE_FRAMES_MB=0 "$A" -nowindow "$@" < /dev/null; }
    sent() { awk '{ b += $3 } END { printf "%d\n", b }' "$out/web.asked"; }
    size() { wc -c < "$1" | tr -d ' '; }
    for v in x 2; do
        if [ $v = x ]; then f=nc.xyz; else f=nc_2.nc; fi
        : > "$out/web.asked"
        sed -e "s/NAME/web$v/" -e "s|WHERE|$web/$f|" nc.script > web$v.script
        viewer -f=web$v.script "$web/$f" > web$v.log 2>&1 || { why="$f at a URL was not shown"; exit 1; }
        grep -q "its frames are fetched as they are asked for" web$v.log || { why="$f at a URL was fetched whole"; exit 1; }
        for k in 0 1 last 10 4; do
            cmp ncx_$k.png web${v}_$k.png || { why="$f at a URL: frame $k is not that of the file"; exit 1; }
        done
        # (nothing twice, whatever the order)
        [ "$(sent)" -le $(( $(size $f) + 16 )) ] || { why="$f at a URL: more was fetched than there is of it"; exit 1; }
        # the first frames need the beginning only
        : > "$out/web.asked"
        printf 'resize 200 150\ncapture_png webfew_0.png\nload_config_forward\ncapture_png webfew_1.png\nquit\n' > webfew.script
        viewer -f=webfew.script "$web/$f" > webfew.log 2>&1
        cmp ncx_0.png webfew_0.png || { why="$f at a URL: its first frame"; exit 1; }
        cmp ncx_1.png webfew_1.png || { why="$f at a URL: its second frame"; exit 1; }
        [ "$(sent)" -lt $(( $(size $f) / 2 )) ] || { why="$f at a URL: half of it and more was fetched for two frames"; exit 1; }
    done
    # an archive, and a NetCDF-4 file where the viewer reads them
    printf 'resize 200 150\ncapture_png NAME_0.png\nload_config WHERE:2\ncapture_png NAME_2.png\nload_config_last\ncapture_png NAME_last.png\nquit\n' > webz.script
    sed -e 's/NAME/webzx/' -e 's/WHERE/packed.zip/' webz.script > webzx.script
    "$A" -nowindow -f=webzx.script packed.zip < /dev/null > webzx.log 2>&1
    sed -e 's/NAME/webzu/' -e "s|WHERE|$web/packed.zip|" webz.script > webzu.script
    viewer -f=webzu.script "$web/packed.zip" > webzu.log 2>&1 || { why="an archive at a URL was not shown"; exit 1; }
    grep -q "an archive of 5 frames" webzu.log || { why="an archive at a URL: its frames were not found"; exit 1; }
    for k in 0 2 last; do
        cmp webzx_$k.png webzu_$k.png || { why="an archive at a URL: frame $k is not that of the archive"; exit 1; }
    done
    if [ -f nc4.nc ] && ! grep -q "built without the HDF5" nc4.log; then
        sed -e 's/NAME/web4x/' -e 's/WHERE/nc4.nc/' webz.script > web4x.script
        "$A" -nowindow -f=web4x.script nc4.nc < /dev/null > web4x.log 2>&1
        sed -e 's/NAME/web4u/' -e "s|WHERE|$web/nc4.nc|" webz.script > web4u.script
        viewer -f=web4u.script "$web/nc4.nc" > web4u.log 2>&1 || { why="a NetCDF-4 file at a URL was not shown"; exit 1; }
        for k in 0 2 last; do
            cmp web4x_$k.png web4u_$k.png || { why="a NetCDF-4 file at a URL: frame $k is not that of the file"; exit 1; }
        done
    fi
    # frames written to the file since are found when it is asked again
    "$PYTHON" "$tests/make_nc.py" --demo "$out/web/grow.xyz" 3 8
    printf 'resize 200 150\nload_config_last\npause 2\nreload_config\nload_config_last\naux_property_coloring w\ncapture_png webgrow_last.png\nquit\n' > webgrow.script
    (sleep 1; cp nc.xyz "$out/web/grow.tmp"; mv "$out/web/grow.tmp" "$out/web/grow.xyz") &
    grower=$!
    viewer -f=webgrow.script "$web/grow.xyz" > webgrow.log 2>&1
    wait $grower
    cmp ncx_last.png webgrow_last.png || { why="the frames written to a file at a URL since were not found"; exit 1; }
    # a server that sends all of a file whatever is asked for: all is fetched
    port=
    [ -z "$server" ] || port=$(sed -n 's/.*port \([0-9][0-9]*\).*/\1/p' "$out/server.out" | head -n 1)
    if [ -n "$port" ]; then
        cp nc.xyz "$out/there/whole.xyz"
        sed -e 's/NAME/webw/' -e "s|WHERE|http://127.0.0.1:$port/whole.xyz|" nc.script > webw.script
        viewer -f=webw.script "http://127.0.0.1:$port/whole.xyz" > webw.log 2>&1 || { why="a file at a URL without parts was not shown"; exit 1; }
        if grep -q "its frames are fetched as they are asked for" webw.log; then why="a server that gives no parts was asked for them"; exit 1; fi
        for k in 0 1 last 10 4; do
            cmp ncx_$k.png webw_$k.png || { why="a file at a URL without parts: frame $k"; exit 1; }
        done
    fi
    kill $ranges 2>/dev/null || true
    ranges=
else
    echo "(no curl or no Python: parts of files at URLs not tested)"
fi

# on Windows the viewer starts ssh.exe, which the script above cannot
# stand in for: with a program that can (tests/fake_ssh.c), a trajectory
# there is asked for frame by frame through the one ssh, as elsewhere
if [ -n "$windows" ] && [ -n "$fake_ssh" ] && [ -f nc.xyz ] && [ -f packed.zip ]; then
    mkdir "$out/winbin"
    cp "$fake_ssh" "$out/winbin/ssh.exe"
    PATH="$out/winbin:$PATH"
    cp nc.xyz "$FAKE_REMOTE_HOME/win.xyz"
    cp nc_2.nc "$FAKE_REMOTE_HOME/win.nc"
    cp packed.zip "$FAKE_REMOTE_HOME/win.zip"
    for f in win.xyz win.nc; do
        : > "$FAKE_SSH_LOG"
        sed -e "s/NAME/${f%.*}${f#*.}/" -e "s|WHERE|there.example:$f|" nc.script > winssh.script
        ATOMEYE_REMOTE_FRAMES_MB=0 "$A" -nowindow -f=winssh.script there.example:$f < /dev/null > winssh_$f.log 2>&1 || { why="$f through ssh.exe was not shown"; exit 1; }
        grep -q "its frames are fetched as they are asked for" winssh_$f.log || { why="$f through ssh.exe was fetched whole"; exit 1; }
        for k in 0 1 last 10 4; do
            cmp ncx_$k.png ${f%.*}${f#*.}_$k.png || { why="$f through ssh.exe: frame $k is not that of the file"; exit 1; }
        done
        test "$(wc -l < "$FAKE_SSH_LOG")" -eq 1 || { why="ssh.exe was run $(wc -l < "$FAKE_SSH_LOG") times for $f"; exit 1; }
    done
    printf 'resize 200 150\ncapture_png NAME_0.png\nload_config WHERE:2\ncapture_png NAME_2.png\nload_config_last\ncapture_png NAME_last.png\nquit\n' > winz.script
    sed -e 's/NAME/winzx/' -e 's/WHERE/packed.zip/' winz.script > winzx.script
    "$A" -nowindow -f=winzx.script packed.zip < /dev/null > winzx.log 2>&1
    sed -e 's/NAME/winzs/' -e 's/WHERE/there.example:win.zip/' winz.script > winzs.script
    ATOMEYE_REMOTE_FRAMES_MB=0 "$A" -nowindow -f=winzs.script there.example:win.zip < /dev/null > winzs.log 2>&1 || { why="an archive through ssh.exe was not shown"; exit 1; }
    for k in 0 2 last; do
        cmp winzx_$k.png winzs_$k.png || { why="an archive through ssh.exe: frame $k is not that of the archive"; exit 1; }
    done
    # an ssh that cannot connect is said to have failed
    ATOMEYE_REMOTE_FRAMES_MB=0 "$A" -nowindow -f=winzs.script nowhere:win.xyz < /dev/null > winno.log 2>&1 || true
    grep -q "ssh could not get it" winno.log || { why="an ssh.exe that failed was not said to have"; exit 1; }
    echo "(frames through ssh.exe)"
fi

[ -n "$windows" ] || test -z "$(ls "$TMPDIR")" || { echo "copies were left behind:"; ls -R "$TMPDIR"; exit 1; }
echo "remote and watch tests passed"
