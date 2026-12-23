#!/bin/bash
# usage: make_tables.sh <class source directory> <new output directory>
# Recomputes the tables with CLASS. The MUSIC build leaves the source in build/_deps/class-src. Compares the result with the stored tables.
set -e
SRC=$(realpath "$1"); HERE=$(cd "$(dirname "$0")" && pwd); [ -e "$2" ] && { echo "$2 exists"; exit 1; }
mkdir -p "$2"; OUT=$(realpath "$2"); cp -r "$SRC" "$OUT/class_build"      # build in a copy: the MUSIC build tree stays unchanged
( cd "$OUT/class_build" && make clean > /dev/null 2>&1 || true; cd "$OUT/class_build" && make -j"${THREADS:-16}" class > "$OUT/make.log" 2>&1 )
cd "$OUT"; cp "$HERE/run_p13.ini" .; OMP_NUM_THREADS=${THREADS:-16} ./class_build/class run_p13.ini > log_class.txt 2>&1
"$HERE/unpack.sh" "$OUT/stored"; python3 -I "$HERE/compare_tables.py" "$OUT" "$OUT/stored"
