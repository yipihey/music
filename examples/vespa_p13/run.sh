#!/bin/bash
# usage: run.sh <MUSIC executable> <new run directory>     (THREADS=64 by default; needs ~20 GB RAM and ~15 GB disk at level 26)
set -e
EXE=$(realpath "$1"); HERE=$(cd "$(dirname "$0")" && pwd); OUT=$2
[ -e "$OUT" ] && { echo "$OUT exists"; exit 1; }
mkdir -p "$OUT"; cp "$HERE/music_l26.conf" "$HERE/tf_inside_class.txt" "$OUT/"; cd "$OUT"
export MUSIC_SERIAL_GS=1 OMP_NUM_THREADS=${THREADS:-64}   # serial Gauss-Seidel sweeps: no thread race in the Poisson solver
sed -i "s/^NumThreads .*/NumThreads   = $OMP_NUM_THREADS/" music_l26.conf
rc=0; "$EXE" music_l26.conf > stdout.txt 2> stderr.txt || rc=$?
echo "===== EXIT $rc =====" | tee -a stdout.txt; exit $rc
