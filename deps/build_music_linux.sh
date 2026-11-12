#!/usr/bin/env bash
# Linux analogue of build_music_darwin.sh: build stock `MUSIC` + the C-ABI shared
# library `libmusic_capi.so` that Music.jl's `MusicLib` (over CodeBridge) loads to
# drive cosmological-IC generation in-process.
#
# Two stages:
#   1. CMake-configure + build MUSIC WITH CLASS enabled (native transfer functions —
#      the only way to get sub-percent agreement with CAMB/CLASS; a hand-fed camb_file
#      mis-normalizes via column-convention mismatch). All src/*.cc + plugins compile,
#      including the C-ABI shim src/music_capi.cc.
#   2. Link libmusic_capi.so (+ PANPHASIA Fortran objects) from those objects + CLASS + FFTW/GSL/HDF5.
#
# LINUX GOTCHAS (cost real time; do not "simplify"):
#   * Objects MUST be -fPIC to go in a .so. Use ONLY `-fPIC` in the *_FLAGS — do NOT
#     add `-fno-pie`: under gcc-toolset-11 `-fno-pie` CANCELS `-fPIC` (re-introduces
#     R_X86_64_32 relocations). And keep CMAKE_POSITION_INDEPENDENT_CODE=OFF, else
#     CMake appends `-fPIE` (executable target default) which also wins over -fPIC.
#   * INCLUDE main.cc.o in the link: it defines the static `TransferFunction_k::type_`
#     (and other globals). A `main` symbol in a .so is inert.
#   * CLASS is fetched once via FetchContent (needs network on first configure); it
#     caches under build/_deps/class-src. libclass{,_cpp}.a are linked statically.
#
# Usage:  bash deps/build_music_linux.sh [music_repo_root]
# Output: <root>/build/MUSIC  and  <root>/build/libmusic_capi.so
set -euo pipefail

ROOT="${1:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
BUILD="${MUSIC_BUILD_DIR:-$ROOT/build}"   # override to keep production build/ untouched
# FETCHCONTENT_SOURCE_DIR_CLASS: reuse an already-fetched CLASS checkout (no network)
CLASS_SRC="${MUSIC_CLASS_SRC:-}"
NPROC="$(nproc)"

# gcc-toolset (RHEL/CentOS devtoolset); harmless if already on PATH.
[ -f /opt/rh/gcc-toolset-11/enable ] && source /opt/rh/gcc-toolset-11/enable

echo "== MUSIC C-ABI Linux build =="
echo "   root = $ROOT"

# PANPHASIA (Jenkins' hierarchical, published-descriptor phases; Fortran) is ON by
# default — gfortran objects link into the .so fine. MUSIC_PANPHASIA=OFF disables it.
PANPHASIA="${MUSIC_PANPHASIA:-ON}"

# ── stage 1: configure + build MUSIC with CLASS + PANPHASIA, PIC (not PIE) ────────
cmake -B "$BUILD" -S "$ROOT" -G "Unix Makefiles" ${CLASS_SRC:+-DFETCHCONTENT_SOURCE_DIR_CLASS=$CLASS_SRC} \
  -DCMAKE_BUILD_TYPE=Release \
  -DENABLE_CLASS=ON -DENABLE_PANPHASIA=$PANPHASIA \
  -DCODE_PRECISION=DOUBLE \
  -DCMAKE_POSITION_INDEPENDENT_CODE=OFF \
  -DCMAKE_C_FLAGS="-fPIC" -DCMAKE_CXX_FLAGS="-fPIC" -DCMAKE_Fortran_FLAGS="-fPIC"

cmake --build "$BUILD" -j"$NPROC"

# ── stage 2: link the C-ABI shared library from ALL compiled objects ──────────────
OBJDIR="$BUILD/CMakeFiles/MUSIC.dir"
test -f "$OBJDIR/src/music_capi.cc.o" || {
  echo "ERROR: music_capi.cc.o not found — did the src/*.cc glob pick up the shim?" >&2
  exit 1
}

OBJS=()
while IFS= read -r o; do OBJS+=("$o"); done < <(find "$OBJDIR" -name '*.o')

SO="$BUILD/libmusic_capi.so"
g++ -shared -fPIC -fopenmp -o "$SO" "${OBJS[@]}" \
  /usr/lib64/libfftw3_threads.so /usr/lib64/libfftw3.so \
  /usr/lib64/libgsl.so /usr/lib64/libgslcblas.so \
  /usr/lib64/libhdf5.so /usr/lib64/libtirpc.so \
  "$BUILD/_deps/class-build/libclass_cpp.a" "$BUILD/_deps/class-build/libclass.a" \
  -lm -lgomp -lpthread -lgfortran -lquadmath

# record what this .so was built with (MusicLib.build_info() reads it)
cat > "$BUILD/libmusic_capi.buildinfo" <<EOF2
source_commit = $(git -C "$ROOT" rev-parse --short HEAD 2>/dev/null || echo unknown)
enable_panphasia = $PANPHASIA
enable_class = ON
code_precision = DOUBLE
built = $(date -u +%Y-%m-%dT%H:%M:%SZ)
EOF2

echo "== built =="
ls -la "$BUILD/MUSIC" "$SO"
echo "MUSIC_LIB default: $SO"
