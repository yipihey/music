#!/usr/bin/env bash
# Build MUSIC as both the stock `MUSIC` executable and a C-ABI shared library
# `libmusic_capi.dylib` that the EnzoNG.jl `MusicLib` (over CodeBridge) loads to
# drive cosmological-IC generation in-process — the same Julia-library style used
# for Enzo/RAMSES/Arepo.
#
# Two stages, mirroring EnzoModules/deps/build_grid_darwin.sh:
#   1. CMake-configure + build stock MUSIC (compiles every src/*.cc + plugin object,
#      including the C-ABI shim src/music_capi.cc).
#   2. Link libmusic_capi.dylib from those exact objects + the same dependency libs.
#
# Apple Silicon / Homebrew specifics: OpenMP via libomp (MUSIC's CMake adds the
# compile flags but not the link, so we pass -lomp explicitly), FFTW/GSL/HDF5 from
# Homebrew. CLASS (network FetchContent) and PANPHASIA (Fortran) are disabled — the
# built-in Eisenstein&Hu transfer function + MUSIC RNG cover cosmological zoom ICs.
# (Set MUSIC_PANPHASIA=ON with a Homebrew gfortran to enable PANPHASIA; the link
#  line then also needs -lgfortran.)
#
# Usage:  bash deps/build_music_darwin.sh [music_repo_root]
# Output: <root>/build/MUSIC  and  <root>/build/libmusic_capi.dylib
set -euo pipefail

ROOT="${1:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
BUILD="$ROOT/build"
OMP="$(brew --prefix libomp)"
FFTW="$(brew --prefix fftw)"
GSL="$(brew --prefix gsl)"
HDF5="$(brew --prefix hdf5)"
NPROC="$(sysctl -n hw.ncpu)"

echo "== MUSIC C-ABI build =="
echo "   root  = $ROOT"
echo "   libomp= $OMP"

# ── stage 1: configure + build stock MUSIC (re-globs src/*.cc, so the shim is in) ──
cmake -B "$BUILD" -S "$ROOT" -G "Unix Makefiles" \
  -DCMAKE_BUILD_TYPE=Release \
  -DENABLE_CLASS=OFF -DENABLE_PANPHASIA=${MUSIC_PANPHASIA:-OFF} \
  -DCODE_PRECISION=DOUBLE \
  -DCMAKE_PREFIX_PATH="/opt/homebrew;$FFTW;$OMP" \
  -DFFTW3_DIRECTORY="$FFTW" \
  -DCMAKE_CXX_FLAGS_RELEASE="-O3 -Wall" \
  -DCMAKE_C_FLAGS_RELEASE="-O3 -Wall" \
  -DOpenMP_CXX_FLAGS="-Xpreprocessor -fopenmp -I$OMP/include" \
  -DOpenMP_CXX_LIB_NAMES=omp \
  -DOpenMP_C_FLAGS="-Xpreprocessor -fopenmp -I$OMP/include" \
  -DOpenMP_C_LIB_NAMES=omp \
  -DOpenMP_omp_LIBRARY="$OMP/lib/libomp.dylib" \
  -DCMAKE_EXE_LINKER_FLAGS="-L$OMP/lib -lomp -Wl,-rpath,$OMP/lib"

cmake --build "$BUILD" -j"$NPROC"

# ── stage 2: link the C-ABI shared library from the compiled objects ──────────────
OBJDIR="$BUILD/CMakeFiles/MUSIC.dir"
test -f "$OBJDIR/src/music_capi.cc.o" || {
  echo "ERROR: music_capi.cc.o not found — did the src/*.cc glob pick up the shim?" >&2
  exit 1
}

# Every MUSIC object (incl. main.cc.o, which carries music_run_config + the now-thin
# main; a `main` symbol in a dylib is inert). Collect them portably.
OBJS=()
while IFS= read -r o; do OBJS+=("$o"); done < <(find "$OBJDIR" -name '*.o')

DYLIB="$BUILD/libmusic_capi.dylib"
clang++ -dynamiclib -fPIC -fexceptions \
  -install_name "$DYLIB" \
  -o "$DYLIB" "${OBJS[@]}" \
  "$FFTW/lib/libfftw3_threads.dylib" "$FFTW/lib/libfftw3.dylib" \
  "$GSL/lib/libgsl.dylib" "$GSL/lib/libgslcblas.dylib" \
  "$HDF5/lib/libhdf5.dylib" \
  -L"$OMP/lib" -lomp \
  -Wl,-rpath,"$OMP/lib" -Wl,-rpath,"$FFTW/lib" -Wl,-rpath,"$GSL/lib" -Wl,-rpath,"$HDF5/lib" \
  -Wl,-no_warn_duplicate_libraries -Wl,-ld_classic

echo "== built =="
ls -la "$BUILD/MUSIC" "$DYLIB"
echo "MUSIC_LIB default: $DYLIB"
