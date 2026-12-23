#!/usr/bin/env bash
# Static, PIC FFTW 3.3.10 (double + float, combined threads) for linking into shared
# libraries (libmusic_capi.so) without clashing with other FFTWs in the process.
# Usage: bash deps/build_fftw_pic.sh [prefix]   (default ~/.local/fftw-pic)
set -euo pipefail
PREFIX="${1:-$HOME/.local/fftw-pic}"
W="${FFTW_WORK:-$PREFIX/src}"                  # build directory (60 MB)
[ -f /opt/rh/gcc-toolset-11/enable ] && source /opt/rh/gcc-toolset-11/enable
mkdir -p "$W"; cd "$W"
[ -f fftw-3.3.10.tar.gz ] || curl -sLO https://fftw.org/fftw-3.3.10.tar.gz
[ -d fftw-3.3.10 ] || tar xzf fftw-3.3.10.tar.gz
for p in d f; do
  mkdir -p b$p; ( cd b$p
    X=""; [ $p = f ] && X="--enable-float"
    ../fftw-3.3.10/configure --prefix="$PREFIX" --enable-static --disable-shared --with-pic \
      --enable-threads --with-combined-threads --enable-sse2 --enable-avx --enable-avx2 $X \
      CFLAGS="-O3 -fPIC -fvisibility=hidden"
    make -j16 && make install )
done
