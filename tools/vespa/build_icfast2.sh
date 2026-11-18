#!/bin/bash
# Vespa IC-fast 2 MUSIC build with ONE consistent FFTW (core + its own OpenMP threading lib) fixed by DT_RPATH, so LD_LIBRARY_PATH (the aocl
# module puts AOCL's libfftw3 first) cannot swap the core under a different threading library.  (The earlier builds linked /lib64's
# libfftw3_threads with AOCL's libfftw3 at run time.)  FFTW=aocl (default) or sys.  Both give the same speed at 8/16 threads (L26 inside +
# outside: 205/145 s aocl, 211/148 s sys); the AOCL build is bit-identical to the earlier mixed build.
#   tools/vespa/build_icfast2.sh <build dir> [aocl|sys]
set -e
B=$1; V=${2:-aocl}
if [ $V = sys ]; then LD=/usr/lib64; INC=/usr/include; else LD=/opt/aocl-linux-gcc-3.1.0/3.1.0/lib; INC=/opt/aocl-linux-gcc-3.1.0/3.1.0/include; fi
SRC=$(cd $(dirname $0)/../.. && pwd); mkdir -p $B; cd $B
F=""; for p in "" f l; do U=DOUBLE; [ "$p" = f ] && U=SINGLE; [ "$p" = l ] && U=LONGDOUBLE
  F="$F -DFFTW3_${U}_SERIAL_LIBRARY=$LD/libfftw3$p.so -DFFTW3_${U}_THREADS_LIBRARY=$LD/libfftw3${p}_omp.so -DFFTW3_${U}_OPENMP_LIBRARY=$LD/libfftw3${p}_omp.so"; done
cmake -DCMAKE_BUILD_TYPE=Release -DENABLE_CLASS=ON -DENABLE_HYREC=ON -DENABLE_PANPHASIA=ON -DENABLE_TESTS=OFF \
      -DFETCHCONTENT_SOURCE_DIR_CLASS=${MUSIC_CLASS_SRC:-$HOME/Projects/music/build/_deps/class-src} -DFFTW3_INCLUDE_DIR=$INC $F \
      "-DCMAKE_EXE_LINKER_FLAGS=-Wl,--disable-new-dtags -Wl,-rpath,$LD" $SRC > cmake.log 2>&1
make -j32 MUSIC > make.log 2>&1
ldd MUSIC | grep fftw; readelf -d MUSIC | grep RPATH
