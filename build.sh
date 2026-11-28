#!/bin/bash
set -e
cd "$(dirname "$0")"

mpi=/public2/software/mpi/openmpi/4.1.4/gnu
conda="$HOME/miniconda3"
export PATH="$mpi/bin:/usr/bin:$conda/bin:$PATH"

build=build
options=()
if grep -qm1 'AMD EPYC 9755' /proc/cpuinfo; then
  options=(-DCLOVER_QXS=avx512)
  compiler="$conda/bin/x86_64-conda-linux-gnu-g++"
  if [[ -x "$compiler" && -x "$mpi/bin/mpicxx" ]] &&
     "$compiler" -mtune=znver5 -x c++ -fsyntax-only /dev/null 2>/dev/null; then
    build=build/epyc9755
    options+=(-DCMAKE_CXX_COMPILER="$compiler" -DMPI_CXX_COMPILER="$mpi/bin/mpicxx"
      -DCMAKE_CXX_FLAGS=-mtune=znver5
      "-DCMAKE_EXE_LINKER_FLAGS=-Wl,-rpath-link,$mpi/lib -Wl,-rpath-link,/usr/lib64")
  fi
fi
build=${CLOVER_BUILD_DIR:-$build}
cmake -S . -B "$build" -G Ninja -DCMAKE_BUILD_TYPE=Release "${options[@]}" "$@"
cmake --build "$build" -j "$(nproc)"
