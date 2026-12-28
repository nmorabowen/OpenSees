#!/usr/bin/env bash
# LADRUNO -- Ladruno OpenSees fork addition
# build_linux_mumps_mixed.sh -- WP-260g: build OpenSeesMP on Linux against ONE MUMPS
# prefix that holds both arithmetics (s + d), and record what was linked.
#
# Why a script: the P1 prototype binary linked libsmumps.a from one MUMPS build and
# libdmumps.a / libmumps_common.a from another (its build log and its script disagreed
# on which), so its SMUMPS could not be traced. This script refuses a prefix that does
# not hold all four MUMPS archives itself and prints their md5 before configuring;
# CMake prints the SMUMPS path + md5 again ("Ladruno WP-260g:" lines in configure.log)
# and links the prefix's libmetis.a and force-includes its dmumps_c.h by itself.
#
# STATUS: written for esmeralda (Debian 13 stack) after build_p1.sh, NOT run yet --
# the WP-260g PR was built and tested on Windows only. First run: check configure.log
# for the WP-260g lines and the symbol counts printed at the end.
#
# Usage (all paths absolute):
#   LADRUNO_SRC=/path/to/OpenSees            # fork checkout (branch with WP-260g)
#   LADRUNO_BUILD=/path/to/build             # build directory (reconfigured from scratch)
#   LADRUNO_MUMPS_PREFIX=/path/to/mumps      # lib/{libdmumps,libsmumps,libmumps_common,libpord}.a
#                                            # (+ lib/libmetis.a if built with METIS), include/
#   LADRUNO_STACK=/path/to/stack             # compilers, MPI, ScaLAPACK, OpenBLAS, HDF5, Tcl
#   JOBS=16                                  # optional
#   bash Ladruno_scripts/build_linux_mumps_mixed.sh
set -euo pipefail

: "${LADRUNO_SRC:?set LADRUNO_SRC to the fork checkout}"
: "${LADRUNO_BUILD:?set LADRUNO_BUILD to the build directory}"
: "${LADRUNO_MUMPS_PREFIX:?set LADRUNO_MUMPS_PREFIX to the s+d MUMPS prefix}"
: "${LADRUNO_STACK:?set LADRUNO_STACK to the software stack prefix}"
JOBS=${JOBS:-16}
M=$LADRUNO_MUMPS_PREFIX
V=$LADRUNO_STACK

echo "=== MUMPS prefix: $M ==="
for a in libdmumps.a libsmumps.a libmumps_common.a libpord.a; do
  if [ ! -f "$M/lib/$a" ] || [ -L "$M/lib/$a" ]; then
    echo "ERROR: $M/lib/$a is missing or a symlink -- one MUMPS build must provide all four"
    exit 1
  fi
done
for h in smumps_c.h dmumps_c.h mumps_c_types.h; do
  [ -f "$M/include/$h" ] || { echo "ERROR: $M/include/$h missing"; exit 1; }
done
md5sum "$M"/lib/libdmumps.a "$M"/lib/libsmumps.a "$M"/lib/libmumps_common.a "$M"/lib/libpord.a
[ -f "$M/lib/libmetis.a" ] && md5sum "$M/lib/libmetis.a"
grep -h "MUMPS_VERSION " "$M"/include/dmumps_c.h "$M"/include/smumps_c.h || true

mkdir -p "$LADRUNO_BUILD/logs"
cd "$LADRUNO_BUILD"
rm -rf CMakeCache.txt CMakeFiles
export PATH=$V/bin:/usr/bin:/bin

cmake "$LADRUNO_SRC" \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH="$V" \
  -DCMAKE_C_COMPILER=/usr/bin/gcc \
  -DCMAKE_CXX_COMPILER=/usr/bin/g++ \
  -DCMAKE_Fortran_COMPILER=/usr/bin/gfortran \
  -DMPI_C_COMPILER="$V/bin/mpicc" \
  -DMPI_CXX_COMPILER="$V/bin/mpicxx" \
  -DMPI_Fortran_COMPILER="$V/bin/mpif90" \
  -DMUMPS_DIR="$M/lib" \
  -DMUMPS_INCLUDE_DIR="$M/include" \
  -DLADRUNO_MUMPS_SINGLE=ON \
  -DSCALAPACK_LIBRARIES="$V/lib/libscalapack.so" \
  -DBLA_VENDOR=OpenBLAS \
  -DHDF5_C_COMPILER_EXECUTABLE="$V/bin/h5cc" \
  -DEigen3_DIR="$V/share/eigen3/cmake" \
  -DTCL_INCLUDE_PATH="$V/include" \
  -DTCL_LIBRARY="$V/lib/libtcl8.6.so" \
  -DTK_INCLUDE_PATH="$V/include" \
  -DTK_LIBRARY="$V/lib/libtcl8.6.so" \
  "-DCMAKE_CXX_STANDARD_LIBRARIES=-lgomp" \
  -DPython_LIBRARIES= \
  -DLADRUNO_MKL_FEAST_LINUX=OFF \
  -DLADRUNO_MKL_PARDISO_LINUX=OFF \
  -DLADRUNO_OPENMP=ON \
  "-DCMAKE_INSTALL_RPATH=$V/lib;$V/lib64" \
  -DCMAKE_BUILD_WITH_INSTALL_RPATH=ON \
  > logs/configure.log 2>&1 || { echo CONFIGURE_FAIL; tail -50 logs/configure.log; exit 1; }

echo "=== configure: what is linked ==="
grep -E "Ladruno WP-194|Ladruno WP-260g|CMake Error" logs/configure.log
grep -q "Ladruno WP-260g: SMUMPS library = $M/lib/libsmumps.a" logs/configure.log || {
  echo "ERROR: CMake did not pick the prefix's libsmumps.a"; exit 1; }

echo "=== building OpenSeesMP (-j $JOBS) ==="
cmake --build . --target OpenSeesMP -j "$JOBS" > logs/build-OpenSeesMP.log 2>&1 || {
  echo BUILD_FAIL; grep -m10 -B2 -A6 "error:" logs/build-OpenSeesMP.log; exit 1; }

echo "=== binary ==="
echo "smumps_c symbols: $(nm OpenSeesMP | grep -c ' T smumps_c')"
echo "dmumps_c symbols: $(nm OpenSeesMP | grep -c ' T dmumps_c')"
echo "LadrunoMumpsMixed symbols: $(nm -C OpenSeesMP | grep -c 'LadrunoMumpsMixed::')"
ldd OpenSeesMP | grep -E "not found|mpi|blas|scalapack|tcl|gomp" || true
md5sum OpenSeesMP
echo "BUILD_WP260G_OK"
