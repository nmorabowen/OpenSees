#!/usr/bin/env bash
# The Linux build of the fork, counterpart of build.bat: Conan -> CMake -> Ninja -> dist/.
#
#   Ladruno_scripts/build.sh                      all 5 targets -> dist/
#   Ladruno_scripts/build.sh OpenSeesPy           just the targets named (the rest stay stale in dist/)
#   Ladruno_scripts/build.sh rebuild | clean      wipe this flavor's build tree | and dist/ too
#   Ladruno_scripts/build.sh test [pytest args]   run the suite on the last build (default: -m zone_a), split
#                                                 over processes by file; -n 0 for one process, as in CI
#   Ladruno_scripts/build.sh test-mpi [pytest args]  the tests that launch ranks, on the dist/ just built
#   Ladruno_scripts/build.sh install [venv]       copy dist/ to ~/.local/opt/ladruno-opensees and make
#                                                 `import opensees` use it in venv (default $OPENSEES_VENV)
#   Ladruno_scripts/build.sh shell                a shell in the toolchain container
#
# LADRUNO_FLAVOR  mkl       FEAST + sequential PARDISO, what the -mkl release ships (default)
#                 threaded  PARDISO on the GNU-threaded MKL layer; no FEAST (CMake refuses the pair)
#                 free      no MKL, what Zone-A builds and tests
#                 It picks the solvers of OpenSees and OpenSeesPy. OpenSeesSP, OpenSeesMP and OpenSeesPyMP are
#                 always sequential MKL + MUMPS on the bundled Intel MPI, in their own tree (build/mpi).
# LADRUNO_JOBS    parallel jobs. Default: CPUs, capped at one per 2 GB of RAM.
#
# Everything compiles in a rootless Podman container (linux/Containerfile), so the host's compiler does
# not matter. Conan packages and the compiler cache live in ~/.cache/ladruno-build, shared by worktrees.
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
ROOT=$(cd "$HERE/.." && pwd)
FLAVOR=${LADRUNO_FLAVOR:-mkl}
case $FLAVOR in mkl|threaded|free) ;; *) echo "LADRUNO_FLAVOR must be mkl, threaded or free" >&2; exit 2;; esac
BUILD=$ROOT/build/$FLAVOR
MPIBUILD=$ROOT/build/mpi
ALL="OpenSees OpenSeesPy OpenSeesSP OpenSeesMP OpenSeesPyMP"
DIST=$ROOT/dist
CACHE=${LADRUNO_BUILD_CACHE:-${XDG_CACHE_HOME:-$HOME/.cache}/ladruno-build}

if [ -z "${LADRUNO_IN_CONTAINER:-}" ]; then
  # ---- host side ----
  if [ "${1:-}" = install ]; then
    # A fixed place, so rebuilding or deleting a worktree never changes what other projects import.
    # The previous install is kept as .prev; running processes keep the files they already loaded.
    venv=${2:-${OPENSEES_VENV:-}}
    [ -x "$venv/bin/python" ] || { echo "ERROR: no venv: pass one, or set OPENSEES_VENV" >&2; exit 1; }
    grep -qx "targets: $ALL" "$DIST/BUILD_INFO.txt" 2>/dev/null || {
      echo "ERROR: dist/ is missing or from a partial build; run build.sh with no target first" >&2; exit 1; }
    app=$HOME/.local/opt/ladruno-opensees
    mkdir -p "$(dirname "$app")" "$HOME/.local/bin"
    rm -rf "$app.new"; cp -r "$DIST" "$app.new"
    "$venv/bin/python" -c 'import sys; sys.path.insert(0, sys.argv[1]); import opensees; print("opensees", opensees.ladrunoBuild())' "$app.new/bin"
    rm -rf "$app.prev"; [ ! -d "$app" ] || mv "$app" "$app.prev"
    mv "$app.new" "$app"
    for x in OpenSees OpenSeesSP OpenSeesMP; do ln -sfn "$app/bin/$x" "$HOME/.local/bin/$x"; done
    # Its own name: a plain mpiexec on PATH would capture other MPI programs, or be captured by another MPI.
    ln -sfn "$app/openseesmp/mpiexec" "$HOME/.local/bin/ladruno-mpiexec"
    "$venv/bin/python" "$HERE/wire_venv_pth.py" "$app/bin" "$app/openseesmp"
    exit 0
  fi
  IMAGE=localhost/ladruno-build:$(sha256sum "$HERE/linux/Containerfile" | cut -c1-12)
  podman image exists "$IMAGE" || podman build -t "$IMAGE" -f "$HERE/linux/Containerfile" "$HERE/linux"
  mkdir -p "$CACHE/conan2" "$CACHE/ccache"
  if [ -z "${LADRUNO_JOBS:-}" ]; then
    LADRUNO_JOBS=$(nproc)
    byram=$(awk '/MemTotal/{print int($2/2097152)}' /proc/meminfo)
    [ "$byram" -ge "$LADRUNO_JOBS" ] || LADRUNO_JOBS=$byram
  fi
  # Same paths inside and outside, so compile errors are clickable. A linked worktree keeps its git data
  # in the main checkout, and the build stamps `git log -1`: mount that too, read-only.
  gitdir=$(git -C "$ROOT" rev-parse --path-format=absolute --git-common-dir)
  # Tests get a throwaway overlay: they read the worktree and can write anywhere without changing it.
  overlay=; case ${1:-} in test|test-mpi) overlay=:O;; esac
  mounts=(-v "$ROOT:$ROOT$overlay")
  case $gitdir in "$ROOT"/*) ;; *) mounts+=(-v "$gitdir:$gitdir:ro");; esac
  tty=(); [ -t 0 ] && [ -t 1 ] && tty=(-it)
  exec podman run --rm --init "${tty[@]}" --security-opt label=disable "${mounts[@]}" \
    -v "$CACHE:/cache" -w "$ROOT" \
    -e LADRUNO_IN_CONTAINER=1 -e LADRUNO_FLAVOR="$FLAVOR" -e LADRUNO_JOBS="$LADRUNO_JOBS" \
    -e LADRUNO_FUZZ_TRIALS="${LADRUNO_FUZZ_TRIALS:-200}" \
    -e CONAN_HOME=/cache/conan2 -e CCACHE_DIR=/cache/ccache -e CCACHE_MAXSIZE=10G \
    -e CCACHE_BASEDIR="$ROOT" -e CCACHE_NOHASHDIR=1 \
    "$IMAGE" bash "$ROOT/Ladruno_scripts/build.sh" "$@"
fi

# ---- container side ----
tcl_library() {   # the conan Tcl script library: the interpreter needs its exact patchlevel
  local f; f=$(find "$CONAN_HOME" -name init.tcl -path '*/lib/tcl8.6/*' | head -1)
  [ -n "$f" ] || { echo "ERROR: no conan init.tcl; run a build first" >&2; return 1; }
  dirname "$f"
}

TARGETS=()
case ${1:-} in
  shell) exec bash ;;
  test-mpi)
    shift
    [ -x "$DIST/openseesmp/mpiexec" ] || { echo "ERROR: no MPI targets in dist/; run build.sh first" >&2; exit 1; }
    [ "$(findmnt -no FSTYPE "$ROOT")" = overlay ] || { echo "ERROR: $ROOT is not the throwaway overlay" >&2; exit 1; }
    cd "$ROOT/tests"; rm -f opensees.so
    # Some files look for the Windows names only; the import system ignores .pyd here.
    ln -s opensees.so "$DIST/bin/opensees.pyd"; ln -s OpenSeesMP "$DIST/bin/OpenSeesMP.exe"; ln -s OpenSees "$DIST/bin/OpenSees.exe"
    ln -s mpiexec "$DIST/openseesmp/mpiexec.exe"; ln -s openseesmp.so "$DIST/openseesmp/openseesmp.pyd"
    export PYTHONPATH=$DIST/bin PATH=$DIST/openseesmp:$PATH LADRUNO_DIST=$DIST OMP_NUM_THREADS=1 OMP_WAIT_POLICY=passive
    export LADRUNO_MP_EXE=$DIST/bin/OpenSeesMP LADRUNO_MPIEXEC=$DIST/openseesmp/mpiexec LADRUNO_SERIAL_EXE=$DIST/bin/OpenSees
    case "$*" in *test_*) ;; *) set -- "$@" $(grep -lE 'OpenSeesMP|OpenSeesSP|DIST_MP|mp_dir' test_*.py);; esac
    exec python -m pytest -o faulthandler_timeout=900 "$@"
    ;;
  test)
    shift
    [ -f "$BUILD/OpenSeesPy.so" ] && [ -f "$BUILD/OpenSees" ] || { echo "ERROR: no $FLAVOR build to test" >&2; exit 1; }
    TCL_LIBRARY=$(tcl_library); export TCL_LIBRARY
    export LD_LIBRARY_PATH=/opt/mkl/lib
    # The tests look for tests/opensees.so and build/Release/OpenSees, as Zone-A lays them out.
    [ "$(findmnt -no FSTYPE "$ROOT")" = overlay ] || { echo "ERROR: $ROOT is not the throwaway overlay" >&2; exit 1; }
    rm -rf "$DIST"   # Zone-A has no dist/, and some tests bind to dist/bin/opensees.so when it exists
    mkdir -p "$ROOT/build/Release"
    ln -sfn "$BUILD/OpenSees" "$ROOT/build/Release/OpenSees"
    export LADRUNO_TCL_EXE=$ROOT/build/Release/OpenSees
    ln -sfn "$BUILD/OpenSeesPy.so" "$ROOT/build/Release/opensees.so"
    cp "$BUILD/OpenSeesPy.so" "$ROOT/tests/opensees.so"
    cd "$ROOT/tests"
    [ $# -gt 0 ] || set -- -m zone_a
    # Half the build's jobs: a test process is heavier than a compile, and some tests time themselves.
    # BLAS/OpenMP to one thread per process, or the processes fight for the cores.
    # The 8-thread tests set their own count; passive waiting keeps their idle threads off the other tests'
    # cores (measured: 19 s alone, over 900 s beside a busy suite with the default spinning).
    export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" OPENBLAS_NUM_THREADS=1 OMP_WAIT_POLICY=passive
    exec python -m pytest -n "$(( LADRUNO_JOBS > 3 ? LADRUNO_JOBS / 2 : 1 ))" --dist loadfile -o faulthandler_timeout=900 -o faulthandler_exit_on_timeout=true "$@"
    ;;
esac
WANT=" "
for a in "$@"; do
  case $a in
    clean)   rm -rf "$BUILD" "$MPIBUILD" "$DIST" ;;
    rebuild) rm -rf "$BUILD" "$MPIBUILD" ;;
    OpenSees|OpenSeesPy|OpenSeesSP|OpenSeesMP|OpenSeesPyMP) WANT+="$a " ;;
    *) echo "ERROR: unknown argument '$a' (clean, rebuild, test, test-mpi, install, shell, or one of: $ALL)" >&2; exit 2 ;;
  esac
done
[ "$WANT" != " " ] || WANT=" $ALL "
SEQ=(); MPI=()
for t in $ALL; do
  case $WANT in *" $t "*) TARGETS+=("$t"); case $t in OpenSees|OpenSeesPy) SEQ+=("$t");; *) MPI+=("$t");; esac;; esac
done
echo "=== flavor $FLAVOR, ${TARGETS[*]}, -j$LADRUNO_JOBS, $(gcc --version | head -1) ==="

echo "=== Conan (HDF5, Tcl, zlib, Eigen) ==="
[ -f "$CONAN_HOME/profiles/default" ] || conan profile detect
conan install "$ROOT/conanfile.py" --output-folder="$BUILD/conan" -c tools.cmake.cmaketoolchain:generator=Ninja --build=missing
TOOLCHAIN=$(find "$BUILD/conan" -name conan_toolchain.cmake | head -1)

M=/opt/mkl/lib
configure() {   # <build dir> <flags...>
  local dir=$1; shift
  # Python_LIBRARIES is defined but empty: an extension module takes Python's symbols from the interpreter.
  # Linking libpython breaks interpreters that carry it inside (uv's, conda's): it is missing, or it is a
  # second Python in the process.
  # No LAPACK search: it finds the MKL of this image, and Zone-A and the releases use the bundled OTHER/LAPACK.
  cmake -S "$ROOT" -B "$dir" -G Ninja -DCMAKE_TOOLCHAIN_FILE="$TOOLCHAIN" -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_C_COMPILER_LAUNCHER=ccache -DCMAKE_CXX_COMPILER_LAUNCHER=ccache -DCMAKE_EXPORT_COMPILE_COMMANDS=ON \
    -DCMAKE_DISABLE_FIND_PACKAGE_LAPACK=ON \
    -DPython_LIBRARIES= -DPython_INCLUDE_DIRS="$(python3 -c 'import sysconfig; print(sysconfig.get_path("include"))')" \
    -DCMAKE_BUILD_WITH_INSTALL_RPATH=ON '-DCMAKE_INSTALL_RPATH=$ORIGIN/../lib/mkl:$ORIGIN/../lib/impi/lib' "$@"
}
MKLFLAGS=(-DLADRUNO_MKL_FEAST_LINUX=ON -DLADRUNO_MKL_PARDISO_LINUX=ON -DMKL_RT_HINT=$M)
ccache -z >/dev/null

if [ ${#SEQ[@]} -gt 0 ]; then
  echo "=== ${SEQ[*]} ($FLAVOR) ==="
  case $FLAVOR in
    mkl)      FLAGS=("${MKLFLAGS[@]}") ;;
    threaded) FLAGS=(-DLADRUNO_MKL_PARDISO_LINUX=ON -DLADRUNO_MKL_PARDISO_LINUX_THREADED=ON -DMKL_RT_HINT=$M) ;;
    free)     FLAGS=() ;;
  esac
  configure "$BUILD" -DCMAKE_DISABLE_FIND_PACKAGE_MPI=ON "${FLAGS[@]}"
  cmake --build "$BUILD" -j "$LADRUNO_JOBS" --target "${SEQ[@]}"
fi

if [ ${#MPI[@]} -gt 0 ]; then
  echo "=== ${MPI[*]} (Intel MPI + MUMPS) ==="
  I=/opt/impi
  export I_MPI_ROOT=$I
  configure "$MPIBUILD" "${MKLFLAGS[@]}" -DMPI_C_COMPILER=$I/bin/mpicc -DMPI_CXX_COMPILER=$I/bin/mpicxx \
    -DMPI_Fortran_COMPILER=$I/bin/mpif90 -DMUMPS_DIR=/opt/mumps/lib -DMUMPS_INCLUDE_DIR=/opt/mumps/include \
    -DLADRUNO_MUMPS_SINGLE=ON \
    "-DSCALAPACK_LIBRARIES=$M/libmkl_scalapack_lp64.so;$M/libmkl_intel_lp64.so;$M/libmkl_sequential.so;$M/libmkl_core.so;$M/libmkl_blacs_intelmpi_lp64.so"
  cmake --build "$MPIBUILD" -j "$LADRUNO_JOBS" --target "${MPI[@]}"
fi
ccache -s | sed -n 1,6p

built() {   # <target>: the file CMake wrote for it
  case $1 in OpenSees) echo "$BUILD/OpenSees";; OpenSeesPy) echo "$BUILD/OpenSeesPy.so";;
    OpenSeesPyMP) echo "$MPIBUILD/openseesmp.so";; *) echo "$MPIBUILD/$1";; esac
}
for t in "${TARGETS[@]}"; do
  f=$(built "$t"); want=$FLAVOR; case $t in *SP|*MP) want=mpi;; esac
  needs=$(readelf -d "$f" | grep -c 'NEEDED.*libmkl' || true)
  case $want:$needs in free:0|mkl:3|threaded:3|mpi:5) ;; *) echo "ERROR: $f needs $needs MKL libraries, wrong for $want" >&2; exit 1;; esac
  case $t in
    OpenSeesPy|OpenSeesPyMP)
      sym=PyInit_opensees; [ "$t" = OpenSeesPy ] || sym=PyInit_openseesmp
      uniq=$(readelf -sW --dyn-syms "$f" | grep -c ' UNIQUE ' || true)
      [ "$uniq" -eq 0 ] || { echo "ERROR: $f leaks $uniq STB_GNU_UNIQUE dynamic symbols" >&2; exit 1; }
      exp=$(readelf -sW --dyn-syms "$f" | awk 'NR>3 && $7!="UND" && ($5=="GLOBAL"||$5=="WEAK"||$5=="UNIQUE"){print $8}' | sort -u)
      [ "$exp" = "$sym" ] || { echo "ERROR: $f exports unexpected symbols (want only $sym): $exp" >&2; exit 1; }
      ;;
  esac
done

echo "=== dist/ ==="
# Copy to a temporary name, then rename: writing over a loaded .so kills every process that has it mapped.
# The MPI link flags add the image's /opt/impi to the RUNPATH; keep only the paths inside dist/.
put() { cp "$1" "$2.new" && patchelf --set-rpath '$ORIGIN/../lib/mkl:$ORIGIN/../lib/impi/lib' "$2.new" && mv -f "$2.new" "$2"; }
wrap() { cat > "$1.new"; chmod +x "$1.new"; mv -f "$1.new" "$1"; }
mkdir -p "$DIST/bin" "$DIST/lib"
for t in "${TARGETS[@]}"; do
  case $t in
    OpenSees|OpenSeesSP|OpenSeesMP)
      put "$(built "$t")" "$DIST/bin/$t.bin"
      wrap "$DIST/bin/$t" <<W
#!/usr/bin/env bash
# Tcl needs its script library; the build-machine path compiled into the binary does not exist here.
d=\$(dirname "\$(readlink -f "\$0")")
TCL_LIBRARY="\$d/../lib/tcl8.6" exec "\$d/$t.bin" "\$@"
W
      ;;
    OpenSeesPy) put "$(built "$t")" "$DIST/bin/opensees.so" ;;
    OpenSeesPyMP) mkdir -p "$DIST/openseesmp"; put "$(built "$t")" "$DIST/openseesmp/openseesmp.so" ;;
  esac
done
if [ ${#MPI[@]} -gt 0 ]; then
  mkdir -p "$DIST/openseesmp"
  if [ ! -f "$DIST/lib/impi/lib/libmpi.so.12" ]; then
    mkdir -p "$DIST/lib/impi/bin" "$DIST/lib/impi/lib"
    cp -L /opt/impi/bin/{mpiexec.hydra,hydra_pmi_proxy,hydra_bstrap_proxy} "$DIST/lib/impi/bin/"
    for l in libmpi.so.12 libmpifort.so.12 libmpicxx.so.12; do cp -L "/opt/impi/lib/$l" "$DIST/lib/impi/lib/"; done
    mkdir -p "$DIST/lib/impi/opt/mpi"; cp -rL /opt/impi/opt/mpi/libfabric "$DIST/lib/impi/opt/mpi/"
    [ ! -d /opt/impi/etc ] || cp -rL /opt/impi/etc "$DIST/lib/impi/"
  fi
  wrap "$DIST/openseesmp/mpiexec" <<'W'
#!/usr/bin/env bash
# The bundled Intel MPI launcher, set for ranks on this one machine: shared memory, started without ssh.
# For several machines set I_MPI_FABRICS=shm:ofi and I_MPI_HYDRA_BOOTSTRAP=ssh.
d=$(cd "$(dirname "$(readlink -f "$0")")/../lib/impi" && pwd)
export I_MPI_ROOT=$d I_MPI_FABRICS=${I_MPI_FABRICS:-shm} I_MPI_HYDRA_BOOTSTRAP=${I_MPI_HYDRA_BOOTSTRAP:-fork}
export FI_PROVIDER_PATH=$d/opt/mpi/libfabric/lib/prov LD_LIBRARY_PATH=$d/opt/mpi/libfabric/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
exec "$d/bin/mpiexec.hydra" "$@"
W
fi
[ -f "$DIST/lib/tcl8.6/init.tcl" ] || { mkdir -p "$DIST/lib/tcl8.6"; cp -r "$(tcl_library)/." "$DIST/lib/tcl8.6/"; }
if [ "$FLAVOR" != free ] || [ ${#MPI[@]} -gt 0 ]; then
  mkdir -p "$DIST/lib/mkl"
  for l in intel_lp64 sequential gnu_thread core def mc3 avx2 avx512 vml_def vml_avx2 vml_avx512 vml_cmpt scalapack_lp64 blacs_intelmpi_lp64; do
    for f in "$M/libmkl_$l.so.2"; do [ ! -f "$f" ] || [ -f "$DIST/lib/mkl/${f##*/}" ] || cp "$f" "$DIST/lib/mkl/"; done
  done
fi
printf 'flavor: %s\ngit_sha: %s\ndirty: %s\nbuilt_utc: %s\ntargets: %s\n' "$FLAVOR" "$(git -C "$ROOT" rev-parse HEAD)" \
  "$(git -C "$ROOT" status --porcelain --untracked-files=no 2>/dev/null | wc -l) file(s)" "$(date -u +%FT%TZ)" "${TARGETS[*]}" | tee "$DIST/BUILD_INFO.txt"
