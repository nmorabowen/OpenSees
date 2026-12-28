@echo off
setlocal enabledelayedexpansion
REM ==========================================================================
REM  build.bat — drive the OpenSees build end to end
REM
REM  Prereqs (one-time, on this machine) -- install them all in one shot with:
REM       powershell -ExecutionPolicy Bypass -File Ladruno_scripts\install_prereqs.ps1
REM    1. Visual Studio 2022 Community (with the C++ workload + Windows SDK)
REM    2. Intel oneAPI Base + HPC toolkit (compiler, MKL, MPI)
REM    3. CMake 3.23+, Ninja, Python 3.12, Git
REM    4. Conan 2.x  (pip install --user conan)
REM    5. MUMPS 5.5.1 source archive at mumps-archive\mumps_src.tar.gz
REM       (downloaded once from https://mumps-solver.org/MUMPS_5.5.1.tar.gz;
REM        install_prereqs.ps1 does NOT fetch this -- build.bat Step 1 does)
REM
REM  Usage (from a fresh cmd.exe):
REM    cd <fork-clone-root>                   (e.g. C:\Users\nmora\Github\OpenSees)
REM    Ladruno_scripts\build.bat              -> build everything
REM    Ladruno_scripts\build.bat clean        -> wipe build/install/dist, rebuild
REM    Ladruno_scripts\build.bat rebuild      -> wipe build/, rebuild
REM    Ladruno_scripts\build.bat <target>     -> rebuild only that target
REM                                              (OpenSees, OpenSeesSP, OpenSeesMP,
REM                                               OpenSeesPy, OpenSeesPyMP)
REM    Ladruno_scripts\build.bat installer    -> build everything, then wrap dist\
REM                                              into Ladruno_files\*_setup.exe
REM    Ladruno_scripts\build.bat clean installer  -> the full release recipe
REM
REM  `installer` is REFUSED alongside explicit targets: build.bat only refreshes
REM  dist\ for the targets it built, so a partial build would be packaged into a
REM  plausible-looking but MIXED setup.exe. Package from a full build only.
REM
REM  Incremental rebuilds after source edits in OpenSees\: just re-run this
REM  script. CMake + Ninja handle dependency tracking.
REM ==========================================================================

REM This script lives in Ladruno_scripts/. Resolve the project root one level up.
set "SCRIPT_DIR=%~dp0"
if "%SCRIPT_DIR:~-1%"=="\" set "SCRIPT_DIR=%SCRIPT_DIR:~0,-1%"
pushd "%SCRIPT_DIR%\.."
set "ROOT=%CD%"
popd

REM After the fork-restructure, Ladruno_scripts/ lives inside OpenSees/, so
REM ROOT itself is the OpenSees source root.
set "SRC=%ROOT%"
set "BUILD=%ROOT%\build"
set "BUILD_DIR=%BUILD%\build\Release"
set "INSTALL=%ROOT%\install"
set "DIST=%ROOT%\dist"
set "PROFILE=%SCRIPT_DIR%\opensees-msvc-static.profile"

REM ----- Locate Python 3.12 (machine-agnostic) -----------------------------
REM Ladruno: PYEXE was a single hardcoded user path, which broke on any other
REM machine. Honor an explicitly-set PYEXE first; otherwise probe the common
REM install locations for a python.exe and fall back to `where python`.
if defined PYEXE if exist "%PYEXE%" goto :pyexe_ok
set "PYEXE="
for %%P in (
    "%LOCALAPPDATA%\Programs\Python\Python312\python.exe"
    "C:\Users\nmora\AppData\Local\Python\pythoncore-3.12-64\python.exe"
    "%ProgramFiles%\Python312\python.exe"
) do if not defined PYEXE if exist "%%~P" set "PYEXE=%%~P"
if not defined PYEXE for /f "delims=" %%P in ('where python 2^>nul') do if not defined PYEXE set "PYEXE=%%P"
if not defined PYEXE (echo ERROR: could not locate a Python 3.12 interpreter; set PYEXE explicitly & exit /b 1)
:pyexe_ok
echo === Using Python: %PYEXE% ===

set "MUMPS_SRC=%ROOT%\mumps-src"
set "MUMPS_BUILD=%ROOT%\mumps-build"
set "MUMPS_INSTALL=%ROOT%\mumps-install"
set "MUMPS_ARCHIVE=%ROOT%\mumps-archive"

REM Ladruno WP-260g: LADRUNO_MUMPS_PREFIX builds against an EXTERNAL MUMPS prefix
REM holding lib\ and include\ instead of the in-tree 5.5.1 double-only build, for
REM example the s+d MUMPS 5.9.0 + METIS toolchain that `-precision single` needs:
REM   set LADRUNO_MUMPS_PREFIX=C:\Users\nmb\toolchains\mumps-5.9.0-metis-sd
REM Step 1 then never builds MUMPS: the prefix must already hold dmumps.lib.
REM CMake links smumps.lib and metis.lib from it when present and prints their
REM paths and the smumps.lib md5 in the configure log ^(WP-260g lines^).
if not defined LADRUNO_MUMPS_PREFIX goto :mumps_prefix_done
set "MUMPS_INSTALL=%LADRUNO_MUMPS_PREFIX%"
if not exist "%MUMPS_INSTALL%\lib\dmumps.lib" (
    echo ERROR: LADRUNO_MUMPS_PREFIX=%LADRUNO_MUMPS_PREFIX% has no lib\dmumps.lib
    exit /b 1
)
echo === Using external MUMPS prefix: %MUMPS_INSTALL% ===
:mumps_prefix_done

set "MKL_BIN=C:\Program Files (x86)\Intel\oneAPI\mkl\latest\bin"
set "ICOMP_BIN=C:\Program Files (x86)\Intel\oneAPI\compiler\latest\bin"

REM Ladruno ADR-75: mirror MKL runtime DLLs by BASE NAME, never by full
REM filename. Intel version-stamps the SONAME and BUMPS it across releases --
REM oneMKL 2025.x shipped mkl_core.2.dll / mkl_intel_thread.2.dll, oneMKL
REM 2026.1 ships mkl_core.3.dll / mkl_intel_thread.3.dll (scalapack + blacs
REM stayed at .2). The previous hardcoded ".2.dll" list was guarded by
REM `if exist`, so after an MKL upgrade it silently copied NOTHING and left the
REM old version's DLLs in dist\ -- a shipped package that either fails to load
REM (mkl_core.3.dll not found, since the newly linked import libs reference the
REM .3 SONAME) or runs a different MKL than it was built against. The copy
REM loops glob "<base>.*.dll" and purge dist\mkl_*.dll first, so a version bump
REM can neither be missed nor leave two generations behind.
REM See BUILD_GOTCHAS.md 9 (companion to 8, the oneAPI-2026 Fortran split).
REM Ladruno ADR-75 P1d: `mkl_avx10` added — oneMKL 2026.1 ships mkl_avx10.3.dll as
REM a NEW CPU-dispatch kernel alongside mkl_avx512/mkl_mc3. Absent on 2025, where
REM the glob simply matches nothing; missing on AVX10 hardware it would either
REM fail to dispatch or silently fall back to a slower kernel.
set "MKL_RUNTIME_DLLS=mkl_intel_thread mkl_core mkl_def mkl_avx2 mkl_avx512 mkl_avx10 mkl_mc3 mkl_scalapack_lp64 mkl_blacs_intelmpi_lp64"

REM Same hazard for the OpenMP runtime: `compiler\latest` can point at a
REM runtime-only Intel package (see setup_env.bat 2a) -- that one DOES carry
REM libiomp5md.dll, but if a future one doesn't, fall back to the newest
REM compiler dir that has it rather than silently shipping no OpenMP runtime.
set "ONEAPI_COMPILER=C:\Program Files (x86)\Intel\oneAPI\compiler"
if exist "%ICOMP_BIN%\libiomp5md.dll" goto :iomp_ok
for /f "delims=" %%D in ('dir /b /ad /o-n "%ONEAPI_COMPILER%" 2^>nul') do (
    if not defined ICOMP_HIT if exist "%ONEAPI_COMPILER%\%%D\bin\libiomp5md.dll" (
        set "ICOMP_HIT=1"
        set "ICOMP_BIN=%ONEAPI_COMPILER%\%%D\bin"
    )
)
:iomp_ok
set "IMPI_BIN=C:\Program Files (x86)\Intel\oneAPI\mpi\latest\bin"
set "IMPI_LIBFABRIC=C:\Program Files (x86)\Intel\oneAPI\mpi\latest\opt\mpi\libfabric\bin"

REM ----- Argument parsing --------------------------------------------------
REM Ladruno: scan the WHOLE arg list. Recognized verbs (clean / rebuild /
REM installer) are pulled out; every other token is a build target.
REM   - Was `set MODE=%1` (first arg only), which silently dropped extra targets
REM     -- `build.bat OpenSeesPy OpenSeesPyMP` built only OpenSeesPy.
REM   - `installer` chains build_inno_installer.ps1 after a successful build so
REM     the whole release is one command.
set "MODE="
set "WANT_CLEAN="
set "WANT_REBUILD="
set "WANT_INSTALLER="
for %%A in (%*) do (
    if /i "%%~A"=="clean" (
        set "WANT_CLEAN=1"
    ) else if /i "%%~A"=="rebuild" (
        set "WANT_REBUILD=1"
    ) else if /i "%%~A"=="installer" (
        set "WANT_INSTALLER=1"
    ) else (
        if defined MODE (set "MODE=!MODE! %%~A") else (set "MODE=%%~A")
    )
)

REM A partial build must never be packaged. build.bat refreshes dist\ only for
REM the targets it built, so `build.bat OpenSees installer` would wrap a stale
REM opensees.pyd -- and a 4-of-5 build drops dist\openseesmp entirely -- into a
REM setup.exe that looks fine and ships a MIXED install. Refuse loudly.
if defined WANT_INSTALLER if defined MODE (
    echo ERROR: `installer` cannot be combined with explicit targets.
    echo        Requested targets: %MODE%
    echo        Packaging requires a FULL build so dist\ is coherent. Use:
    echo            Ladruno_scripts\build.bat installer
    echo            Ladruno_scripts\build.bat clean installer
    exit /b 1
)

if defined WANT_CLEAN (
    echo Wiping build/, install/, dist/ ...
    rmdir /s /q "%BUILD%"   2>nul
    rmdir /s /q "%INSTALL%" 2>nul
    rmdir /s /q "%DIST%"    2>nul
) else if defined WANT_REBUILD (
    echo Wiping build/ ...
    rmdir /s /q "%BUILD%" 2>nul
)

set "TARGETS=OpenSees OpenSeesSP OpenSeesMP OpenSeesPy OpenSeesPyMP"
if defined MODE set "TARGETS=%MODE%"

REM ----- Load toolchain ----------------------------------------------------
REM setup_env.bat (vcvars64 + 3x oneAPI vars.bat) is the slow part of a build.
REM Skip it when the toolchain is already active in this shell:
REM   - `set SKIP_SETUP_ENV=1` before running, to force-skip (you manage the
REM     toolchain yourself), OR
REM   - `call Ladruno_scripts\setup_env.bat` ONCE in your cmd window, then run
REM     build.bat repeatedly -- the LADRUNO_TOOLCHAIN_LOADED sentinel is
REM     inherited and we auto-skip the reload.
REM Within a single build.bat run the sentinel can't carry across runs (this
REM script's setlocal discards it at endlocal), so the pre-load-once workflow
REM is what actually saves time.
if defined SKIP_SETUP_ENV (
    echo === Toolchain reload skipped ^(SKIP_SETUP_ENV set^) ===
) else if defined LADRUNO_TOOLCHAIN_LOADED (
    echo === Toolchain already loaded in this shell; skipping setup_env.bat ===
) else (
    echo === Loading toolchain ===
    call "%SCRIPT_DIR%\setup_env.bat" || (echo setup_env.bat failed & exit /b 1)
)

REM ----- 1. MUMPS: build once if not already installed ---------------------
if not exist "%MUMPS_INSTALL%\lib\dmumps.lib" (
    echo.
    REM Keep the banner's parens escaped as ^ and the caret form below, and
    REM keep THIS COMMENT ITSELF FREE OF PARENS. cmd ends a parenthesized
    REM block at the first unescaped closing paren anywhere inside it --
    REM including one in a REM. That is what used to break here: the banner
    REM said one-time, 15-20 min in bare parens, which closed this
    REM `if not exist` block early. MUMPS then configured/built/installed on
    REM EVERY build, the else arm ran too, and seeding mumps-install per
    REM BUILD_GOTCHAS section 6 silently did nothing. See BUILD_GOTCHAS 10b.
    echo === Step 1: Building MUMPS 5.5.1 ^(one-time, ~15-20 min^) ===
    if not exist "%MUMPS_ARCHIVE%\mumps_src.tar.gz" (
        echo.
        echo MUMPS source archive not found. Downloading from upstream:
        if not exist "%MUMPS_ARCHIVE%" mkdir "%MUMPS_ARCHIVE%"
        curl -L -o "%MUMPS_ARCHIVE%\mumps_src.tar.gz" ^
             "https://mumps-solver.org/MUMPS_5.5.1.tar.gz"
        if errorlevel 1 (
            echo ERROR: failed to download MUMPS source. Manually place the
            echo archive at %MUMPS_ARCHIVE%\mumps_src.tar.gz
            exit /b 1
        )
    )
    if not exist "%MUMPS_SRC%" (
        echo Cloning scivision/mumps build system...
        git clone --depth 1 --branch v5.5.1.5 ^
            https://github.com/scivision/mumps.git "%MUMPS_SRC%"
        if errorlevel 1 (echo MUMPS clone failed & exit /b 1)
    )
    if exist "%MUMPS_BUILD%" rmdir /s /q "%MUMPS_BUILD%"
    REM intsize64=OFF: 32-bit Fortran INTEGER, matches Intel MPI's default
    REM LP64 layer and OpenSees' LP64 ScaLAPACK linkage. Setting this ON
    REM produces "Instance Error 1 in DMUMPS_F77" at runtime under Intel MPI.
    cmake -S "%MUMPS_SRC%" -B "%MUMPS_BUILD%" -G Ninja ^
        -DCMAKE_BUILD_TYPE=Release ^
        -DCMAKE_C_COMPILER=cl -DCMAKE_Fortran_COMPILER=ifx ^
        -Dintsize64=OFF -Darith=d ^
        -DBUILD_SHARED_LIBS=OFF -DBUILD_TESTING=OFF ^
        -Dlocal="%MUMPS_ARCHIVE%" ^
        -DCMAKE_INSTALL_PREFIX="%MUMPS_INSTALL%" ^
        -DCMAKE_MSVC_RUNTIME_LIBRARY=MultiThreaded
    if errorlevel 1 (echo MUMPS configure failed & exit /b 1)
    cmake --build "%MUMPS_BUILD%" -j 8
    if errorlevel 1 (echo MUMPS build failed & exit /b 1)
    cmake --install "%MUMPS_BUILD%"
    if errorlevel 1 (echo MUMPS install failed & exit /b 1)
) else (
    echo === Step 1: MUMPS already built at %MUMPS_INSTALL% ===
)

REM ----- 2. Conan: fetch / verify deps -------------------------------------
echo.
echo === Step 2: Conan install (HDF5, TCL, ZLIB, Eigen3) ===
conan install "%SRC%\conanfile.py" ^
    --output-folder="%BUILD%" ^
    --profile:host="%PROFILE%" ^
    --profile:build="%PROFILE%" ^
    --build=missing
if errorlevel 1 (echo Conan install failed & exit /b 1)

REM ----- 2b. Pin CMake to the conan-provided copy --------------------------
REM A system-wide CMake 4.x on PATH shadows the conan-pinned 3.31.x and makes
REM the `conan-release` preset configure fail (ZLIB-not-found / preset
REM mismatch) WITHOUT regenerating build.ninja, so the build silently dies at
REM Step 3 with stale binaries left in dist\. Locate the conan cache cmake.exe
REM (now guaranteed present: conan install just ran) and put its dir FIRST on
REM PATH so every `cmake` call below resolves to the matching version.
REM Discovery mirrors the init.tcl cache-grep idiom further down; no hash is
REM hardcoded. See project_build_env_cmake43_conan_zlib build note.
echo.
echo === Step 2b: Pinning CMake to the conan-provided copy ===
set "CONAN_CMAKE="
for /f "delims=" %%I in ('dir /s /b /a-d "%USERPROFILE%\.conan2\cmake.exe" 2^>nul ^| findstr /i "\\p\\bin\\cmake.exe"') do set "CONAN_CMAKE=%%I"
if defined CONAN_CMAKE (
    for %%D in ("!CONAN_CMAKE!") do set "CONAN_CMAKE_DIR=%%~dpD"
    set "PATH=!CONAN_CMAKE_DIR!;!PATH!"
    echo   pinned: !CONAN_CMAKE!
) else (
    echo   WARNING: conan CMake not found in cache; falling back to PATH cmake.
    echo            If configure fails with ZLIB-not-found, a system CMake 4.x
    echo            is likely shadowing the conan 3.31.x — see the build notes.
)
for /f "delims=" %%V in ('cmake --version 2^>^&1 ^| findstr /i "version"') do echo   using %%V

REM ----- 2c. Heal a cache written by a foreign cmake ------------------------
REM If a shadowing cmake ever got as far as configure, it overwrote
REM CMakeCache.txt; reconfiguring that cache with the conan cmake is asking
REM for stale/poisoned results. The cache records which binary wrote it
REM (CMAKE_COMMAND). If that isn't the conan-cache copy, delete JUST the
REM cache file: the next configure is clean, while compiled objects survive
REM (ninja re-runs only what its command hashes say changed).
if defined CONAN_CMAKE if exist "%BUILD_DIR%\CMakeCache.txt" (
    findstr /b /i /c:"CMAKE_COMMAND:INTERNAL=" "%BUILD_DIR%\CMakeCache.txt" | findstr /i ".conan2" >nul
    if errorlevel 1 (
        echo   CMakeCache.txt was written by a non-conan cmake -- deleting it
        echo   ^(one-time clean reconfigure; compiled objects are preserved^)
        del /q "%BUILD_DIR%\CMakeCache.txt"
    )
)

REM ----- 2d. Heal a cache pointing at a VANISHED compiler -------------------
REM Ladruno ADR-75: CMake caches the RESOLVED ABSOLUTE path of each compiler.
REM oneAPI updates re-point the `compiler\latest` junction, and 2026.x ships no
REM Fortran at all -- so a cache written while `latest` was 2025.x holds
REM   CMAKE_Fortran_COMPILER=...\compiler\latest\bin\ifx.exe
REM which simply stops existing after the update, and configure dies with
REM   "is not a full path to an existing compiler tool".
REM Passing -DCMAKE_Fortran_COMPILER=ifx does NOT fix it: the cached absolute
REM path wins. setup_env.bat already fell back to a Fortran-capable compiler;
REM here we just drop a cache that names a compiler which no longer exists.
REM Compiled objects survive (ninja re-runs only what its hashes say changed).
if exist "%BUILD_DIR%\CMakeCache.txt" (
    for /f "usebackq tokens=2 delims==" %%F in (`findstr /b /i /c:"CMAKE_Fortran_COMPILER:" "%BUILD_DIR%\CMakeCache.txt"`) do (
        if not exist "%%F" (
            echo   CMakeCache.txt names a vanished Fortran compiler:
            echo     %%F
            echo   ^(likely a oneAPI update re-pointed compiler\latest^) -- deleting cache
            del /q "%BUILD_DIR%\CMakeCache.txt"
        )
    )
)

REM ----- 3. CMake configure ------------------------------------------------
echo.
echo === Step 3: CMake configure ===
REM Ladruno ADR-1000: the isolated OPS_LadrunoCMS library is OFF by default (a
REM Pattern-B opt-in subsystem, see Ladruno_internal/BUILD_GOTCHAS.md #7). Set
REM LADRUNO_CMS_BUILD=1 before invoking to configure it + its standalone C++
REM numerical checks (MP targets only; needs the oneAPI MPI+MUMPS toolchain this
REM script already sets up). Used by the nightly CMS CI lane. Default => zero
REM footprint on installer/dev builds.
REM Pass the flag EXPLICITLY both ways so a prior CMS-on configure never sticks
REM in the shared CMakeCache and silently poisons the next default build.
if defined LADRUNO_CMS_BUILD (
    set "CMS_FLAGS=-DLADRUNO_CMS=ON -DLADRUNO_CMS_BUILD_TESTS=ON"
) else (
    set "CMS_FLAGS=-DLADRUNO_CMS=OFF -DLADRUNO_CMS_BUILD_TESTS=OFF"
)
REM Ladruno WP-107 (ADR-75b L3-1): the threaded Domain::update element loop is
REM compiled IN by default here, and is still a no-op at runtime because the
REM thread count defaults to 1 (`ladrunoThreads` / LADRUNO_THREADS opt in).
REM DECISION, recorded so it is not re-litigated -- and RE-CONFIRMED by the PR
REM #843 CI fix (2026-09-16) after the opposite was tried and REVERTED. The CMake
REM option defaults OFF; THIS SCRIPT is what turns it ON, so the ON path is the
REM Windows/MSVC canonical build and nothing else. Two reasons, in order:
REM  1. gcc + `-fopenmp` SEGFAULTS an unrelated test (the zero-mass
REM     `system Diagonal` case, test_adr30_projection_p0.py, exit 139, run
REM     35164371356) -- deterministic, at 1 thread, not the threaded loop, and
REM     not reproducible on MSVC. Defaulting the option ON made every bare-cmake
REM     and Zone-A build crash, so the default went back to OFF and CI does NOT
REM     exercise the threaded loop until a Linux ASAN/gdb WP fixes that.
REM  2. The original argument, unchanged: a capability that has to be recompiled
REM     to be tried is a capability nobody tries -- and the serial path is
REM     byte-identical with the option compiled in: WP-107 built this tree both
REM     ways and compared curves at 1 thread on an elastic and a SANISAND deck,
REM     byte-identical both times
REM     (Ladruno_files/testbed/perf/wp107/RESULTS.md section 4).
REM Set LADRUNO_NO_OPENMP=1 to build it out.
REM Passed EXPLICITLY both ways so a prior configure never sticks in the cache.
if defined LADRUNO_NO_OPENMP (
    set "OMP_FLAGS=-DLADRUNO_OPENMP=OFF"
) else (
    set "OMP_FLAGS=-DLADRUNO_OPENMP=ON"
)
REM CMAKE_NINJA_FORCE_RESPONSE_FILE=ON: push include/object/library lists into .rsp files so a
REM DEEP source path (e.g. a .claude\worktrees\<name> build tree) can't blow a cl.exe command line
REM past the Windows ~32 KB CreateProcess limit ("CreateProcess failed. The parameter is incorrect"
REM on the include-heavy OpenSeesPy TUs). Harmless on short paths. — Ladruno build fix.
pushd "%SRC%"
cmake --preset conan-release ^
    -DCMAKE_Fortran_COMPILER=ifx ^
    -DCMAKE_INSTALL_PREFIX="%INSTALL%" ^
    -DPython_EXECUTABLE="%PYEXE%" ^
    -DMUMPS_DIR="%MUMPS_INSTALL%/lib" ^
    -DMUMPS_INCLUDE_DIR="%MUMPS_INSTALL%/include" ^
    %CMS_FLAGS% ^
    %OMP_FLAGS% ^
    -DCMAKE_NINJA_FORCE_RESPONSE_FILE=ON
set "RC=%errorlevel%"
popd
if not "%RC%"=="0" (echo CMake configure failed & exit /b 1)

REM ----- 3b. CMS CI lane: build+run ONLY the isolated library's checks --------
REM When LADRUNO_CMS_BUILD=1 this is a self-contained CMS coverage run: build the
REM standalone numerical checks (which compile the whole OPS_LadrunoCMS library
REM as a dependency), run them under mpiexec -n 4 (the checks skip their 4-rank
REM distributed leg at other sizes), and exit. We deliberately do NOT build the
REM full MP target here -- it is slow and can hit an unrelated MSVC ICE on
REM ASDPlasticMaterial3D. See Ladruno_internal/BUILD_GOTCHAS.md #7.
REM Flattened with a goto guard (not an if(...) wrapper) so the for-loops sit at
REM the SAME nesting depth as the proven Step-4 build loop — batch is fragile
REM about `|| (... & exit /b 1)` nested one level deeper inside an if-paren.
if not defined LADRUNO_CMS_BUILD goto :after_cms_ci
echo.
echo === CMS: building isolated OPS_LadrunoCMS library + numerical checks ===
for %%C in (mumps lanczos hierarchy subspace assembly) do (
    cmake --build "%BUILD_DIR%" --target ladruno_cms_%%C_check -j 8 || (echo CMS check build %%C failed & exit /b 1)
)
REM The unescaped "(mpiexec -n 4)" in this echo used to sit INSIDE the for-body
REM parens: cmd closed the block on that inner ")" and then choked on the
REM trailing "---" with "--- was unexpected at this time", killing the run loop
REM AFTER a fully successful build. Parens inside a parenthesized block must be
REM escaped as ^( ^). — Ladruno build fix.
for %%C in (mumps lanczos hierarchy subspace assembly) do (
    echo.
    echo --- running ladruno_cms_%%C_check ^(mpiexec -n 4^) ---
    "%IMPI_BIN%\mpiexec.exe" -n 4 "%BUILD_DIR%\SRC\system_of_eqn\ladrunoCMS\ladruno_cms_%%C_check.exe" || (echo CMS check %%C FAILED & exit /b 1)
)
echo.
echo === CMS library compiled and all numerical checks passed ===
exit /b 0
:after_cms_ci

REM ----- 4. Build each target ----------------------------------------------
echo.
echo === Step 4: Building targets: %TARGETS% ===
for %%T in (%TARGETS%) do (
    echo.
    echo --- Building %%T ---
    REM `|| (...)` reliably catches a non-zero exit of the immediately
    REM preceding command. The old `if errorlevel 1 (...)` inside this
    REM parenthesized for-body failed to trip on a cmake/ninja link failure
    REM (openseesmp.dll LNK1120) and let Step 5 run on a non-built target.
    cmake --build "%BUILD_DIR%" --target %%T -j 8 || (echo Build of %%T failed & exit /b 1)
)

REM ----- 5. Curate dist ----------------------------------------------------
echo.
echo === Step 5: Copying binaries to dist\ ===
if not exist "%DIST%\bin"         mkdir "%DIST%\bin"
if not exist "%DIST%\lib\tcl8.6"  mkdir "%DIST%\lib\tcl8.6"

REM Ladruno WP-178: EVERY copy into dist\ goes through :copy_or_die. A bare
REM `copy` here used to discard its result: on 2026-10-06 the opensees.pyd copy
REM hit "being used by another process" (a test run had the old pyd loaded),
REM the build exited 0, and dist\bin held a STALE pyd beside fresh exes --
REM AGENTS.md rule 2's mixed binary, made by the script itself.
REM Executables and the OpenSeesPy module
for %%F in (OpenSees.exe OpenSeesSP.exe OpenSeesMP.exe) do (
    if exist "%BUILD_DIR%\%%F" (
        echo   copying %%F
        call :copy_or_die "%BUILD_DIR%\%%F" "%DIST%\bin\%%F" || exit /b 1
    )
)
REM OpenSeesPy is built as OpenSeesPy.dll; Python expects opensees.pyd
if exist "%BUILD_DIR%\OpenSeesPy.dll" (
    echo   copying OpenSeesPy.dll -^> opensees.pyd
    call :copy_or_die "%BUILD_DIR%\OpenSeesPy.dll" "%DIST%\bin\opensees.pyd" || exit /b 1
)

REM ----- OpenSeesPyMP: self-contained MPI Python package ------------------
REM Ladruno Patch 9. Built as openseesmp.dll (CMake OUTPUT_NAME); Python
REM expects openseesmp.pyd. Shipped to a DEDICATED dir, NOT %DIST%\bin: a
REM dist\bin-local impi.dll shadows the oneAPI one and breaks the co-located
REM Tcl OpenSeesSP/MP.exe (MUMPS "Instance Error 1" under -n>1; see the note
REM below). openseesmp.pyd links impi.dll at load time, so it gets a
REM co-located, same-oneAPI-version Intel MPI runtime + Hydra launcher here.
REM It imports as `openseesmp` (rename shim) so it never collides with the
REM sequential `import opensees`. Launch with this dir's own mpiexec, e.g.
REM   %DIST%\openseesmp\mpiexec -n 4 python driver.py
if not exist "%BUILD_DIR%\openseesmp.dll" goto :no_openseesmp
if not exist "%DIST%\openseesmp" mkdir "%DIST%\openseesmp"
echo   copying openseesmp.dll -^> openseesmp\openseesmp.pyd
call :copy_or_die "%BUILD_DIR%\openseesmp.dll" "%DIST%\openseesmp\openseesmp.pyd" || exit /b 1
echo   bundling Intel MPI runtime + Hydra launcher into openseesmp\
for %%M in (impi.dll mpiexec.exe hydra_bstrap_proxy.exe hydra_pmi_proxy.exe hydra_service.exe) do (
    if exist "%IMPI_BIN%\%%M" call :copy_or_die "%IMPI_BIN%\%%M" "%DIST%\openseesmp\%%M" || exit /b 1
)
if exist "%IMPI_LIBFABRIC%\libfabric.dll" call :copy_or_die "%IMPI_LIBFABRIC%\libfabric.dll" "%DIST%\openseesmp\libfabric.dll" || exit /b 1
echo   mirroring MKL runtime into openseesmp\ (self-contained off oneAPI shell)
del /q "%DIST%\openseesmp\mkl_*.dll" 2>nul
for %%B in (%MKL_RUNTIME_DLLS%) do (
    for %%F in ("%MKL_BIN%\%%B.*.dll") do call :copy_or_die "%%F" "%DIST%\openseesmp\%%~nxF" || exit /b 1
)
if exist "%ICOMP_BIN%\libiomp5md.dll" call :copy_or_die "%ICOMP_BIN%\libiomp5md.dll" "%DIST%\openseesmp\libiomp5md.dll" || exit /b 1
:no_openseesmp

REM (OpenSeesPySP packaging removed — Python has no SP subsystem; SP is
REM  Tcl-only via OpenSeesSP.exe. See Ladruno Patch 9 docs.)

REM Intel MKL runtime DLLs. mkl_intel_thread + mkl_core are link-time
REM dependencies; mkl_def / mkl_avx* / mkl_mc3 are CPU kernel DLLs that MKL
REM dlopens at runtime (FATAL "mkl_def.<N>.dll not found" otherwise).
REM mkl_scalapack_lp64 + mkl_blacs_intelmpi_lp64 are needed by OpenSeesSP/MP.
echo   copying Intel MKL runtime DLLs
del /q "%DIST%\bin\mkl_*.dll" 2>nul
for %%B in (%MKL_RUNTIME_DLLS%) do (
    for %%F in ("%MKL_BIN%\%%B.*.dll") do call :copy_or_die "%%F" "%DIST%\bin\%%~nxF" || exit /b 1
)
if exist "%ICOMP_BIN%\libiomp5md.dll" call :copy_or_die "%ICOMP_BIN%\libiomp5md.dll" "%DIST%\bin\libiomp5md.dll" || exit /b 1

REM Intel MPI runtime is deliberately NOT copied into %DIST%\bin. To launch
REM the Tcl OpenSeesSP / OpenSeesMP exes the user runs them via mpiexec,
REM which only works after `setup_env.bat` has activated Intel oneAPI in the
REM shell — that puts the oneAPI impi.dll on PATH. A dist\bin copy would
REM load first and subtly mismatch what mpiexec/MUMPS were built against
REM (manifests as MUMPS "Instance Error 1" under -n>1). The Python MP
REM module does NOT reintroduce this hazard: its Intel MPI runtime lives in
REM the separate, self-contained %DIST%\openseesmp\ (same oneAPI version as
REM its bundled mpiexec, never on the Tcl exes' PATH) — see the OpenSeesPyMP
REM block above.

REM Tcl init.tcl (looked up relative to OpenSees.exe at runtime).
REM `conan cache path tcl/8.6.11` returns the export folder, not the package
REM folder where libs live. The package lives at
REM   %USERPROFILE%\.conan2\p\b\tcl<hash>\p\lib\tcl8.6\init.tcl
REM `dir /s /b` doesn't accept wildcards in directory parts, so we recurse
REM from the conan root and grep the result for the pattern we want.
for /f "delims=" %%I in ('dir /s /b /a-d "%USERPROFILE%\.conan2\init.tcl" 2^>nul ^| findstr "\\p\\lib\\tcl8.6\\init.tcl"') do (
    set "TCL_INIT=%%I"
    goto :got_tcl
)
:got_tcl
if defined TCL_INIT (
    for %%D in ("!TCL_INIT!") do set "TCL_LIB_DIR=%%~dpD"
    echo   copying Tcl library from !TCL_LIB_DIR!
    xcopy /e /q /y "!TCL_LIB_DIR!" "%DIST%\lib\tcl8.6\" >nul || (echo ERROR: copying the Tcl library into %DIST%\lib\tcl8.6 failed & exit /b 1)
) else (
    echo   WARNING: init.tcl not found in Conan cache; OpenSees.exe will warn at startup
)

REM Ladruno WP-178: the engine binaries in dist\ must BE the ones just built.
REM :copy_or_die catches a failed copy; this byte-compare catches every other
REM way dist\ can disagree with the build (it costs ~1 s). Only artifacts this
REM build produced are checked, so a named-target build verifies what it made.
echo   verifying dist\ engine binaries against the build
for %%P in ("OpenSees.exe:bin\OpenSees.exe" "OpenSeesSP.exe:bin\OpenSeesSP.exe" "OpenSeesMP.exe:bin\OpenSeesMP.exe" "OpenSeesPy.dll:bin\opensees.pyd" "openseesmp.dll:openseesmp\openseesmp.pyd") do (
    for /f "tokens=1,2 delims=:" %%A in (%%P) do (
        if exist "%BUILD_DIR%\%%A" (
            fc /b "%BUILD_DIR%\%%A" "%DIST%\%%B" >nul 2>&1 || (
                echo ERROR: %DIST%\%%B is NOT the %%A just built ^(stale or partial copy^).
                echo        dist\ is now a MIXED install. Close whatever has it loaded and rerun.
                exit /b 1
            )
        )
    )
)

echo.
echo === Done. Built artifacts ===
dir /b "%DIST%\bin"
echo.
if exist "%DIST%\openseesmp\openseesmp.pyd" (
    echo.
    echo === openseesmp package ===
    dir /b "%DIST%\openseesmp"
)
echo.
echo To use:
echo   set PATH=%DIST%\bin;%%PATH%%        (for OpenSees/SP/MP exe variants)
echo   In Python:  sys.path.insert(0, r"%DIST%\bin"); import opensees
echo   MPI Python:  set PATH=%DIST%\openseesmp;%%PATH%%
echo                %DIST%\openseesmp\mpiexec -n 4 python driver.py   (import openseesmp)
echo.

REM ----- Step 6 (optional): wrap dist\ into the Inno Setup installer --------
REM Only reached on a FULL build (guarded at argument-parsing time).
if defined WANT_INSTALLER (
    echo === Step 6: Building the Inno Setup installer ===
    powershell -ExecutionPolicy Bypass -File "%SCRIPT_DIR%\build_inno_installer.ps1"
    if errorlevel 1 (
        echo ERROR: installer build failed.
        exit /b 1
    )
)
endlocal
exit /b 0

REM ----- :copy_or_die <src> <dst> (Ladruno WP-178) --------------------------
REM Copy one file and FAIL THE BUILD if the copy fails. Outside any
REM parenthesized block, `if errorlevel 1` is reliable here; callers chain
REM `call :copy_or_die ... || exit /b 1`, the idiom Step 4 already trusts.
REM The usual cause is a lock: a Python/pytest process that imported the old
REM opensees.pyd, VS Code holding the MKL DLLs (BUILD_GOTCHAS installer
REM DLL-lock), or a running OpenSees*.exe.
REM NO parenthesized block below, on purpose: the sources include
REM "C:\Program Files (x86)\..." (MKL, libiomp5md), and a %~1 expanded inside
REM `if errorlevel 1 ( ... )` would close the block at "(x86)" (BUILD_GOTCHAS
REM section 10b). Straight-line code has nothing to close.
:copy_or_die
copy /y "%~1" "%~2" >nul && exit /b 0
echo.
echo ERROR: could not copy
echo          "%~1"
echo        to
echo          "%~2"
echo        The destination is probably open in another process: a Python
echo        session that imported it, VS Code, or a running OpenSees*.exe.
echo        dist\ was NOT refreshed. Close it and rerun build.bat.
exit /b 1
