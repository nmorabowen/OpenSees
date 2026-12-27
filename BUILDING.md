# Building Ladruno OpenSees

End-user procedure for compiling this fork from source on Windows; for Linux, see [Linux](#linux). All commands are run from the fork's root directory (the directory containing this `BUILDING.md`).

For the *why* behind toolchain choices, patches, and gotchas, see [Ladruno_internal/01_compilation_journal.md](Ladruno_internal/01_compilation_journal.md). This file only documents the *what* and *how*.

## TL;DR

```cmd
:: from a fresh cmd.exe in the fork root
call Ladruno_scripts\setup_env.bat
Ladruno_scripts\build.bat clean
```

Add `installer` to also produce the shareable `setup.exe`:

```cmd
Ladruno_scripts\build.bat clean installer
```

`Ladruno_scripts/` is the fork's **only** build system — see
[Ladruno_scripts/README.md](Ladruno_scripts/README.md). The build tree is
`build\build\Release` (Conan `cmake_layout`), not `build\Release`; driving
CMake by hand at the wrong path configures a second cache and leaves you
testing a stale binary.

About 10–15 min later, four binaries land in `dist\bin\`:

| Binary | What it is |
|---|---|
| `OpenSees.exe` | Sequential Tcl interpreter |
| `OpenSeesSP.exe` | Partitioned-domain MPI Tcl interpreter |
| `OpenSeesMP.exe` | Multi-interpreter MPI |
| `opensees.pyd` | Python module (OpenSeesPy, Python 3.12 ABI) |

## Prerequisites (one-time per machine)

| Tool | How to install | Used for |
|---|---|---|
| Visual Studio 2022 Community | [Microsoft installer](https://visualstudio.microsoft.com/), select the C++ workload + Windows SDK | `cl.exe`, `link.exe` |
| Intel oneAPI Base + HPC | [Intel installer](https://www.intel.com/content/www/us/en/developer/tools/oneapi/base-toolkit.html) | `ifx.exe` (Fortran), MKL, Intel MPI |
| CMake 3.23+ | `winget install Kitware.CMake` | Build generator |
| Ninja | `winget install Ninja-build.Ninja` | Fast build executor |
| Python 3.12 | `winget install Python.Python.3.12` (or via the py launcher) | OpenSeesPy ABI target |
| Conan 2.x | `py -3.12 -m pip install --user conan` | Fetches HDF5, Tcl, Zlib, Eigen3 |
| Inno Setup 6 (optional) | `winget install JRSoftware.InnoSetup` | Building the wizard `setup.exe` |
| MUMPS 5.5.1 source | Download `MUMPS_5.5.1.tar.gz` from [mumps-solver.org](https://mumps-solver.org/) and place at `mumps-archive/mumps_src.tar.gz` | Sparse direct solver for SP/MP |

If any tool is missing, `setup_env.bat` prints exactly which one and refuses to continue.

## The build chain

```
setup_env.bat   →   build.bat [mode]
   │                    │
   │                    ├── builds MUMPS 5.5.1 (first run only)
   │                    ├── conan install (fetches HDF5/Tcl/Zlib/Eigen)
   │                    ├── cmake configure
   │                    ├── ninja build (≈1860 compile units)
   │                    ├── cmake --install
   │                    └── copy curated binaries to dist/bin
   │
   └── activates: VS 2022 Developer env, Intel oneAPI (compiler + MKL + MPI),
       Conan on PATH, NoDefaultCurrentDirectoryInExePath cleared
```

`setup_env.bat` is idempotent — re-running it in the same shell is safe but unnecessary. `build.bat` *requires* it to have run first; if the toolchain isn't activated, the build dies immediately with a clear error.

## Build modes

`Ladruno_scripts\build.bat <mode>` accepts:

| Mode | What it does | When to use |
|---|---|---|
| *(no arg)* | Incremental — Ninja rebuilds only changed targets | Default for daily edits |
| `clean` | Wipes `build/`, `install/`, `dist/`, then full rebuild | After toolchain change, Python ABI bump, or when something inexplicably breaks |
| `rebuild` | Wipes `build/` only (keeps Conan/MUMPS caches), full rebuild | Faster reset than `clean`; reuses MUMPS and Conan downloads |
| `<target>` | Builds just one target. Valid: `OpenSees`, `OpenSeesSP`, `OpenSeesMP`, `OpenSeesPy` | Quick iteration on a single front end |

### OpenMP is compiled in on every build path (WP-107 / ADR-75b L3-1; default ON since WP-109)

`option(LADRUNO_OPENMP … ON)` in `CMakeLists.txt`, so `build.bat`, a bare `cmake`, and
CI's Zone-A Ubuntu job all compile in the threaded `Domain::update()` element loop, and
`tests/test_wp107_threaded_update.py` runs everywhere (18 cases; it still probes the
binary and skips with a reason on a deliberate `-DLADRUNO_OPENMP=OFF` build).
`build.bat` keeps passing `-DLADRUNO_OPENMP=ON` explicitly (`=OFF` under
`set LADRUNO_NO_OPENMP=1`) — that is about a stale Conan cache never deciding it, not
about the default.

**If you read that the fork "cannot be built with OpenMP on gcc", that is stale.** PR #843
(2026-09-16) hit a deterministic Zone-A segfault with the default ON
([run 35164371356](https://github.com/nmorabowen/OpenSees/actions/runs/35164371356))
and shipped OFF. WP-109 (2026-09-17, [#846](https://github.com/nmorabowen/OpenSees/pull/846)) ran the suite under gdb on the
runner: the crash was `FindOpenMP` returning `libstdc++.a` — because this file's
`-static-libstdc++` EXE linker flag leaks into its executable probe — and that static
archive being linked into the **shared** Python module next to `libstdc++.so.6`. Two
C++ runtimes, one process, wrong locale facet, segfault at the first `opserr << int`.
Fixed in CMake (probe with the flag cleared; link only the OpenMP runtime), pinned by
`tests/test_wp109_module_single_libstdcxx.py`. Record: ADR-75b §14.5, BUILD_GOTCHAS §16.

**Compiled in is not threaded.** The runtime default is still **1 thread**, at which
the loop takes the byte-identical serial path; you opt in per run with
`ladrunoThreads <n>` / `ops.ladrunoThreads(n)` or the `LADRUNO_THREADS` env var. The
compile flag is PRIVATE to `OPS_Domain` + `OPS_Utilities` (never `OPS_Element`, whose
dormant PFEM `#pragma omp` lines must stay dead), and every MPI target refuses the
threaded loop outright. To build it out on Windows too: `set LADRUNO_NO_OPENMP=1`
before `build.bat`.

## Output

```
dist/                         ← gitignored; regenerable
└── bin/
    ├── OpenSees.exe
    ├── OpenSeesSP.exe
    ├── OpenSeesMP.exe
    ├── opensees.pyd
    └── *.dll                 ← Intel MKL/iomp runtimes (co-located so opensees.pyd resolves them)
```

`dist/bin/` is the canonical run location. Binaries elsewhere (`build/`, `install/`) are intermediate.

## Wiring OpenSeesPy into a Python venv

For `import opensees` to work, the venv needs a `.pth` file pointing at `dist/bin/`. Two ways:

### Quick (developer use)

```powershell
powershell -ExecutionPolicy Bypass -File Ladruno_scripts\wire_pyenv.ps1
```

Creates a venv at `<fork-root>\opensees_venv` (Python 3.12), drops the `.pth`, runs a smoke test. Override target:

```powershell
powershell -ExecutionPolicy Bypass -File Ladruno_scripts\wire_pyenv.ps1 -VenvPath D:\envs\my-venv -Force
```

### Distributable (end-user use)

Build a packaged installer that any Windows user can run — see *Packaging for distribution* below.

## Packaging for distribution

One installer format: the Inno Setup wizard, drawing from `dist/` and writing to
`Ladruno_files/`. The simplest route is to let `build.bat` chain it:

```cmd
Ladruno_scripts\build.bat installer         :: full build, then package
Ladruno_scripts\build.bat clean installer   :: the full release recipe
```

Or run the packaging step on its own against an existing `dist/`:

```powershell
powershell -ExecutionPolicy Bypass -File Ladruno_scripts\build_inno_installer.ps1
```

Produces `Ladruno_files\Ladruno_OpenSees_<version>_setup.exe`: a single self-contained Inno Setup wizard with a venv-picker page, optional PATH entry, and a `.pth`-writing helper. Default install location is `Program Files\Ladruno\OpenSees` (UAC-elevated). Requires Inno Setup 6 installed locally.

> **Package from a full build only.** `build.bat` refreshes `dist/` only for the
> targets it built, so packaging after `build.bat OpenSees` ships a stale
> `opensees.pyd` — and a 4-of-5 build drops `dist/openseesmp` entirely — inside a
> `setup.exe` that looks perfectly normal. `build.bat installer` refuses explicit
> targets for exactly this reason.

The older zip + `install.ps1` packager (`make_installer.ps1`) was **removed**: it
had produced no shipped artifact since the Inno wizard landed, and having two
peer-looking packagers next to each other was a standing source of confusion.

## Linux

`Ladruno_scripts/build.sh` is the Linux counterpart of `build.bat`. It needs Podman (rootless is fine) and git, nothing
else: the compiler, Conan, MKL, Intel MPI and MUMPS come from a container image that matches the Linux CI (Ubuntu 24.04, GCC 13), so the
host's own compiler does not matter. The first run also builds that image.

```bash
Ladruno_scripts/build.sh             # the same 5 targets as on Windows -> dist/
Ladruno_scripts/build.sh test        # the Zone-A suite on that build
Ladruno_scripts/build.sh test-mpi    # the tests that launch MPI ranks
Ladruno_scripts/build.sh install     # use it in $OPENSEES_VENV, and put OpenSees, OpenSeesSP, OpenSeesMP on PATH
```

`LADRUNO_FLAVOR` picks the solvers of `OpenSees` and `opensees.so`; each flavor has its own tree under `build/`:

| Flavor | FEAST | `system Pardiso` | Use |
|---|---|---|---|
| `mkl` (default) | yes | one thread | what the `-mkl` Linux release ships |
| `threaded` | no | `OMP_NUM_THREADS` threads | one big model at a time |
| `free` | no | no | what Zone-A builds and tests |

Measured on an 8-core laptop (2026-12-25, `free` and `mkl`): 6.5 min with an empty compiler cache, 13 s in a new worktree,
40 s after a new commit; Zone-A 10 min. The cache is `~/.cache/ladruno-build`, shared by all worktrees.

- The module takes Python's symbols from the interpreter and does not link `libpython`, so it loads in uv and conda
  environments. It is built for Python 3.12.
- `test` runs in a throwaway copy of the worktree and splits the files over processes. CI runs them in one process, so only
  CI sees state that leaks from one file to another; `test -n 0 -m zone_a` does the same here.
- `OpenSeesSP`, `OpenSeesMP` and `openseesmp` use the Windows set: Intel MPI, MUMPS 5.5.1 (double and single) and MKL's
  ScaLAPACK. The MPI runtime is bundled in `dist/`, so the machine needs none. Start ranks with that launcher, which is set
  for one machine; another MPI's `mpirun` does not work:

  ```bash
  ladruno-mpiexec -n 4 OpenSeesMP model.tcl
  ladruno-mpiexec -n 4 python model.py        # import openseesmp
  ```
- This build is for workstations. For the cluster, see
  [the esmeralda guide](Ladruno_internal/02_esmeralda_linux_build_guide.md).

## Troubleshooting

| Symptom | Likely cause | Fix |
|---|---|---|
| `setup_env.bat` says `[MISSING] cl.exe` | VS 2022 not installed or not on the standard path | Reinstall VS, or pass `-VsPath <path>` if your install is non-standard |
| `setup_env.bat` says `[MISSING] ifx.exe` | Intel oneAPI HPC kit not installed | Install Intel oneAPI HPC toolkit (the Base toolkit alone is not enough — Fortran lives in HPC) |
| `setup_env.bat` says `[MISSING] conan.exe` | Conan not installed under Python 3.12 | `py -3.12 -m pip install --user conan` |
| Build fails with `MUMPS_5.5.1.tar.gz: No such file` | Source archive not placed at expected path | Download from [mumps-solver.org](https://mumps-solver.org/) and put at `mumps-archive\mumps_src.tar.gz` |
| `import opensees` → `ImportError: DLL load failed` | Venv Python ABI doesn't match the `.pyd` | Use Python 3.12 for any venv that wires this build. Check with `python -c "import sys; print(sys.version)"` |
| `OpenSees` not found after wizard install | Existing shell has stale `PATH` from before the install | Open a fresh `cmd.exe` (or `$env:Path = [Environment]::GetEnvironmentVariable('Path','User')` in the current PowerShell) |
| `OpenSeesSP.exe` / `OpenSeesMP.exe` says `mpiexec not found` | Intel MPI not on PATH at runtime | `setup_env.bat` adds it; or run from any shell where `setvars.bat` has been called |

For deeper diagnostic context (the eight CMakeLists patches, MUMPS LP64-vs-ILP64 decision, oneAPI activation pitfalls), see the [compilation journal](Ladruno_internal/01_compilation_journal.md).
