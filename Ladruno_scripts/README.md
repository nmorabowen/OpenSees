# `Ladruno_scripts/` — the fork's only build system

There used to be two ways to compile this fork. There is now one. The upstream
recipes (`makeWIN.bat`, `makeMac.sh`, `OpenSeesAWS-Ubuntu22.04.sh`,
`conanfile2.py`) and the legacy zip packager (`make_installer.ps1`) were deleted
— they had drifted out of date and, because `makeWIN.bat` sat in the repo root,
they were what agents found first.

## The build chain

From a fresh `cmd.exe` at the fork root:

```cmd
call Ladruno_scripts\setup_env.bat        :: vcvars64 + 3x oneAPI vars.bat
Ladruno_scripts\build.bat                 :: Conan -> CMake -> Ninja -> dist\
Ladruno_scripts\build.bat installer       :: ...then wrap dist\ into a setup.exe
```

| Invocation | Effect |
|---|---|
| `build.bat` | Build all 5 targets, refresh `dist\` |
| `build.bat clean` | Wipe `build/`, `install/`, `dist/` first |
| `build.bat rebuild` | Wipe `build/` only |
| `build.bat OpenSees OpenSeesPy` | Build just those targets *(leaves the rest stale)* |
| `build.bat installer` | Full build, then `build_inno_installer.ps1` |
| `build.bat clean installer` | The full release recipe |

`installer` is **refused** alongside explicit targets: `build.bat` refreshes
`dist\` only for the targets it built, so packaging a partial build produces a
plausible-looking but mixed `setup.exe`.

### Outputs

| Path | Contents |
|---|---|
| `dist\bin\` | `OpenSees.exe`, `OpenSeesSP.exe`, `OpenSeesMP.exe`, `opensees.pyd`, Tcl + MKL runtime |
| `dist\openseesmp\` | `openseesmp.pyd` + its own Intel MPI runtime (deliberately separate from `bin\`) |
| `Ladruno_files\Ladruno_OpenSees_<version>_setup.exe` | The wizard installer |

### The build tree is `build\build\Release`

Conan's `cmake_layout` nests it. `build\Release` is **not** the build tree on
Windows. A hand-rolled `cmake --build build/Release …` configures a second,
independent cache — it will appear to succeed while you go on to test a stale
binary. Go through `build.bat`.

The one legitimate exception is Linux: `Ladruno_internal/02_esmeralda_linux_build_guide.md`
configures `-B build/Release` directly on the Esmeralda cluster. Different
machine, different layout — not a contradiction, and not a Windows recipe.

## Script inventory

### Build & package
| Script | Purpose |
|---|---|
| `install_prereqs.ps1` | One-time per machine: VS 2022, oneAPI, CMake, Ninja, Python 3.12, Conan, Inno Setup |
| `setup_env.bat` | Loads the toolchain into the current shell; refuses with the exact missing tool |
| `build.bat` | The build driver (Conan → CMake → Ninja → `dist\`) |
| `opensees-msvc-static.profile` | Conan profile used by `build.bat` |
| `build_inno_installer.ps1` | Wraps `dist\` into `Ladruno_files\*_setup.exe` via `iscc.exe` |
| `installer.iss` | Inno Setup script (venv-picker wizard) driving the above |
| `publish_installer.ps1` | Attach `Ladruno_files\*_setup.exe` to an existing `ladruno-v*` release (refuses unless `dist\` is a full 5-target build) |
| `make_linux_build_info.sh` | Writes `BUILD_INFO.txt` (sha, Python ABI, `ladrunoBuild`) for the Linux artifact/release (CI) |

### Banner
| Script | Purpose |
|---|---|
| `banner_features.txt` | **Source of truth** for the splash feature list — edit this, not the C strings |
| `banner_ASCII.txt` | The LADRUNO ASCII art |
| `patch_banner.py` | Regenerates the `FEATURES-START/END` + `BANNER-START/END` blocks in `tclMain.cpp` and `PythonModule.cpp` |

### Gates & tests
| Script | Purpose |
|---|---|
| `run_zone_a.ps1` | The Zone-A no-regression suite (the CI gate) |
| `mutation_build.bat` / `mutation_gate.py` | Mutation-testing gate for the warrant package (ADR-87) |
| `stamp_headers.py` | Header provenance stamps |
| `bezier_tests/`, `rigidbody_tests/`, `ladruno_recorder_tests/`, `robust_solve_tests/`, `zfp_benchmark/` | Per-feature test batteries |
| `verify_*.tcl` | Tcl parity checks (classic / modal / FEAST / ARPACK-MP-MUMPS) |
| `mpm_crash_tests/kill_stress.py` | Kill stress of the MPM particle writer (WP-232c): runs the real `dist\bin\opensees.pyd`, kills it N times at fixed and random waits, and checks that each `.ladruno` reads by the reader rule and crash rule (232a §2.5) |
| `mpm_crash_tests/reset_stress.py` | Kill stress across `mpm reset` (WP-232c): kills the real binary while it alternates `mpm analyze` and `mpm reset`, classifies each file by the reader rule (plain, SWMR-read, or refused) and recovers refused files on a copy with `recover_particle_file` (232a §2.5 step 3) |
| `mpm_crash_tests/hdf5_crash_replay.py` | Byte-level crash replay model of the MPM writer's HDF5 call pattern in h5py (no binary): rebuilds the file at every kill point and checks every committed output; shows the pre-SWMR index-split tear and that SWMR removes it |
| `ladruno_recorder_tests/recorder_crash_replay.py` | The same byte-level crash replay for `recorder ladruno` (h5py mirror, no binary): the WP-233 SWMR writer with its layout steps (stages, KIND rewrite, modes snapshots, envelopes), or the pre-WP-233 writer (`--writer wp164`); every kill point read by schema §7b.2 and checked exactly |
| `ladruno_recorder_tests/recorder_kill_stress.py` | Real-time kill stress of that h5py mirror (sec2 driver, wall-clock `-flush`): TerminateProcess at random waits, then the replay's checker |
| `ladruno_recorder_tests/recorder_swmr_layout_bench.py` | WP-233 (#1082): file size, write time and one-id history read time of the candidate streaming `DATA` layouts under SWMR (WP-164 deflate, unfiltered at several chunk targets, one step per chunk, unfiltered partial edge chunks), real file, recorder call pattern |
| `ladruno_recorder_tests/recorder_binary_kill_stress.py` | WP-233 (#1082): kill stress of `recorder ladruno` on the REAL binary (`dist/bin/opensees.pyd`), per lifecycle window (`--mode steady/stages/kind/modes/envelope`); each killed file is read by schema §7b.2 and compared bit-exactly with a reference run of the same deck |

### Environment wiring
| Script | Purpose |
|---|---|
| `wire_pyenv.ps1`, `wire_venv_pth.py` | Point a venv at a built/installed `opensees.pyd` |

`wire_venv_pth.py` makes `import opensees` / `import openseesmp` work and does
**not** alias `openseespy` by default (so tests of projects that import
`openseespy` cannot silently run against the installed fork). To restore the
alias, wire with `wire_venv_pth.py --alias-openseespy <bin-dir> [<mp-dir>]`, or
set `LADRUNO_OPENSEESPY_ALIAS=1` at run time. The alias is always skipped under MPI.

Everything else (`ladruno_solve.py`, `robust_drive.py`, `analyze_augmented.py`,
`*_study.py`, `*_figures.py`, `make_profiler_dump.py`, …) is analysis tooling,
not part of the build.

## Editing the `.bat` files

They are **CRLF**. `cmd.exe` parses batch files by byte offset, so a file
silently converted to LF fails with garbage like `'M' is not recognized as an
internal or external command` (that is `REM` losing its first two bytes). Git
Bash's `cat -A` and `sed` hide the CRs, so they will not warn you. After editing
a `.bat` with any Unix-side tool, check:

```bash
file Ladruno_scripts/build.bat   # must say "with CRLF line terminators"
```

## Linux: `build.sh`

`build.sh` runs Conan, CMake and Ninja inside the container described by `linux/Containerfile` and fills `dist/`; `test`
runs Zone-A on it, `test-mpi` the tests that launch ranks, and `install` puts it in a venv. Usage is in the script's header and in
[`BUILDING.md`](../BUILDING.md#linux). The image pins GCC, Conan, numpy and the other test packages to the versions of a
green Zone-A run, so when a test fails here and not in CI, look for what differs before blaming the engine. Three
differences found while writing it, each of which looked like an engine failure:

- **LAPACK.** With MKL in the image, `find_package(LAPACK)` picks it even for the MKL-free build. `build.sh` disables the
  search, so the bundled `OTHER/LAPACK` is linked as in CI, and checks each binary's MKL dependencies.
- **numpy.** 2.5 on an AVX-512 CPU moves six oracle tests that hold numpy to 1e-15.
- **Waiting threads.** 8-thread tests beside a busy suite spin instead of sleeping and pass the 900 s limit, so `test`
  sets `OMP_WAIT_POLICY=passive`.

## Release recipe (WP-166)

1. Every Zone-A run on `ladruno` uploads artifact `opensees-linux-<sha>`
   (`opensees.so` + `BUILD_INFO.txt`, 90-day retention).
2. The maintainer tags `ladruno-v<version>` and pushes the tag; `ladruno_release.yml`
   builds Linux and creates the release with `ladruno-opensees-linux-<tag>.tar.gz`.
3. On the Windows build machine: `Ladruno_scriptsuild.bat clean installer`, then
   `powershell -ExecutionPolicy Bypass -File Ladruno_scripts\publish_installer.ps1 -Tag ladruno-v<version>`.

Agents never create the tag or the release.

## See also

- [`BUILDING.md`](../BUILDING.md) — the end-user procedure (what and how)
- [`Ladruno_internal/BUILD_GOTCHAS.md`](../Ladruno_internal/BUILD_GOTCHAS.md) — env/runtime workarounds
- [`Ladruno_internal/01_compilation_journal.md`](../Ladruno_internal/01_compilation_journal.md) — why the toolchain looks like this
