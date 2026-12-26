---
wp: PR-1558
title: "eigen (ARPACK) finds the repeated modes the solver skipped"
date: 2026-12-26
pr: "#1558"
files: ["`SRC/system_of_eqn/eigenSOE/ArpackSolver.cpp`", "`SRC/system_of_eqn/eigenSOE/ArpackSolver.h`", "`SRC/system_of_eqn/eigenSOE/ArpackSOE.cpp`", "`SRC/system_of_eqn/eigenSOE/ArpackSOE.h`", "`SRC/interpreter/OpenSeesCommands.cpp`", "`SRC/interpreter/OpenSeesCommands.h`", "`SRC/interpreter/OpenSeesCommandsPython.cpp`", "`SRC/tcl/commands.cpp`"]
table: "main"
---
| `SRC/system_of_eqn/eigenSOE/ArpackSolver.cpp` | `// Ladruno #1557` after convergence, a short Lanczos search M-orthogonal to the modes found puts in the copies of a repeated mode that ARPACK skipped; bit-identical when none was. Gated by `tests/test_eigen_skipped_modes.py` and `tests/test_eigen_skipped_modes_mp.py`. | [#1558](https://github.com/nmorabowen/OpenSees/pull/1558) |
| `SRC/system_of_eqn/eigenSOE/ArpackSolver.h` | declares the search. | [#1558](https://github.com/nmorabowen/OpenSees/pull/1558) |
| `SRC/system_of_eqn/eigenSOE/ArpackSOE.cpp` | `skipCheck` flag, on by default. | [#1558](https://github.com/nmorabowen/OpenSees/pull/1558) |
| `SRC/system_of_eqn/eigenSOE/ArpackSOE.h` | `setSkipCheck`. | [#1558](https://github.com/nmorabowen/OpenSees/pull/1558) |
| `SRC/interpreter/OpenSeesCommands.cpp` | `eigen -noSkipCheck`: no search, for that call only. | [#1558](https://github.com/nmorabowen/OpenSees/pull/1558) |
| `SRC/interpreter/OpenSeesCommands.h` | `skipCheck` argument of `eigen`. | [#1558](https://github.com/nmorabowen/OpenSees/pull/1558) |
| `SRC/interpreter/OpenSeesCommandsPython.cpp` | help text of `-noSkipCheck`. | [#1558](https://github.com/nmorabowen/OpenSees/pull/1558) |
| `SRC/tcl/commands.cpp` | `eigen -noSkipCheck` in classic Tcl. | [#1558](https://github.com/nmorabowen/OpenSees/pull/1558) |
