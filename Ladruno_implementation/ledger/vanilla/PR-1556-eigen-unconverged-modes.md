---
wp: PR-1556
title: "eigen (ARPACK) never returns a mode that did not converge"
date: 2026-12-25
pr: "#1556"
files: ["`SRC/system_of_eqn/eigenSOE/ArpackSolver.cpp`", "`SRC/system_of_eqn/eigenSOE/ArpackSolver.h`", "`SRC/system_of_eqn/eigenSOE/EigenSOE.cpp`", "`SRC/system_of_eqn/eigenSOE/EigenSOE.h`", "`SRC/domain/node/Node.cpp`", "`SRC/domain/domain/DomainModalProperties.cpp`", "`SRC/interpreter/OpenSeesCommands.cpp`", "`SRC/tcl/commands.cpp`"]
table: "main"
---
| `SRC/system_of_eqn/eigenSOE/ArpackSolver.cpp` | `// Ladruno #1555` missing modes are solved again in a larger Lanczos space (4 attempts), then `eigen` fails; ranks decide together; work arrays follow the number of equations. Gated by `tests/test_eigen_unconverged.py` and `tests/test_eigen_unconverged_mp.py`. | [#1556](https://github.com/nmorabowen/OpenSees/pull/1556) |
| `SRC/system_of_eqn/eigenSOE/ArpackSolver.h` | `setWorkSpace` and the sizes it allocated for. | [#1556](https://github.com/nmorabowen/OpenSees/pull/1556) |
| `SRC/system_of_eqn/eigenSOE/EigenSOE.cpp` | `clearDomainModes`: drops eigenvalues, node eigenvectors and modal properties after a failed `eigen`. | [#1556](https://github.com/nmorabowen/OpenSees/pull/1556) |
| `SRC/system_of_eqn/eigenSOE/EigenSOE.h` | declares `clearDomainModes`. | [#1556](https://github.com/nmorabowen/OpenSees/pull/1556) |
| `SRC/domain/node/Node.cpp` | `setNumEigenvectors(0)` is allowed and means that no mode is available. | [#1556](https://github.com/nmorabowen/OpenSees/pull/1556) |
| `SRC/domain/domain/DomainModalProperties.cpp` | `modalProperties` without eigenvalues is an error; it ended the process. | [#1556](https://github.com/nmorabowen/OpenSees/pull/1556) |
| `SRC/interpreter/OpenSeesCommands.cpp` | a failed `eigen` clears the modes of an earlier one. | [#1556](https://github.com/nmorabowen/OpenSees/pull/1556) |
| `SRC/tcl/commands.cpp` | the same in classic Tcl, and a failed `eigen` returns `TCL_ERROR` with every solver. | [#1556](https://github.com/nmorabowen/OpenSees/pull/1556) |
