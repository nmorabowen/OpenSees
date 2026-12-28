---
wp: WP-1652
title: "geomTransf PDelta -fullTangent, and the solvers that want a symmetric matrix"
date: 2026-12-28
pr: "#1660"
table: "main"
files: ["`SRC/coordTransformation/PDeltaCrdTransf2d.cpp`", "`SRC/coordTransformation/PDeltaCrdTransf2d.h`", "`SRC/coordTransformation/PDeltaCrdTransf3d.cpp`", "`SRC/coordTransformation/PDeltaCrdTransf3d.h`", "`SRC/coordTransformation/CrdTransf.cpp`", "`SRC/coordTransformation/TclGeomTransfCommand.cpp`", "`SRC/interpreter/OpenSeesCrdTransfCommands.cpp`", "`SRC/interpreter/OpenSeesCommandsPython.cpp`", "`SRC/interpreter/PythonModule.cpp`", "`SRC/tcl/tclMain.cpp`", "`SRC/system_of_eqn/linearSOE/LinearSOE.h`", "`SRC/system_of_eqn/linearSOE/LinearSOE.cpp`", "`SRC/system_of_eqn/linearSOE/mumps/MumpsSOE.h`", "`SRC/system_of_eqn/linearSOE/profileSPD/ProfileSPDLinSOE.cpp`", "`SRC/system_of_eqn/linearSOE/pardiso/PARDISOGenLinSOE.cpp`", "`SRC/system_of_eqn/linearSOE/pardiso/PARDISOGenLinSOE.h`", "`SRC/system_of_eqn/eigenSOE/EigenSOE.cpp`", "`SRC/system_of_eqn/eigenSOE/EigenSOE.h`", "`SRC/system_of_eqn/eigenSOE/ArpackSOE.cpp`"]
---
| `SRC/coordTransformation/PDeltaCrdTransf2d.cpp` | `// Ladruno #1652`: option `-fullTangent`: `getGlobalStiffMatrix` adds `ul14/L` times the row of the axial force to the rows of the shears. The parser reads every argument and warns of one that it skips. The flag goes through `getCopy2d`, `Print` and `sendSelf`/`recvSelf` (half a unit on the tag; the record keeps its length). | [#1660](https://github.com/nmorabowen/OpenSees/pull/1660) |
| `SRC/coordTransformation/PDeltaCrdTransf2d.h` | The flag and the argument of the constructor. | [#1660](https://github.com/nmorabowen/OpenSees/pull/1660) |
| `SRC/coordTransformation/PDeltaCrdTransf3d.cpp` | The same for both planes (`ul17`, `ul28`). | [#1660](https://github.com/nmorabowen/OpenSees/pull/1660) |
| `SRC/coordTransformation/PDeltaCrdTransf3d.h` | The same. | [#1660](https://github.com/nmorabowen/OpenSees/pull/1660) |
| `SRC/coordTransformation/CrdTransf.cpp` | `OPS_clearAllCrdTransf` (`wipe`) takes back the note of `LadrunoUnsymmetricTangent.h`. | [#1660](https://github.com/nmorabowen/OpenSees/pull/1660) |
| `SRC/coordTransformation/TclGeomTransfCommand.cpp` | Classic Tcl takes `-fullTangent` for `PDelta` and `LinearWithPDelta` and refuses it for the others. | [#1660](https://github.com/nmorabowen/OpenSees/pull/1660) |
| `SRC/interpreter/OpenSeesCrdTransfCommands.cpp` | Refuses `-fullTangent` for `Linear` and `Corotational`, whose parsers skip what they do not know. | [#1660](https://github.com/nmorabowen/OpenSees/pull/1660) |
| `SRC/interpreter/OpenSeesCommandsPython.cpp` | The option in the help text of `geomTransf`. | [#1660](https://github.com/nmorabowen/OpenSees/pull/1660) |
| `SRC/interpreter/PythonModule.cpp` | Banner list, generated. | [#1660](https://github.com/nmorabowen/OpenSees/pull/1660) |
| `SRC/tcl/tclMain.cpp` | Banner list, generated. | [#1660](https://github.com/nmorabowen/OpenSees/pull/1660) |
| `SRC/system_of_eqn/linearSOE/LinearSOE.h` | `virtual ladrunoHalfStorage()`: the name of a system that keeps one half of the matrix and has no guard. | [#1660](https://github.com/nmorabowen/OpenSees/pull/1660) |
| `SRC/system_of_eqn/linearSOE/LinearSOE.cpp` | `solve()` warns once when such a system gets a tangent that the option made unsymmetric. | [#1660](https://github.com/nmorabowen/OpenSees/pull/1660) |
| `SRC/system_of_eqn/linearSOE/mumps/MumpsSOE.h` | `ladrunoHalfStorage()` for `-matrixType 1` and `2`. | [#1660](https://github.com/nmorabowen/OpenSees/pull/1660) |
| `SRC/system_of_eqn/linearSOE/profileSPD/ProfileSPDLinSOE.cpp` | The guard checks every assembly once the option has added its term, not 3 of 64. | [#1660](https://github.com/nmorabowen/OpenSees/pull/1660) |
| `SRC/system_of_eqn/linearSOE/pardiso/PARDISOGenLinSOE.cpp` | The same for `-matrixType 1` and `2`. | [#1660](https://github.com/nmorabowen/OpenSees/pull/1660) |
| `SRC/system_of_eqn/linearSOE/pardiso/PARDISOGenLinSOE.h` | The same. | [#1660](https://github.com/nmorabowen/OpenSees/pull/1660) |
| `SRC/system_of_eqn/eigenSOE/EigenSOE.cpp` | `solve()` warns once for the options of `eigen` that take the stiffness for symmetric and do not look at it. | [#1660](https://github.com/nmorabowen/OpenSees/pull/1660) |
| `SRC/system_of_eqn/eigenSOE/EigenSOE.h` | The flag for once. | [#1660](https://github.com/nmorabowen/OpenSees/pull/1660) |
| `SRC/system_of_eqn/eigenSOE/ArpackSOE.cpp` | The warning of WP-221 names `eigen -fullGenLapack` as the way out. | [#1660](https://github.com/nmorabowen/OpenSees/pull/1660) |
