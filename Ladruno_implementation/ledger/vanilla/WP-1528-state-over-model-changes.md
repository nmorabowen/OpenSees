---
wp: WP-1528
title: "WP-1528: Engine state across model changes, reset, and restore -- vanilla rows"
pr: "#1589"
date: 2026-12-27
table: "main"
files: ["`SRC/domain/domain/Domain.h`", "`SRC/domain/domain/Domain.cpp`", "`SRC/element/Element.h`", "`SRC/domain/node/Node.h`", "`SRC/domain/constraints/Pressure_Constraint.h`", "`SRC/interpreter/OpenSeesCommands.cpp`", "`SRC/interpreter/OpenSeesMiscCommands.cpp`", "`SRC/tcl/commands.cpp`"]
---
| `SRC/domain/domain/Domain.h` | Declare `ladrunoAfterRevertToStart(int)`, `dbGeoTag` (database list key separated from `currentGeoTag`), and monotonic `ladrunoNextSerial` (never reset by `clearAll`). Marked `// Ladruno (WP-1528 ...)`. | WP-1528 [#1589](https://github.com/nmorabowen/OpenSees/pull/1589) |
| `SRC/domain/domain/Domain.cpp` | Implement `ladrunoAfterRevertToStart` (R2); separate `dbGeoTag` from `currentGeoTag` in `clearAll`, `setDomainChangeStamp`, `hasDomainChanged`, `sendSelf`, and `recvSelf` (database channels only; `currentGeoTag = max(old, restored) + 1`, preserve `lastChannel` across `clearAll`, R3); assign `ladrunoNextSerial++` in `addElement`, `addNode`, and `addPressure_Constraint` (R4). Marked `// Ladruno (WP-1528 ...)`. | WP-1528 [#1589](https://github.com/nmorabowen/OpenSees/pull/1589) |
| `SRC/element/Element.h` | Add `ladrunoSerial` member (default `0ULL`) and inline `getLadrunoSerial()` / `setLadrunoSerial(unsigned long long)` accessors. Marked `// Ladruno (WP-1528 R4)`. | WP-1528 [#1589](https://github.com/nmorabowen/OpenSees/pull/1589) |
| `SRC/domain/node/Node.h` | Add `ladrunoSerial` member (default `0ULL`) and inline `getLadrunoSerial()` / `setLadrunoSerial(unsigned long long)` accessors. Marked `// Ladruno (WP-1528 R4)`. | WP-1528 [#1589](https://github.com/nmorabowen/OpenSees/pull/1589) |
| `SRC/domain/constraints/Pressure_Constraint.h` | Add `ladrunoSerial` member (default `0ULL`) and inline `getLadrunoSerial()` / `setLadrunoSerial(unsigned long long)` accessors. Marked `// Ladruno (WP-1528 R4)`. | WP-1528 [#1589](https://github.com/nmorabowen/OpenSees/pull/1589) |
| `SRC/interpreter/OpenSeesCommands.cpp` | Add `OPS_LadrunoGetTransientIntegratorClassTag()` helper and call `theDomain->ladrunoAfterRevertToStart(...)` in `OPS_resetModel()` after `theTransientIntegrator->revertToStart()`. Marked `// Ladruno (WP-1528 R2)`. | WP-1528 [#1589](https://github.com/nmorabowen/OpenSees/pull/1589) |
| `SRC/interpreter/OpenSeesMiscCommands.cpp` | Call `theDomain->ladrunoAfterRevertToStart(OPS_LadrunoGetTransientIntegratorClassTag())` in `OPS_InitialStateAnalysis()` `"off"` branch. Marked `// Ladruno (WP-1528 R2)`. | WP-1528 [#1589](https://github.com/nmorabowen/OpenSees/pull/1589) |
| `SRC/tcl/commands.cpp` | Call `theDomain.ladrunoAfterRevertToStart(...)` in `resetModel()` (after `theTransientIntegrator->revertToStart()`) and `InitialStateAnalysis()` `"off"` branch. Marked `// Ladruno (WP-1528 R2)`. | WP-1528 [#1589](https://github.com/nmorabowen/OpenSees/pull/1589) |
