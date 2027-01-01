---
wp: WP-1161
title: "WP-1161: MPIDiagonalSOE and MPIDiagonalSolver second setSize() repair"
pr: "#1638"
date: 2026-12-28
table: "main"
files: ["`SRC/system_of_eqn/linearSOE/diagonal/MPIDiagonalSOE.h`", "`SRC/system_of_eqn/linearSOE/diagonal/MPIDiagonalSOE.cpp`", "`SRC/system_of_eqn/linearSOE/diagonal/MPIDiagonalSolver.cpp`"]
---
| `SRC/system_of_eqn/linearSOE/diagonal/MPIDiagonalSOE.h` | Override `setLinks(AnalysisModel&)` to forward to `setAnalysisModel()` so re-issuing `system MPIDiagonal` in a running analysis wires `theModel` before `setSize()`. Marked `// Ladruno (#1161)`. | WP-1161 [#1638](https://github.com/nmorabowen/OpenSees/pull/1638) |
| `SRC/system_of_eqn/linearSOE/diagonal/MPIDiagonalSOE.cpp` | Reset `isAfactored = false` in `setSize()`, free prior setup arrays (`myNeighbors`, `myNeighborsSizes`, `myDOFsArray`, `myDOFsSharedArray`, `maxDOFsSharedArray`, `posLocKey`) and free/clear the three neighbour exchange maps (`myActualNeighborsSharedDOFs`, `myActualNeighborsSharedBs`, `myActualNeighborsBsToSend`) in both `setSize()` and `~MPIDiagonalSOE()`. Marked `// Ladruno (#950, #1161)`. | WP-1161 [#1638](https://github.com/nmorabowen/OpenSees/pull/1638) |
| `SRC/system_of_eqn/linearSOE/diagonal/MPIDiagonalSolver.cpp` | Reset `notSet = true` in `setSize()`; remove `static` from `size` and `numShared` in `solve()`; free `theRequests`, `theStatuses`, and `tmpnumShared` on both return paths of `solve()`. Marked `// Ladruno (#950, #1161)`. | WP-1161 [#1638](https://github.com/nmorabowen/OpenSees/pull/1638) |
