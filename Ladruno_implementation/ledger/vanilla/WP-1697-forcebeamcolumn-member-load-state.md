---
wp: WP-1697
title: "ForceBeamColumn2d/3d accept a state only if each section carries the element forces"
date: 2027-01-01
files: ["`SRC/element/forceBeamColumn/ForceBeamColumn2d.cpp`", "`SRC/element/forceBeamColumn/ForceBeamColumn2d.h`", "`SRC/element/forceBeamColumn/ForceBeamColumn3d.cpp`", "`SRC/element/forceBeamColumn/ForceBeamColumn3d.h`"]
table: "main"
---
| `SRC/element/forceBeamColumn/ForceBeamColumn2d.cpp` | `// Ladruno #1697` `update` accepts a state if `dW` is below `tol` and the energy of the section unbalance is below `tol` or below 1e-8 of the energy of the section forces. The deformation the sections lack is below 1e-3 of that of the element (`sqrt(tol)` if `tol` is above 1e-6). The section flexibility comes from `ladrunoSectionFlexibility` (`LadrunoSectionFlexibility.h`), which is soft where the section stiffness is singular. A subdivision cuts the change of the element loads with the displacement, and at most 100 parts are done. The sections move in the first update after a revert. The early return is skipped when the last state had element loads. | [#1724](https://github.com/nmorabowen/OpenSees/pull/1724) |
| `SRC/element/forceBeamColumn/ForceBeamColumn3d.cpp` | `// Ladruno #1697` As in `ForceBeamColumn2d.cpp`. | [#1724](https://github.com/nmorabowen/OpenSees/pull/1724) |
| `SRC/element/forceBeamColumn/ForceBeamColumn2d.h` | `// Ladruno #1697` One member of the element, `ladrunoSolveAgain`. | [#1724](https://github.com/nmorabowen/OpenSees/pull/1724) |
| `SRC/element/forceBeamColumn/ForceBeamColumn3d.h` | `// Ladruno #1697` As in `ForceBeamColumn2d.h`. | [#1724](https://github.com/nmorabowen/OpenSees/pull/1724) |
