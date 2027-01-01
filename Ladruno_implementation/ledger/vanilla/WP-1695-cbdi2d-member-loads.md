---
wp: WP-1695
title: "Member loads reach the sections of forceBeamColumnCBDI and forceBeamColumnCSBDI in 2-D"
date: 2027-01-01
files: ["`SRC/element/forceBeamColumn/ForceBeamColumnCBDI2d.cpp`", "`SRC/element/forceBeamColumn/ForceBeamColumnCBDI2d.h`"]
table: "main"
---
| `SRC/element/forceBeamColumn/ForceBeamColumnCBDI2d.cpp` | `// Ladruno #1695` `update()` adds the section forces of the member loads to both residuals and to `stilde`. Their shear has the sign of the element, `V = -dM/dx`, also in the sensitivity and in `getInitialDeformations`. Partial and trapezoidal loads are applied; they were dropped. `computedwdh` has the load's derivative, so the DDM is right with an axial force. `ladrunoLoadSensitivity` covers the loads, except for CSBDI with a shear section (see the quirk). `restore` keeps the saved section forces: the pattern applies its loads after the first `update()`. | [#1706](https://github.com/nmorabowen/OpenSees/pull/1706) |
| `SRC/element/forceBeamColumn/ForceBeamColumnCBDI2d.h` | `// Ladruno #1695` declares `ladrunoLoadSensitivity` and the flag for `restore`. | [#1706](https://github.com/nmorabowen/OpenSees/pull/1706) |
