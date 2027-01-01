---
wp: WP-1698
title: "Section shear, section order, 3-D DDM, save and restore of forceBeamColumnCBDI and CSBDI"
date: 2027-01-01
files: ["`SRC/element/forceBeamColumn/ForceBeamColumnCBDI2d.cpp`", "`SRC/element/forceBeamColumn/ForceBeamColumnCBDI2d.h`", "`SRC/element/forceBeamColumn/ForceBeamColumnCBDI3d.cpp`", "`SRC/element/forceBeamColumn/ForceBeamColumnCBDI3d.h`", "`SRC/element/forceBeamColumn/TclForceBeamColumnCommand.cpp`", "`SRC/actor/objectBroker/FEM_ObjectBrokerAllClasses.cpp`"]
table: "main"
---
| `SRC/element/forceBeamColumn/ForceBeamColumnCBDI2d.cpp` | `// Ladruno #1698` `getHgp` divides in reals. The Jacobian looks up where Mz and Vy are. Sections that differ are refused. `update()` solves again after a load has gone. `computedqdh` no longer divides the shear term of the axial force by L, and `ladrunoLoadSensitivity` covers CSBDI with shear. The database says if the element is CSBDI. `restore` solves if the record has no stiffness, because no step was committed. | [#1722](https://github.com/nmorabowen/OpenSees/pull/1722) |
| `SRC/element/forceBeamColumn/ForceBeamColumnCBDI2d.h` | `// Ladruno #1698` the flags of the database, `ladrunoSolveAgain`, `maxSections()`. | [#1722](https://github.com/nmorabowen/OpenSees/pull/1722) |
| `SRC/element/forceBeamColumn/ForceBeamColumnCBDI3d.cpp` | `// Ladruno #1698` as in 2-D, and: the shear of a member load is `-dM/dx`; `My` and `Vz` use the deflection in z; CBDI has no shear terms in z; the DDM is new (`solveSensitivity` in place of `computedwdh`), with partial loads and `ladrunoLoadSensitivity`; `restore` keeps the saved state of the sections under a load, and where an older build did not save if there was one, but not if the record has no stiffness. | [#1722](https://github.com/nmorabowen/OpenSees/pull/1722) |
| `SRC/element/forceBeamColumn/ForceBeamColumnCBDI3d.h` | `// Ladruno #1698` declares the above. | [#1722](https://github.com/nmorabowen/OpenSees/pull/1722) |
| `SRC/element/forceBeamColumn/TclForceBeamColumnCommand.cpp` | `// Ladruno #1698` passes `-iter` to the two elements and refuses sections that differ. | [#1722](https://github.com/nmorabowen/OpenSees/pull/1722) |
| `SRC/actor/objectBroker/FEM_ObjectBrokerAllClasses.cpp` | `// Ladruno #1698` entries for `ForceBeamColumnCBDI2d` and `ForceBeamColumnCBDI3d`. | [#1722](https://github.com/nmorabowen/OpenSees/pull/1722) |
