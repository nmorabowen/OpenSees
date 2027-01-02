---
wp: WP-1791
title: "ForceBeamColumn2dThermal and DispBeamColumn2dThermal carry the partial uniform load and the uniform moment"
date: 2027-01-01
files: ["`SRC/element/forceBeamColumn/ForceBeamColumn2dThermal.cpp`", "`SRC/element/dispBeamColumn/DispBeamColumn2dThermal.cpp`"]
table: "main"
---
| `SRC/element/forceBeamColumn/ForceBeamColumn2dThermal.cpp` | `// Ladruno #1791` `Beam2dPartialUniformLoad` and `BeamUniformMoment` in `computeReactions`, `computeSectionForces` and the sensitivity routines, as in `ForceBeamColumn2d.cpp`. | #1791 |
| `SRC/element/dispBeamColumn/DispBeamColumn2dThermal.cpp` | `// Ladruno #1791` The same two loads in `addLoad`, as in `DispBeamColumn2d.cpp`. | #1791 |
