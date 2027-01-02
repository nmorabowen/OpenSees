---
wp: WP-1754
title: "ForceBeamColumn2dThermal/3dThermal accept a state only if each section carries the element forces"
date: 2027-01-01
files: ["`SRC/element/forceBeamColumn/ForceBeamColumn2dThermal.cpp`", "`SRC/element/forceBeamColumn/ForceBeamColumn2dThermal.h`", "`SRC/element/forceBeamColumn/ForceBeamColumn3dThermal.cpp`", "`SRC/element/forceBeamColumn/ForceBeamColumn3dThermal.h`", "`SRC/material/uniaxial/Steel01Thermal.cpp`"]
table: "main"
---
| `SRC/element/forceBeamColumn/ForceBeamColumn2dThermal.cpp` | `// Ladruno #1754` The repair of `ForceBeamColumn2d.cpp` (#1697): energy of the section unbalance, fit, `ladrunoSectionFlexibility`, subdivision of the loads, early return. The second pass starts from the sections at the new temperature. | #1754 |
| `SRC/element/forceBeamColumn/ForceBeamColumn3dThermal.cpp` | `// Ladruno #1754` As in `ForceBeamColumn2dThermal.cpp`. The thermal guess of the first pass is taken out, with `Vsth0` and `counterTemperature`: it threw away what the iteration had found, and saved nothing. | #1754 |
| `SRC/element/forceBeamColumn/ForceBeamColumn2dThermal.h` | `// Ladruno #1754` Two members of the element, `ladrunoSolveAgain` and `ladrunoHeated`. | #1754 |
| `SRC/element/forceBeamColumn/ForceBeamColumn3dThermal.h` | `// Ladruno #1754` As in `ForceBeamColumn2dThermal.h`. `Vsth0` and `counterTemperature` are gone with the guess. | #1754 |
| `SRC/material/uniaxial/Steel01Thermal.cpp` | `// Ladruno #1754` `setTrialStrain` with a temperature computes the stress for every strain change, also below `DBL_EPSILON`. | #1754 |
