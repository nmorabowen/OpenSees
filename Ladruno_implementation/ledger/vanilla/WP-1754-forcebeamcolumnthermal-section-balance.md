---
wp: WP-1754
title: "ForceBeamColumn2dThermal/3dThermal accept a state only if each section carries the element forces"
date: 2027-01-01
files: ["`SRC/element/forceBeamColumn/ForceBeamColumn2dThermal.cpp`", "`SRC/element/forceBeamColumn/ForceBeamColumn2dThermal.h`", "`SRC/element/forceBeamColumn/ForceBeamColumn3dThermal.cpp`", "`SRC/element/forceBeamColumn/ForceBeamColumn3dThermal.h`", "`SRC/material/uniaxial/Steel01Thermal.cpp`", "`SRC/material/uniaxial/Steel01Thermal.h`", "`SRC/material/section/FiberSection2dThermal.cpp`", "`SRC/material/section/FiberSection3dThermal.cpp`", "`SRC/material/section/FiberSectionGJThermal.cpp`"]
table: "main"
---
| `SRC/element/forceBeamColumn/ForceBeamColumn2dThermal.cpp` | `// Ladruno #1754` The repair of `ForceBeamColumn2d.cpp` (#1697): energy of the section unbalance, fit, `ladrunoSectionFlexibility`, subdivision of the loads, early return. The second pass starts from the sections at the new temperature. | #1754 |
| `SRC/element/forceBeamColumn/ForceBeamColumn3dThermal.cpp` | `// Ladruno #1754` As in `ForceBeamColumn2dThermal.cpp`. The thermal guess of the first pass is taken out, with `Vsth0` and `counterTemperature`: it threw away what the iteration had found, and saved nothing. `getResistingForce` adds the force of a new temperature (`ladrunoFreeDeformation`), so that the first residual of a heated step is not zero. | #1754 |
| `SRC/element/forceBeamColumn/ForceBeamColumn2dThermal.h` | `// Ladruno #1754` Two members of the element, `ladrunoSolveAgain` and `ladrunoHeated`. | #1754 |
| `SRC/element/forceBeamColumn/ForceBeamColumn3dThermal.h` | `// Ladruno #1754` As in `ForceBeamColumn2dThermal.h`. `Vsth0` and `counterTemperature` are gone with the guess. `ladrunoFreeV`: the free deformation that the basic forces stand for. | #1754 |
| `SRC/material/uniaxial/Steel01Thermal.cpp` | `// Ladruno #1754` `setTrialStrain` with a temperature computes the stress again, at the committed strain, if the strain has not changed but the temperature has. `revertToStart` takes the cold modulus and strength back. | #1754 |
| `SRC/material/uniaxial/Steel01Thermal.h` | `// Ladruno #1754` Member `Ctemp`, the temperature of the committed stress; one more number in `sendSelf` and `recvSelf`. | #1754 |
| `SRC/material/section/FiberSection2dThermal.cpp` | `// Ladruno #1754` `revertToStart` also clears the temperatures, thermal strains and thermal force: after `reset` the next fire started from the last one. | #1754 |
| `SRC/material/section/FiberSection3dThermal.cpp` | `// Ladruno #1754` `revertToStart` also clears the fibre temperatures and the thermal force: after `reset` the next fire started from the last one. | #1754 |
| `SRC/material/section/FiberSectionGJThermal.cpp` | `// Ladruno #1754` `revertToStart` also clears the temperatures, thermal strains and thermal force: after `reset` the next fire started from the last one. | #1754 |
