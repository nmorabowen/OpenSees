---
wp: WP-1674
title: "DDM sensitivity to the parameters of beam element loads"
date: 2026-12-31
pr: "TBD"
files: ["`SRC/element/Element.h`", "`SRC/element/ElementalLoad.h`", "`SRC/element/ElementalLoad.cpp`", "`SRC/element/CMakeLists.txt`", "`SRC/domain/domain/Domain.cpp`", "`SRC/domain/load/Beam2dUniformLoad.cpp`", "`SRC/domain/load/Beam2dPointLoad.cpp`", "`SRC/domain/load/Beam2dPartialUniformLoad.cpp`", "`SRC/domain/load/Beam3dPartialUniformLoad.cpp`", "`SRC/element/dispBeamColumn/DispBeamColumn2d.h`", "`SRC/element/dispBeamColumn/DispBeamColumn2d.cpp`", "`SRC/element/dispBeamColumn/DispBeamColumn3d.h`", "`SRC/element/dispBeamColumn/DispBeamColumn3d.cpp`", "`SRC/element/elasticBeamColumn/ElasticBeam2d.h`", "`SRC/element/elasticBeamColumn/ElasticBeam2d.cpp`", "`SRC/element/elasticBeamColumn/ElasticBeam3d.h`", "`SRC/element/elasticBeamColumn/ElasticBeam3d.cpp`", "`SRC/element/forceBeamColumn/ForceBeamColumn2d.h`", "`SRC/element/forceBeamColumn/ForceBeamColumn2d.cpp`", "`SRC/element/forceBeamColumn/ForceBeamColumn3d.h`", "`SRC/element/forceBeamColumn/ForceBeamColumn3d.cpp`", "`SRC/element/forceBeamColumn/ForceBeamColumn2dThermal.h`", "`SRC/element/forceBeamColumn/ForceBeamColumn2dThermal.cpp`", "`SRC/element/forceBeamColumn/ForceBeamColumnCBDI2d.cpp`", "`SRC/element/forceBeamColumn/ForceBeamColumnWarping2d.h`", "`SRC/element/forceBeamColumn/ForceBeamColumnWarping2d.cpp`", "`SRC/element/forceBeamColumn/ForceBeamColumn3dThermal.cpp`", "`SRC/element/forceBeamColumn/ForceBeamColumnCBDI3d.cpp`", "`SRC/material/section/ElasticSection2d.h`", "`SRC/material/section/ElasticSection3d.h`", "`SRC/material/section/ElasticShearSection3d.h`", "`SRC/element/forceBeamColumn/HingeMidpointBeamIntegration.h`", "`SRC/element/forceBeamColumn/HingeEndpointBeamIntegration.h`", "`SRC/element/forceBeamColumn/HingeRadauBeamIntegration.h`", "`SRC/element/forceBeamColumn/HingeRadauTwoBeamIntegration.h`", "`SRC/element/forceBeamColumn/ConcentratedCurvatureBeamIntegration.h`"]
table: "main"
---
| `SRC/element/Element.h` | `// Ladruno #1674` virtual `ladrunoLoadSensitivity(load, loadFactor)`: a parameter of an element load has become active, or no longer is (load 0). Returns 0 when `getResistingForceSensitivity` covers that load; the default says -1. | TBD |
| `SRC/element/ElementalLoad.h` | `// Ladruno #1674` `ladrunoActivate(paramID)`, the ids that are active together, and the last load factor. The factor lives in the load, because `activateParameter` does not get it. | TBD |
| `SRC/element/ElementalLoad.cpp` | `// Ladruno #1674` `applyLoad(double)` keeps the factor; `ladrunoActivate` finds the element by tag, tells it, and warns on -1. | TBD |
| `SRC/element/CMakeLists.txt` | `// Ladruno #1674` `LadrunoBeamLoadSensitivity.{h,cpp}`. | TBD |
| `SRC/domain/domain/Domain.cpp` | `// Ladruno #1674` `clearAll()` forgets which warnings were printed. | TBD |
| `SRC/domain/load/Beam2dUniformLoad.cpp` | `// Ladruno #1674` `activateParameter` ends with `ladrunoActivate`. `getSensitivityData` has all quantities that one parameter holds, not the last one only. | TBD |
| `SRC/domain/load/Beam2dPointLoad.cpp` | `// Ladruno #1674` `activateParameter` ends with `ladrunoActivate`. `getSensitivityData` has all quantities that one parameter holds, not the last one only. | TBD |
| `SRC/domain/load/Beam2dPartialUniformLoad.cpp` | `// Ladruno #1674` `activateParameter` ends with `ladrunoActivate`. `getSensitivityData` has all quantities that one parameter holds, not the last one only. | TBD |
| `SRC/domain/load/Beam3dPartialUniformLoad.cpp` | `// Ladruno #1674` `activateParameter` ends with `ladrunoActivate`. `getSensitivityData` has all quantities that one parameter holds, not the last one only. | TBD |
| `SRC/element/dispBeamColumn/DispBeamColumn2d.h` | `// Ladruno #1674` declares `ladrunoLoadSensitivity` and holds the derivative. | TBD |
| `SRC/element/dispBeamColumn/DispBeamColumn2d.cpp` | `// Ladruno #1674` `getResistingForceSensitivity` adds the derivative of the fixed-end forces. | TBD |
| `SRC/element/dispBeamColumn/DispBeamColumn3d.h` | `// Ladruno #1674` declares `ladrunoLoadSensitivity` and holds the derivative. | TBD |
| `SRC/element/dispBeamColumn/DispBeamColumn3d.cpp` | `// Ladruno #1674` `getResistingForceSensitivity` adds the derivative of the fixed-end forces. | TBD |
| `SRC/element/elasticBeamColumn/ElasticBeam2d.h` | `// Ladruno #1674` declares `ladrunoLoadSensitivity` and holds the derivative. | TBD |
| `SRC/element/elasticBeamColumn/ElasticBeam2d.cpp` | `// Ladruno #1674` new `getResistingForceSensitivity`: the derivative of the fixed-end forces, releases included. Nothing else of this element is differentiated. | TBD |
| `SRC/element/elasticBeamColumn/ElasticBeam3d.h` | `// Ladruno #1674` declares `ladrunoLoadSensitivity` and holds the derivative. | TBD |
| `SRC/element/elasticBeamColumn/ElasticBeam3d.cpp` | `// Ladruno #1674` new `getResistingForceSensitivity`: the derivative of the fixed-end forces, releases included. Nothing else of this element is differentiated. | TBD |
| `SRC/element/forceBeamColumn/ForceBeamColumn2d.h` | `// Ladruno #1674` declares `ladrunoLoadSensitivity`. | TBD |
| `SRC/element/forceBeamColumn/ForceBeamColumn2d.cpp` | `// Ladruno #1674` `computeReactionSensitivity` and `computeSectionForceSensitivity`: partial load added; the load factor was left out (1.0). A uniform moment no longer prints "load type unknown". | TBD |
| `SRC/element/forceBeamColumn/ForceBeamColumn3d.h` | `// Ladruno #1674` declares `ladrunoLoadSensitivity`. | TBD |
| `SRC/element/forceBeamColumn/ForceBeamColumn3d.cpp` | `// Ladruno #1674` `computeReactionSensitivity` and `computeSectionForceSensitivity`: partial load added; the load factor was left out (1.0). `dVdh` of a uniform `wz` was `wz*L`, now `wz*dLdh`: it put the load itself into every gradient. | TBD |
| `SRC/element/forceBeamColumn/ForceBeamColumn2dThermal.h` | `// Ladruno #1674` declares `ladrunoLoadSensitivity`. | TBD |
| `SRC/element/forceBeamColumn/ForceBeamColumn2dThermal.cpp` | `// Ladruno #1674` the load factor, as in `ForceBeamColumn2d`. Covers the uniform and the point load. | TBD |
| `SRC/element/forceBeamColumn/ForceBeamColumnCBDI2d.cpp` | `// Ladruno #1674` the load factor, as in `ForceBeamColumn2d`. Covers no load, so each one warns: the response leaves out the moment inside the member (see the quirk), the sensitivity has it. | TBD |
| `SRC/element/forceBeamColumn/ForceBeamColumnWarping2d.h` | `// Ladruno #1674` declares `ladrunoLoadSensitivity`. | TBD |
| `SRC/element/forceBeamColumn/ForceBeamColumnWarping2d.cpp` | `// Ladruno #1674` the load factor, as in `ForceBeamColumn2d`. Covers the uniform and the point load. The warping section forces R and Q of a load are 0 in the response, but their sensitivity had the terms of Vy and Mz: removed. | TBD |
| `SRC/element/forceBeamColumn/ForceBeamColumn3dThermal.cpp` | `// Ladruno #1674` the load factor and `dVdh`, as in `ForceBeamColumn3d`. | TBD |
| `SRC/element/forceBeamColumn/ForceBeamColumnCBDI3d.cpp` | `// Ladruno #1674` the load factor and `dVdh`, as in `ForceBeamColumn3d`. Its DDM stays wrong for another reason, see the quirk. | TBD |
| `SRC/material/section/ElasticSection2d.h` | `// Ladruno #1674` `parameterID` starts at 0. No constructor set it, and it selects a derivative that is added to every gradient. | TBD |
| `SRC/material/section/ElasticSection3d.h` | `// Ladruno #1674` `parameterID` starts at 0. No constructor set it, and it selects a derivative that is added to every gradient. | TBD |
| `SRC/material/section/ElasticShearSection3d.h` | `// Ladruno #1674` `parameterID` starts at 0. No constructor set it, and it selects a derivative that is added to every gradient. | TBD |
| `SRC/element/forceBeamColumn/HingeMidpointBeamIntegration.h` | `// Ladruno #1674` `parameterID` starts at 0, as in `ElasticSection3d`. | TBD |
| `SRC/element/forceBeamColumn/HingeEndpointBeamIntegration.h` | `// Ladruno #1674` `parameterID` starts at 0, as in `ElasticSection3d`. | TBD |
| `SRC/element/forceBeamColumn/HingeRadauBeamIntegration.h` | `// Ladruno #1674` `parameterID` starts at 0, as in `ElasticSection3d`. | TBD |
| `SRC/element/forceBeamColumn/HingeRadauTwoBeamIntegration.h` | `// Ladruno #1674` `parameterID` starts at 0, as in `ElasticSection3d`. | TBD |
| `SRC/element/forceBeamColumn/ConcentratedCurvatureBeamIntegration.h` | `// Ladruno #1674` `parameterID` starts at 0, as in `ElasticSection3d`. | TBD |
