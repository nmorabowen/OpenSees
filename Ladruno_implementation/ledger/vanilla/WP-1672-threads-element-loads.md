---
wp: WP-1672
title: "The vector that getData of an element load returns is thread_local"
date: 2026-12-31
pr: "#1686"
files: ["`SRC/domain/IGA/IGAFollowerLoad.cpp`", "`SRC/domain/IGA/IGAFollowerLoad.h`", "`SRC/domain/load/Beam2dPartialUniformLoad.cpp`", "`SRC/domain/load/Beam2dPartialUniformLoad.h`", "`SRC/domain/load/Beam2dPointLoad.cpp`", "`SRC/domain/load/Beam2dPointLoad.h`", "`SRC/domain/load/Beam2dTempLoad.cpp`", "`SRC/domain/load/Beam2dTempLoad.h`", "`SRC/domain/load/Beam2dThermalAction.cpp`", "`SRC/domain/load/Beam2dThermalAction.h`", "`SRC/domain/load/Beam2dUniformLoad.cpp`", "`SRC/domain/load/Beam2dUniformLoad.h`", "`SRC/domain/load/Beam3dPartialUniformLoad.cpp`", "`SRC/domain/load/Beam3dPartialUniformLoad.h`", "`SRC/domain/load/Beam3dPointLoad.cpp`", "`SRC/domain/load/Beam3dPointLoad.h`", "`SRC/domain/load/Beam3dThermalAction.cpp`", "`SRC/domain/load/Beam3dThermalAction.h`", "`SRC/domain/load/Beam3dUniformLoad.cpp`", "`SRC/domain/load/Beam3dUniformLoad.h`", "`SRC/domain/load/BeamUniformMoment.cpp`", "`SRC/domain/load/BeamUniformMoment.h`", "`SRC/domain/load/BrickSelfWeight.cpp`", "`SRC/domain/load/BrickSelfWeight.h`", "`SRC/domain/load/LysmerVelocityLoader.cpp`", "`SRC/domain/load/LysmerVelocityLoader.h`", "`SRC/domain/load/SelfWeight.cpp`", "`SRC/domain/load/SelfWeight.h`", "`SRC/domain/load/ShellThermalAction.cpp`", "`SRC/domain/load/ShellThermalAction.h`", "`SRC/domain/load/SurfaceLoader.cpp`", "`SRC/domain/load/SurfaceLoader.h`", "`SRC/element/Element.h`", "`SRC/element/ElementalLoad.h`", "`SRC/element/forceBeamColumn/ForceBeamColumn2d.cpp`", "`SRC/element/forceBeamColumn/ForceBeamColumn3d.cpp`"]
table: "main"
---
| `SRC/domain/IGA/IGAFollowerLoad.cpp` | `// Ladruno #1672` Definition of `data`, `thread_local`. | [#1686](https://github.com/nmorabowen/OpenSees/pull/1686) |
| `SRC/domain/IGA/IGAFollowerLoad.h` | `// Ladruno #1672` The static `data` that `getData` returns is `thread_local`. | [#1686](https://github.com/nmorabowen/OpenSees/pull/1686) |
| `SRC/domain/load/Beam2dPartialUniformLoad.cpp` | `// Ladruno #1672` Definition of `data`, `thread_local`. | [#1686](https://github.com/nmorabowen/OpenSees/pull/1686) |
| `SRC/domain/load/Beam2dPartialUniformLoad.h` | `// Ladruno #1672` The static `data` that `getData` returns is `thread_local`. | [#1686](https://github.com/nmorabowen/OpenSees/pull/1686) |
| `SRC/domain/load/Beam2dPointLoad.cpp` | `// Ladruno #1672` Definition of `data`, `thread_local`. | [#1686](https://github.com/nmorabowen/OpenSees/pull/1686) |
| `SRC/domain/load/Beam2dPointLoad.h` | `// Ladruno #1672` The static `data` that `getData` returns is `thread_local`. | [#1686](https://github.com/nmorabowen/OpenSees/pull/1686) |
| `SRC/domain/load/Beam2dTempLoad.cpp` | `// Ladruno #1672` Definition of `data`, `thread_local`. | [#1686](https://github.com/nmorabowen/OpenSees/pull/1686) |
| `SRC/domain/load/Beam2dTempLoad.h` | `// Ladruno #1672` The static `data` that `getData` returns is `thread_local`. | [#1686](https://github.com/nmorabowen/OpenSees/pull/1686) |
| `SRC/domain/load/Beam2dThermalAction.cpp` | `// Ladruno #1672` Definition of `data`, `thread_local`. | [#1686](https://github.com/nmorabowen/OpenSees/pull/1686) |
| `SRC/domain/load/Beam2dThermalAction.h` | `// Ladruno #1672` The static `data` that `getData` returns is `thread_local`. | [#1686](https://github.com/nmorabowen/OpenSees/pull/1686) |
| `SRC/domain/load/Beam2dUniformLoad.cpp` | `// Ladruno #1672` Definition of `data`, `thread_local`. | [#1686](https://github.com/nmorabowen/OpenSees/pull/1686) |
| `SRC/domain/load/Beam2dUniformLoad.h` | `// Ladruno #1672` The static `data` that `getData` returns is `thread_local`. | [#1686](https://github.com/nmorabowen/OpenSees/pull/1686) |
| `SRC/domain/load/Beam3dPartialUniformLoad.cpp` | `// Ladruno #1672` Definition of `data`, `thread_local`. | [#1686](https://github.com/nmorabowen/OpenSees/pull/1686) |
| `SRC/domain/load/Beam3dPartialUniformLoad.h` | `// Ladruno #1672` The static `data` that `getData` returns is `thread_local`. | [#1686](https://github.com/nmorabowen/OpenSees/pull/1686) |
| `SRC/domain/load/Beam3dPointLoad.cpp` | `// Ladruno #1672` Definition of `data`, `thread_local`. | [#1686](https://github.com/nmorabowen/OpenSees/pull/1686) |
| `SRC/domain/load/Beam3dPointLoad.h` | `// Ladruno #1672` The static `data` that `getData` returns is `thread_local`. | [#1686](https://github.com/nmorabowen/OpenSees/pull/1686) |
| `SRC/domain/load/Beam3dThermalAction.cpp` | `// Ladruno #1672` Definition of `data`, `thread_local`. | [#1686](https://github.com/nmorabowen/OpenSees/pull/1686) |
| `SRC/domain/load/Beam3dThermalAction.h` | `// Ladruno #1672` The static `data` that `getData` returns is `thread_local`. | [#1686](https://github.com/nmorabowen/OpenSees/pull/1686) |
| `SRC/domain/load/Beam3dUniformLoad.cpp` | `// Ladruno #1672` Definition of `data`, `thread_local`. | [#1686](https://github.com/nmorabowen/OpenSees/pull/1686) |
| `SRC/domain/load/Beam3dUniformLoad.h` | `// Ladruno #1672` The static `data` that `getData` returns is `thread_local`. | [#1686](https://github.com/nmorabowen/OpenSees/pull/1686) |
| `SRC/domain/load/BeamUniformMoment.cpp` | `// Ladruno #1672` Definition of `data`, `thread_local`. | [#1686](https://github.com/nmorabowen/OpenSees/pull/1686) |
| `SRC/domain/load/BeamUniformMoment.h` | `// Ladruno #1672` The static `data` that `getData` returns is `thread_local`. | [#1686](https://github.com/nmorabowen/OpenSees/pull/1686) |
| `SRC/domain/load/BrickSelfWeight.cpp` | `// Ladruno #1672` Definition of `data`, `thread_local`. | [#1686](https://github.com/nmorabowen/OpenSees/pull/1686) |
| `SRC/domain/load/BrickSelfWeight.h` | `// Ladruno #1672` The static `data` that `getData` returns is `thread_local`. | [#1686](https://github.com/nmorabowen/OpenSees/pull/1686) |
| `SRC/domain/load/LysmerVelocityLoader.cpp` | `// Ladruno #1672` Definition of `data`, `thread_local`. | [#1686](https://github.com/nmorabowen/OpenSees/pull/1686) |
| `SRC/domain/load/LysmerVelocityLoader.h` | `// Ladruno #1672` The static `data` that `getData` returns is `thread_local`. | [#1686](https://github.com/nmorabowen/OpenSees/pull/1686) |
| `SRC/domain/load/SelfWeight.cpp` | `// Ladruno #1672` Definition of `data`, `thread_local`. | [#1686](https://github.com/nmorabowen/OpenSees/pull/1686) |
| `SRC/domain/load/SelfWeight.h` | `// Ladruno #1672` The static `data` that `getData` returns is `thread_local`. | [#1686](https://github.com/nmorabowen/OpenSees/pull/1686) |
| `SRC/domain/load/ShellThermalAction.cpp` | `// Ladruno #1672` Definition of `data`, `thread_local`. | [#1686](https://github.com/nmorabowen/OpenSees/pull/1686) |
| `SRC/domain/load/ShellThermalAction.h` | `// Ladruno #1672` The static `data` that `getData` returns is `thread_local`. | [#1686](https://github.com/nmorabowen/OpenSees/pull/1686) |
| `SRC/domain/load/SurfaceLoader.cpp` | `// Ladruno #1672` Definition of `data`, `thread_local`. | [#1686](https://github.com/nmorabowen/OpenSees/pull/1686) |
| `SRC/domain/load/SurfaceLoader.h` | `// Ladruno #1672` The static `data` that `getData` returns is `thread_local`. | [#1686](https://github.com/nmorabowen/OpenSees/pull/1686) |
| `SRC/element/Element.h` | `// Ladruno #1672` The contract of `ladrunoThreadSafeUpdate` gets item 6: what an element reads from other classes, its loads first, is part of the call graph. Comment only. | [#1686](https://github.com/nmorabowen/OpenSees/pull/1686) |
| `SRC/element/ElementalLoad.h` | `// Ladruno #1672` Says that `getData` is called on worker threads. Comment only. | [#1686](https://github.com/nmorabowen/OpenSees/pull/1686) |
| `SRC/element/forceBeamColumn/ForceBeamColumn2d.cpp` | `// Ladruno #1672` The warning "load type unknown" in `computeSectionForces` takes `LadrunoOutputGuard`: it can come from a worker thread. | [#1686](https://github.com/nmorabowen/OpenSees/pull/1686) |
| `SRC/element/forceBeamColumn/ForceBeamColumn3d.cpp` | `// Ladruno #1672` As in `ForceBeamColumn2d.cpp`. | [#1686](https://github.com/nmorabowen/OpenSees/pull/1686) |
