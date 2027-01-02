---
wp: WP-1790
title: "DispBeamColumn3dThermal counted the thermal force twice after every new load"
date: 2027-01-02
pr: "#1804"
files: ["`SRC/element/dispBeamColumn/DispBeamColumn3dThermal.cpp`", "`SRC/element/dispBeamColumn/DispBeamColumn3dThermal.h`"]
table: "main"
---
| `SRC/element/dispBeamColumn/DispBeamColumn3dThermal.cpp` | `// Ladruno #1790` `getResistingForce` no longer adds the fixed-end thermal force to sections that hold the thermal part already, and `residThermal` is gone. `ladrunoHeatSection` asks for an update of the sections only where the temperatures are new, for all three thermal loads; a revert and `recvSelf` make them new again. | [#1804](https://github.com/nmorabowen/OpenSees/pull/1804) |
| `SRC/element/dispBeamColumn/DispBeamColumn3dThermal.h` | `// Ladruno #1790` `ladrunoHeatSection` and the last temperatures; `residThermal` and the unused `residThermalP` are gone. | [#1804](https://github.com/nmorabowen/OpenSees/pull/1804) |
