---
wp: WP-232n
title: "WP-232n: the FE-MPM seam -- vanilla rows"
pr: "#1325"
date: 2026-12-16
table: "main"
files: ["`SRC/classTags.h`", "`SRC/actor/objectBroker/FEM_ObjectBrokerAllClasses.cpp`", "`SRC/element/CMakeLists.txt`", "`SRC/analysis/integrator/DisplacementControl.h`"]
---
| `SRC/classTags.h` | `ELE_TAG_LadrunoMPMSeamTie 33029` (Ladruno comment on the define): the FE–MPM seam tie's ELE-registry tag; 33029 is also `ND_TAG_LadrunoHS` and `PATTERN_TAG_LadrunoAEM3D`, different registries. | WP-232n [#1325](https://github.com/nmorabowen/OpenSees/pull/1325) |
| `SRC/actor/objectBroker/FEM_ObjectBrokerAllClasses.cpp` | `// Ladruno WP-232n`: `getNewElement` builds `LadrunoMPMSeamTie` (with its include), so a database restore rebuilds a seam deck's tie elements. | WP-232n [#1325](https://github.com/nmorabowen/OpenSees/pull/1325) |
| `SRC/element/CMakeLists.txt` | `# Ladruno WP-232n`: `add_subdirectory(ladrunoMPMSeamTie)`. | WP-232n [#1325](https://github.com/nmorabowen/OpenSees/pull/1325) |
| `SRC/analysis/integrator/DisplacementControl.h` | `// Ladruno WP-232n`: inline `ladrunoGetNode()` / `ladrunoGetDof()`: the MPM quasi-static driver refuses DisplacementControl on a grid node and admits it on an FE node (`theNode` is private). | WP-232n [#1325](https://github.com/nmorabowen/OpenSees/pull/1325) |
