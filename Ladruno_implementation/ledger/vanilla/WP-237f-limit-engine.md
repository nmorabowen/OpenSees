---
wp: WP-237f
title: "WP-237f: the limit-analysis engine -- vanilla rows"
pr: "#1696"
date: 2027-01-01
table: "main"
files: ["`CMakeLists.txt`", "`SRC/analysis/CMakeLists.txt`", "`SRC/interpreter/OpenSeesCommands.h`", "`SRC/interpreter/OpenSeesOutputCommands.cpp`", "`SRC/tcl/commands.cpp`", "`SRC/material/nD/NDMaterial.cpp`"]
---
| `CMakeLists.txt` | `# Ladruno WP-237f`: mutation family `LIMIT` with its four modes (codes 29 to 32), refused with any other family and the other way round. | WP-237f [#1696](https://github.com/nmorabowen/OpenSees/pull/1696) |
| `SRC/analysis/CMakeLists.txt` | `# Ladruno WP-237f`: `add_subdirectory(limit)`. | WP-237f [#1696](https://github.com/nmorabowen/OpenSees/pull/1696) |
| `SRC/interpreter/OpenSeesCommands.h` | `// Ladruno WP-237f`: declares `OPS_LadrunoLimitAnalysis()` for the command table. | WP-237f [#1696](https://github.com/nmorabowen/OpenSees/pull/1696) |
| `SRC/interpreter/OpenSeesOutputCommands.cpp` | `// Ladruno WP-237f`: `ladrunoMutation` reports family `LIMIT` and its modes. | WP-237f [#1696](https://github.com/nmorabowen/OpenSees/pull/1696) |
| `SRC/tcl/commands.cpp` | `// Ladruno WP-237f`: the classic Tcl bridge of `limitAnalysis`, and the same `ladrunoMutation` rows. | WP-237f [#1696](https://github.com/nmorabowen/OpenSees/pull/1696) |
| `SRC/material/nD/NDMaterial.cpp` | `// Ladruno WP-237f`: `OPS_clearAllNDMaterial()` calls `ladrunoLimitReset()`, so `wipe` forgets the loaded limit-analysis problem in every interpreter. | WP-237f [#1696](https://github.com/nmorabowen/OpenSees/pull/1696) |
