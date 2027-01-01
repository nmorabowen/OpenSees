---
wp: WP-237f
title: "WP-237f: the limit-analysis engine -- vanilla rows"
pr: "#1696"
date: 2027-01-01
table: "main"
files: ["`CMakeLists.txt`", "`SRC/analysis/CMakeLists.txt`", "`SRC/interpreter/OpenSeesCommands.h`", "`SRC/interpreter/OpenSeesCommands.cpp`", "`SRC/interpreter/OpenSeesOutputCommands.cpp`", "`SRC/tcl/commands.cpp`"]
---
| `CMakeLists.txt` | `# Ladruno WP-237f`: mutation family `LIMIT` with its nine modes (codes 33 to 41), refused with any other family and the other way round. | WP-237f [#1696](https://github.com/nmorabowen/OpenSees/pull/1696) |
| `SRC/analysis/CMakeLists.txt` | `# Ladruno WP-237f`: `add_subdirectory(limit)`. | WP-237f [#1696](https://github.com/nmorabowen/OpenSees/pull/1696) |
| `SRC/interpreter/OpenSeesCommands.h` | `// Ladruno WP-237f`: declares `OPS_LadrunoLimitAnalysis()` for the command table. | WP-237f [#1696](https://github.com/nmorabowen/OpenSees/pull/1696) |
| `SRC/interpreter/OpenSeesCommands.cpp` | `// Ladruno WP-237f`: `wipe` calls `ladrunoLimitReset()`, so it forgets the loaded limit-analysis problem. | WP-237f [#1696](https://github.com/nmorabowen/OpenSees/pull/1696) |
| `SRC/interpreter/OpenSeesOutputCommands.cpp` | `// Ladruno WP-237f`: `ladrunoMutation` reports family `LIMIT` and its modes. | WP-237f [#1696](https://github.com/nmorabowen/OpenSees/pull/1696) |
| `SRC/tcl/commands.cpp` | `// Ladruno WP-237f`: the classic Tcl bridge of `limitAnalysis`, the same `ladrunoMutation` rows, and the same call in `wipe`. | WP-237f [#1696](https://github.com/nmorabowen/OpenSees/pull/1696) |
