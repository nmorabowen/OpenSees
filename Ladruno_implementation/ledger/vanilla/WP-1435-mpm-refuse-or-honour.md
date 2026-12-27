---
wp: WP-1435
title: "WP-1435: every mpm setting is honoured or refused -- vanilla rows"
pr: "#1466"
date: 2026-12-23
table: "main"
files: ["`CMakeLists.txt`", "`SRC/interpreter/OpenSeesOutputCommands.cpp`", "`SRC/tcl/commands.cpp`"]
---
| `CMakeLists.txt` | ADR-87 D2 mutation plumbing: `LADRUNO_MUTATE_MODE` gains ADMSKIP (17) and ARGDROP (18), MPM only like GVSTARTLESS; 13 to 16 are the seam's (#1325). Marked `# Ladruno WP-1435`. | WP-1435 [#1466](https://github.com/nmorabowen/OpenSees/pull/1466) |
| `SRC/interpreter/OpenSeesOutputCommands.cpp` | `ladrunoMutation`'s mode-name table, which is indexed by code, names modes 17 and 18. Marked `// Ladruno WP-1435`. | WP-1435 [#1466](https://github.com/nmorabowen/OpenSees/pull/1466) |
| `SRC/tcl/commands.cpp` | The same twin table, in classic Tcl's `ladrunoMutation`. Marked `// Ladruno WP-1435`. | WP-1435 [#1466](https://github.com/nmorabowen/OpenSees/pull/1466) |
