---
wp: WP-1435
title: "WP-1435: every mpm setting is honoured or refused -- vanilla rows"
date: 2026-12-23
table: "main"
files: ["`CMakeLists.txt`", "`SRC/interpreter/OpenSeesOutputCommands.cpp`", "`SRC/tcl/commands.cpp`"]
---
| `CMakeLists.txt` | ADR-87 D2 mutation plumbing: `LADRUNO_MUTATE_MODE` gains ADMSKIP (17) and ARGDROP (18), MPM only like GVSTARTLESS; 13 to 16 are reserved for #1325. Marked `# Ladruno WP-1435`. | WP-1435 |
| `SRC/interpreter/OpenSeesOutputCommands.cpp` | `ladrunoMutation`'s mode-name table names modes 17 and 18, with `reserved-13 (#1325)` to `reserved-16 (#1325)` before them because it is indexed by code. Marked `// Ladruno WP-1435`. | WP-1435 |
| `SRC/tcl/commands.cpp` | The same twin table, in classic Tcl's `ladrunoMutation`. Marked `// Ladruno WP-1435`. | WP-1435 |
