---
wp: WP-1435
title: "WP-1435: every mpm setting is honoured or refused -- vanilla rows"
date: 2026-12-23
table: "main"
files: ["`CMakeLists.txt`", "`SRC/interpreter/OpenSeesOutputCommands.cpp`", "`SRC/tcl/commands.cpp`"]
---
| `CMakeLists.txt` | ADR-87 D2 mutation plumbing: `LADRUNO_MUTATE_MODE` gains ADMSKIP (13) and ARGDROP (14), MPM only like GVSTARTLESS. Marked `# Ladruno WP-1435`. | WP-1435 |
| `SRC/interpreter/OpenSeesOutputCommands.cpp` | `ladrunoMutation`'s mode-name table names modes 13 and 14. Marked `// Ladruno WP-1435`. | WP-1435 |
| `SRC/tcl/commands.cpp` | The same twin table, in classic Tcl's `ladrunoMutation`. Marked `// Ladruno WP-1435`. | WP-1435 |
