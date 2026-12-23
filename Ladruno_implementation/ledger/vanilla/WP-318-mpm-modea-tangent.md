---
wp: WP-318
title: "WP-318: MPM mode-A tangent -- vanilla rows"
pr: "#1454"
date: 2026-12-23
table: "main"
files: ["`CMakeLists.txt`", "`SRC/interpreter/OpenSeesOutputCommands.cpp`", "`SRC/tcl/commands.cpp`"]
---
| `CMakeLists.txt` | ADR-87 D2 mutation plumbing: `LADRUNO_MUTATE_MODE` gains MATGEO (21), MCUTGLOBAL (22), MATMID (23), MATFBAR (24) and MCUTLOCAL (25), MPM only like the RST* modes; 13 to 20 are reserved by #1325, WP-1435 and WP-320. Marked `# Ladruno WP-318`. | WP-318 [#1454](https://github.com/nmorabowen/OpenSees/pull/1454) |
| `SRC/interpreter/OpenSeesOutputCommands.cpp` | `ladrunoMutation`'s mode-name table, which is indexed by code, names modes 21 to 25 and carries a placeholder with its owner for each of 13 to 20. Marked `// Ladruno WP-318`. | WP-318 [#1454](https://github.com/nmorabowen/OpenSees/pull/1454) |
| `SRC/tcl/commands.cpp` | The same twin table, in classic Tcl's `ladrunoMutation`. Marked `// Ladruno WP-318`. | WP-318 [#1454](https://github.com/nmorabowen/OpenSees/pull/1454) |
