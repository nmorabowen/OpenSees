---
wp: WP-319
title: "WP-319: MPM contact, the closest-point normal -- vanilla rows"
date: 2026-12-23
table: "main"
files: ["`CMakeLists.txt`", "`SRC/interpreter/OpenSeesOutputCommands.cpp`", "`SRC/tcl/commands.cpp`"]
---
| `CMakeLists.txt` | ADR-87 D2 mutation plumbing: `LADRUNO_MUTATE_MODE` gains OLDNORMAL (26), NOFALLBACK (27) and HELDNOISE (28), MPM only like the other contact modes. Marked `# Ladruno WP-319`. | WP-319 |
| `SRC/interpreter/OpenSeesOutputCommands.cpp` | `ladrunoMutation`'s mode-name table is indexed by the code, so it names 26, 27 and 28 and holds `"?"` for 13 to 25, which other work packages own. Without the entries a mutant prints `?` and `mutation_gate.py --expect` refuses it. Marked `// Ladruno WP-319`. | WP-319 |
| `SRC/tcl/commands.cpp` | The same twin table, in classic Tcl's `ladrunoMutation`. Marked `// Ladruno WP-319`. | WP-319 |
