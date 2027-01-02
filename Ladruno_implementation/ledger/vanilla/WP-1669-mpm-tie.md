---
wp: WP-1669
title: "WP-1669: mpm tie -- vanilla rows"
date: 2027-01-01
table: "main"
files: ["`CMakeLists.txt`", "`SRC/interpreter/OpenSeesOutputCommands.cpp`", "`SRC/tcl/commands.cpp`", "`SRC/tcl/tclMain.cpp`", "`SRC/interpreter/PythonModule.cpp`"]
---
| `CMakeLists.txt` | ADR-87 D2 mutation plumbing: `LADRUNO_MUTATE_MODE` gains TIEDROP (42), TIEPERIOD (43), TIECORNER (44) and TIEONE (45), MPM only; the two family checks take 33 to 41 alone as `LIMIT`. Marked `# Ladruno #1669`. | WP-1669 (issue #1669) |
| `SRC/interpreter/OpenSeesOutputCommands.cpp` | `ladrunoMutation`'s mode-name table, which is indexed by code, names modes 42 to 45. Marked `// Ladruno #1669`. | WP-1669 (issue #1669) |
| `SRC/tcl/commands.cpp` | The same twin table, in classic Tcl's `ladrunoMutation`. Marked `// Ladruno #1669`. | WP-1669 (issue #1669) |
| `SRC/tcl/tclMain.cpp` | Generated, not hand-edited: `Ladruno_scripts/patch_banner.py` regenerated the `FEATURES-START/END` block to add the line of the tied sides. | WP-1669 (issue #1669) |
| `SRC/interpreter/PythonModule.cpp` | Generated, not hand-edited: the same `FEATURES-START/END` regeneration via `Ladruno_scripts/patch_banner.py`. | WP-1669 (issue #1669) |
