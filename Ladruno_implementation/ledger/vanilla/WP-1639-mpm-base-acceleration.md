---
wp: WP-1639
title: "WP-1639: mpm baseAcceleration -- vanilla rows"
date: 2026-12-28
table: "main"
files: ["`CMakeLists.txt`", "`SRC/actor/objectBroker/FEM_ObjectBrokerAllClasses.cpp`", "`SRC/database/FE_Datastore.h`", "`SRC/domain/pattern/drm/H5DRMLoadPattern.cpp`", "`SRC/interpreter/OpenSeesOutputCommands.cpp`", "`SRC/tcl/commands.cpp`", "`SRC/tcl/tclMain.cpp`", "`SRC/interpreter/PythonModule.cpp`"]
---
| `CMakeLists.txt` | ADR-87 D2 mutation plumbing: `LADRUNO_MUTATE_MODE` gains BASESIGN (29), BASELAMBDA (30), BASESTART (31) and BASENOFLUID (32), MPM only. Marked `# Ladruno #1639`. | WP-1639 #1680 (issue #1639) |
| `SRC/actor/objectBroker/FEM_ObjectBrokerAllClasses.cpp` | `getNewTimeSeries` knows `RampSeries` and `PulseSeries`: two cases and two includes. Both send and receive themselves, but a database that held one could not be restored, with `pattern Plain` neither. Marked `// Ladruno #1639`. | WP-1639 #1680 (issue #1639) |
| `SRC/interpreter/OpenSeesOutputCommands.cpp` | `ladrunoMutation`'s mode-name table, which is indexed by code, names modes 29 to 32. Marked `// Ladruno #1639`. | WP-1639 #1680 (issue #1639) |
| `SRC/database/FE_Datastore.h` | One inline accessor, `restoreBroker`: the broker that `restoreState` uses. `getObjectBroker` is declared and never defined. A save asks it whether a restore can make a class. Marked `// Ladruno #1639`. | WP-1639 #1680 (issue #1639) |
| `SRC/domain/pattern/drm/H5DRMLoadPattern.cpp` | The list of elements of the box skips those of an MPM host (particles, seam ties), whose nodes are the grid of one step. Marked `// Ladruno #1639`. | WP-1639 #1680 (issue #1639) |
| `SRC/tcl/commands.cpp` | The same twin table, in classic Tcl's `ladrunoMutation`. Marked `// Ladruno #1639`. | WP-1639 #1680 (issue #1639) |
| `SRC/tcl/tclMain.cpp` | Generated, not hand-edited: `Ladruno_scripts/patch_banner.py` regenerated the `FEATURES-START/END` block to add the base acceleration line. | WP-1639 #1680 (issue #1639) |
| `SRC/interpreter/PythonModule.cpp` | Generated, not hand-edited: the same `FEATURES-START/END` regeneration via `Ladruno_scripts/patch_banner.py`. | WP-1639 #1680 (issue #1639) |
