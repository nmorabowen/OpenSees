---
wp: WP-320
title: "WP-320: MPM opening memory -- vanilla rows"
pr: "#1456"
date: 2026-12-23
table: "main"
files: ["`SRC/material/nD/NDMaterial.h`", "`SRC/material/nD/NDMaterial.cpp`", "`SRC/material/nD/UWmaterials/DruckerPrager.h`", "`SRC/material/nD/UWmaterials/DruckerPrager.cpp`", "`CMakeLists.txt`", "`SRC/interpreter/OpenSeesOutputCommands.cpp`", "`SRC/tcl/commands.cpp`", "`SRC/tcl/tclMain.cpp`", "`SRC/interpreter/PythonModule.cpp`"]
---
| `SRC/material/nD/NDMaterial.h` | Four virtuals for a recoverable opening at a tension cut-off: `ladrunoOpeningRefusal`, `setLadrunoOpening`, `getLadrunoOpening`, `restoreLadrunoOpening`. Only the MPM host calls them. Marked `// Ladruno (WP-320, #1339)`. | WP-320 [#1456](https://github.com/nmorabowen/OpenSees/pull/1456) |
| `SRC/material/nD/NDMaterial.cpp` | Their defaults: no recoverable cut-off, the switch stays off, `{0, -1, 0}`. Marked `// Ladruno (WP-320, #1339)`. | WP-320 [#1456](https://github.com/nmorabowen/OpenSees/pull/1456) |
| `SRC/material/nD/UWmaterials/DruckerPrager.h` | The four overrides, the opening state (switch, gap, committed strain, kind, fraction) and `ladrunoStage()`, the stage flag read by the MPM host. The old `plastic_integrator()` body is `ladrunoConeUpdate()`. Marked `// Ladruno WP-320`. | WP-320 [#1456](https://github.com/nmorabowen/OpenSees/pull/1456) |
| `SRC/material/nD/UWmaterials/DruckerPrager.cpp` | The opening law (brief `320_mpm_opening_memory.md`, section 3) behind the switch: closed, entry split at the apex, open, closing with an unsymmetric tangent. `plastic_integrator()` is now one branch; with the switch off it runs the old body, unchanged. `commitState`, `revertToLastCommit` and `initialize` carry the gap; the response `opening` (number 97) is new. `sendSelf` / `recvSelf` are unchanged (45 values). Holds the mutants GAPFORGET and OPENDILATE. Marked `// Ladruno WP-320`. | WP-320 [#1456](https://github.com/nmorabowen/OpenSees/pull/1456) |
| `CMakeLists.txt` | ADR-87 D2 mutation plumbing: `LADRUNO_MUTATE_MODE` gains GAPFORGET (19) and OPENDILATE (20), MPM only. 13 to 16 are the seam's (#1325); 17 and 18 stay reserved (WP-1435). Marked `# Ladruno WP-320`. | WP-320 [#1456](https://github.com/nmorabowen/OpenSees/pull/1456) |
| `SRC/interpreter/OpenSeesOutputCommands.cpp` | `ladrunoMutation`'s mode-name table names modes 19 and 20, with placeholders at 17 and 18 because it is indexed by the code. Marked `// Ladruno WP-320`. | WP-320 [#1456](https://github.com/nmorabowen/OpenSees/pull/1456) |
| `SRC/tcl/commands.cpp` | The same twin table, in classic Tcl's `ladrunoMutation`. Marked `// Ladruno WP-320`. | WP-320 [#1456](https://github.com/nmorabowen/OpenSees/pull/1456) |
| `SRC/tcl/tclMain.cpp` | Generated, not hand-edited: `Ladruno_scripts/patch_banner.py` regenerated the Ladruno `FEATURES-START/END` block with the WP-320 banner line. | WP-320 [#1456](https://github.com/nmorabowen/OpenSees/pull/1456) |
| `SRC/interpreter/PythonModule.cpp` | Generated, not hand-edited: the same `FEATURES-START/END` regeneration. | WP-320 [#1456](https://github.com/nmorabowen/OpenSees/pull/1456) |
