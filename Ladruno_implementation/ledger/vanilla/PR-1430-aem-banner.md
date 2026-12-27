---
wp: PR-1430
title: "Splash-banner regeneration for shipped PR-1428 (AEM concrete law)"
pr: "#1430"
date: 2026-12-23
table: "main"
files: ["`SRC/tcl/tclMain.cpp`", "`SRC/interpreter/PythonModule.cpp`"]
---
| `SRC/tcl/tclMain.cpp` | Generated, not hand-edited: `Ladruno_scripts/patch_banner.py` regenerated the existing Ladruno `FEATURES-START/END` block to add the shipped PR-1428 AEM concrete law banner line. | [#1430](https://github.com/nmorabowen/OpenSees/pull/1430) |
| `SRC/interpreter/PythonModule.cpp` | Generated, not hand-edited: the same `FEATURES-START/END` regeneration via `Ladruno_scripts/patch_banner.py`. | [#1430](https://github.com/nmorabowen/OpenSees/pull/1430) |
