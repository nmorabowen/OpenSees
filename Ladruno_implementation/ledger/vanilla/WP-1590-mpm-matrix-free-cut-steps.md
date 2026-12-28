---
wp: WP-1590
title: "WP-1590: banner line of the matrix-free MPM solver -- vanilla rows"
pr: "#1626"
date: 2026-12-28
table: "main"
files: ["`SRC/tcl/tclMain.cpp`", "`SRC/interpreter/PythonModule.cpp`"]
---
| `SRC/tcl/tclMain.cpp` | Generated, not hand-edited: `Ladruno_scripts/patch_banner.py` regenerated the `FEATURES-START/END` block to add the matrix-free MPM line (WP-298, WP-1483). | [#1626](https://github.com/nmorabowen/OpenSees/pull/1626) |
| `SRC/interpreter/PythonModule.cpp` | Generated, not hand-edited: the same `FEATURES-START/END` regeneration via `Ladruno_scripts/patch_banner.py`. | [#1626](https://github.com/nmorabowen/OpenSees/pull/1626) |
