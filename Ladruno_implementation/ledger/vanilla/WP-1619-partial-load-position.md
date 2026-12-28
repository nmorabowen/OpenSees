---
wp: WP-1619
title: "eleLoad checks the ends of a partial beam load"
date: 2026-12-27
files: ["`SRC/interpreter/OpenSeesPatternCommands.cpp`", "`SRC/modelbuilder/tcl/TclModelBuilder.cpp`"]
table: "main"
---
| `SRC/interpreter/OpenSeesPatternCommands.cpp` | `// Ladruno #1619` 2-D and 3-D `eleLoad -beamUniform`: an end within 1e-9 of the member's end is that end; an end outside the member, reversed ends or a value that is not finite is an error before any load is added. | #1619 |
| `SRC/modelbuilder/tcl/TclModelBuilder.cpp` | `// Ladruno #1619` the same check in classic Tcl. | #1619 |
