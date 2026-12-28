---
wp: WP-1619
title: "eleLoad checks the ends of a partial beam load"
date: 2026-12-27
pr: "#1632"
files: ["`SRC/interpreter/OpenSeesPatternCommands.cpp`", "`SRC/modelbuilder/tcl/TclModelBuilder.cpp`"]
table: "main"
---
| `SRC/interpreter/OpenSeesPatternCommands.cpp` | `// Ladruno #1619` 2-D and 3-D `eleLoad -beamUniform`: an end that passes the member's end by up to 1e-9 is put on it; an end farther outside, reversed ends or a value that is not finite is an error before any load is added. | [#1632](https://github.com/nmorabowen/OpenSees/pull/1632) |
| `SRC/modelbuilder/tcl/TclModelBuilder.cpp` | `// Ladruno #1619` the same check in classic Tcl. | [#1632](https://github.com/nmorabowen/OpenSees/pull/1632) |
