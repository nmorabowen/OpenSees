---
wp: PR-1560
title: "eleLoad refuses a -selfWeight load the element would drop"
date: 2026-12-26
pr: "#1560"
files: ["`SRC/interpreter/OpenSeesPatternCommands.cpp`", "`SRC/modelbuilder/tcl/TclModelBuilder.cpp`"]
table: "main"
---
| `SRC/interpreter/OpenSeesPatternCommands.cpp` | `// Ladruno` `eleLoad -selfWeight` on an element that has a density and would drop it is an error, before any load is added (#1527). | [#1560](https://github.com/nmorabowen/OpenSees/pull/1560) |
| `SRC/modelbuilder/tcl/TclModelBuilder.cpp` | `// Ladruno` the same refusal in classic Tcl. | [#1560](https://github.com/nmorabowen/OpenSees/pull/1560) |
