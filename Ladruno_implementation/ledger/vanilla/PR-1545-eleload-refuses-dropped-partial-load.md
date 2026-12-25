---
wp: PR-1545
title: "eleLoad refuses a trapezoidal or partial 3-D beam load the element would drop"
date: 2026-12-25
pr: "#1545"
files: ["`SRC/interpreter/OpenSeesPatternCommands.cpp`", "`SRC/modelbuilder/tcl/TclModelBuilder.cpp`", "`SRC/element/CMakeLists.txt`"]
table: "main"
---
| `SRC/interpreter/OpenSeesPatternCommands.cpp` | `// Ladruno` 3-D `eleLoad -beamUniform` — a trapezoidal or partial-span load on an element that would drop it is an error before any load is added; a full-span uniform long form becomes a `Beam3dUniformLoad` on those elements. | [#1545](https://github.com/nmorabowen/OpenSees/pull/1545) |
| `SRC/modelbuilder/tcl/TclModelBuilder.cpp` | `// Ladruno` the same refusal in classic Tcl. | [#1545](https://github.com/nmorabowen/OpenSees/pull/1545) |
| `SRC/element/CMakeLists.txt` | adds `LadrunoElementLoadSupport.{h,cpp}`. | [#1545](https://github.com/nmorabowen/OpenSees/pull/1545) |
