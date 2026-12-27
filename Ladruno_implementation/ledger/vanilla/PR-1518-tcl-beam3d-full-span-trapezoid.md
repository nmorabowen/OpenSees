---
wp: PR-1518
title: "classic Tcl keeps the end values of a full-span 3-D trapezoidal beam load"
date: 2026-12-25
pr: "#1518"
files: ["`SRC/modelbuilder/tcl/TclModelBuilder.cpp`"]
table: "upstreamable"
---
| `SRC/modelbuilder/tcl/TclModelBuilder.cpp` | `// Ladruno:` `TclCommand_addElementalLoad`, 3-D `-beamUniform` — **a full-span (`aL=0`, `bL=1`) trapezoid silently became a `Beam3dUniformLoad` of its start values.** A `Beam3dPartialUniformLoad` is now also built when an end value differs from its start value, as the 2-D branch does; a uniform full-span load still makes the uniform class. Elements that handle only the uniform class now drop such a load with a warning, as they already did in Python. Gated by `tests/test_tcl_beam3d_full_span_trapezoid.py` + `tests/tcl/beam3d_full_span_trapezoid.tcl` (21 of 29 cases fail without the fix). | [#1518](https://github.com/nmorabowen/OpenSees/pull/1518) |
