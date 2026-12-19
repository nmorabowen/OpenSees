---
wp: WP-260
title: "260-w1: profiler start -cpu: per-scope CPU time becomes opt-in"
pr: "#1289"
date: 2026-12-12
files: ["`SRC/interpreter/OpenSeesCommands.cpp`", "`SRC/tcl/commands.cpp`"]
---
| `SRC/interpreter/OpenSeesCommands.cpp` | `OPS_profiler` (the Ladruno profiler command, Python side) parses a new `start` flag `-cpu` and calls `Profiler::setScopeCpu`. Without it no scope reads CPU time (#1242). Marked `// Ladruno WP-260w1`. | [#1289](https://github.com/nmorabowen/OpenSees/pull/1289) |
| `SRC/tcl/commands.cpp` | `TclCommand_profiler` (Tcl side) parses the same `-cpu` flag. Marked `// Ladruno WP-260w1`. | [#1289](https://github.com/nmorabowen/OpenSees/pull/1289) |
